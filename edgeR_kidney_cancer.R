# Load required packages without external file dependencies
library(edgeR)
library(ggplot2)
library(dplyr)

setwd("~/Desktop/PhD")

run_subgroup_pipeline <- function(folder_name, plot_keyword, base_dir = "KidneyCancer") {
  
  message("Processing subgroup: ", folder_name)
  subgroup_path <- file.path(base_dir, folder_name)
  tsv_file      <- file.path(subgroup_path, "meta_count.tsv")
  
  if (!file.exists(tsv_file)) {
    warning("Input file not found: ", tsv_file)
    return(NULL)
  }
  
  # Direct TSV read
  raw_table <- read.delim(tsv_file, header = TRUE, sep = "\t", check.names = FALSE, stringsAsFactors = FALSE)
  
  if (!"gene_name" %in% colnames(raw_table) || !"gene_id" %in% colnames(raw_table)) {
    stop("Missing required 'gene_name' or 'gene_id' column in ", tsv_file)
  }
  
  gene_symbols <- raw_table$gene_name
  gene_ids     <- raw_table$gene_id
  rownames(raw_table) <- gene_ids
  
  start_col <- 14
  xena_data <- raw_table[, start_col:ncol(raw_table)]
  counts    <- round(as.matrix(xena_data))
  
  # Patient ID parsing
  sample_ids   <- colnames(counts)
  patient_ids  <- substr(sample_ids, 1, 12)
  sample_type  <- substr(sample_ids, 14, 15)
  group_status <- ifelse(as.numeric(sample_type) < 10, "Tumor", "Normal")
  
  patient_counts  <- table(patient_ids)
  paired_patients <- names(patient_counts[patient_counts >= 2])
  is_paired       <- patient_ids %in% paired_patients
  
  counts_paired  <- counts[, is_paired]
  group_paired   <- factor(group_status[is_paired], levels = c("Normal", "Tumor"))
  patient_paired <- factor(patient_ids[is_paired])
  
  # edgeR Workflow
  y_paired <- DGEList(counts = counts_paired, group = group_paired)
  y_paired$genes <- data.frame(
    Gene.Symbol = gene_symbols[match(rownames(counts_paired), gene_ids)],
    gene_id     = rownames(counts_paired),
    stringsAsFactors = FALSE
  )
  
  design_paired <- model.matrix(~ patient_paired + group_paired)
  keep          <- filterByExpr(y_paired, design_paired)
  y_paired      <- y_paired[keep, , keep.lib.sizes = FALSE]
  y_paired      <- calcNormFactors(y_paired)
  y_paired      <- estimateDisp(y_paired, design_paired)
  
  fit_paired  <- glmQLFit(y_paired, design_paired)
  qlf_paired  <- glmQLFTest(fit_paired, coef = ncol(design_paired))
  res         <- topTags(qlf_paired, n = Inf)$table
  
  # Exports for DiCE
  cpm_matrix <- cpm(y_paired, normalized.lib.sizes = TRUE)
  cpm_export <- data.frame(gene = y_paired$genes$Gene.Symbol, cpm_matrix, check.names = FALSE) %>%
    filter(!is.na(gene) & trimws(gene) != "") %>%
    distinct(gene, .keep_all = TRUE)
  write.csv(cpm_export, file.path(subgroup_path, "DiCE_Input_Expression_Matrix.csv"), row.names = FALSE)
  
  meta_export <- data.frame(sample_id = colnames(y_paired), class = as.character(group_paired))
  write.csv(meta_export, file.path(subgroup_path, "DiCE_Input_Metadata.csv"), row.names = FALSE)
  
  res_export <- data.frame(
    Gene.Symbol = res$Gene.Symbol,
    P.Value     = res$PValue,
    adj.P.Val   = res$FDR,
    logFC       = res$logFC
  ) %>%
    filter(!is.na(Gene.Symbol) & trimws(Gene.Symbol) != "") %>%
    distinct(Gene.Symbol, .keep_all = TRUE)
  write.csv(res_export, file.path(subgroup_path, "DiCE_Input_DEG_Results.csv"), row.names = FALSE)
  
  return(TRUE)
}

# ==============================================================================
# 🔄 Batch Processing (6 Subgroups Loop)
# ==============================================================================

subgroups_config <- list(
  list(folder = "KICH.FEMALE", plot_kw = "KICH_Female"),
  list(folder = "KICH.MALE",   plot_kw = "KICH_Male"),
  list(folder = "KIRC.FEMALE", plot_kw = "KIRC_Female"),
  list(folder = "KIRC.MALE",   plot_kw = "KIRC_Male"),
  list(folder = "KIRP.FEMALE", plot_kw = "KIRP_Female"),
  list(folder = "KIRP.MALE",   plot_kw = "KIRP_Male")
)

for (config in subgroups_config) {
  run_subgroup_pipeline(
    folder_name  = config$folder,
    plot_keyword = config$plot_kw
  )
}

message("\n🎉🎉🎉 All 6 subgroup pipelines completed! Excel dependencies completely eliminated.")
