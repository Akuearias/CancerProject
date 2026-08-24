if (!requireNamespace("UpSetR", quietly = TRUE)) {
  message("📦 Installing UpSetR...")
  install.packages("UpSetR")
}
if (!requireNamespace("readxl", quietly = TRUE)) {
  message("📦 Installing readxl...")
  install.packages("readxl")
}

setwd("~/Desktop/PhD/KidneyCancer")

library(UpSetR)
library(dplyr)
library(readxl)

# ==============================================================================
# ⚙️ Parameter Configuration
# ==============================================================================

dice_file_name <- "DiCE_results.xlsx" 

# Mapping of the group names
folder_mapping <- list(
  "KICH.FEMALE" = "KICH-F",
  "KICH.MALE"   = "KICH-M",
  "KIRC.FEMALE" = "KIRC-F",
  "KIRC.MALE"   = "KIRC-M",
  "KIRP.FEMALE" = "KIRP-F",
  "KIRP.MALE"   = "KIRP-M"
)

# Gene list for storing filtered genes
deg_gene_list <- list()

# ==============================================================================
# 🔍 1. Read abd filter DiCE Excel summary chart
# ==============================================================================
for (folder in names(folder_mapping)) {
  file_path <- file.path(folder, dice_file_name)
  
  if (file.exists(file_path)) {
    dice_data <- read_excel(file_path)
    
    dice_genes <- dice_data %>%
      filter(Phase == "DiCE" & !is.na(Gene.Symbol) & Gene.Symbol != "") %>%
      pull(Gene.Symbol) %>%
      unique()
    
    plot_label <- folder_mapping[[folder]]
    deg_gene_list[[plot_label]] <- dice_genes
    
    message(paste("📈", plot_label, "Successfully filtered", length(dice_genes), " genes whose [Phase == DiCE]."))
  } else {
    warning(paste("⚠️ File not found under ", folder, ": ", dice_file_name))
  }
}

# ==============================================================================
# 🎨 2. Plot and output the UpSet graph
# ==============================================================================
output_filename <- "UpSet_Plot_DiCE_Phase_DEGs.png"

while (!is.null(dev.list())) dev.off()

png(output_filename, width = 1100, height = 750, res = 130)

upset(
  fromList(deg_gene_list),
  sets = names(deg_gene_list),             
  keep.order = TRUE,                        
  order.by = "freq",                        
  main.bar.color = "#2b8cbe",               
  sets.bar.color = "#31a354",               
  matrix.color = "#434343",                 
  text.scale = c(1.3, 1.3, 1.2, 1.2, 1.2, 1.2),
  nintersects = 30                          
)

dev.off()

message("\n UpSet plot plotting succesful!")
message("Saved at：", file.path(getwd(), output_filename))


core_17_genes <- Reduce(intersect, deg_gene_list)

cat("\nFiltered out 17 core genes：\n")
print(core_17_genes)

output_17_path <- "Core_17_Intersection_Genes.txt"


# ==============================================================================
# 3. build a binary membership matrix for all genes
# ==============================================================================

# Union of all sets of genes
all_genes <- unique(unlist(deg_gene_list))

# Matrix：row for genes，columns for groups (TRUE/FALSE)
gene_matrix <- as.data.frame(sapply(deg_gene_list, function(x) all_genes %in% x))
rownames(gene_matrix) <- all_genes

# column names
all_cols <- c("KICH-F", "KICH-M", "KIRC-F", "KIRC-M", "KIRP-F", "KIRP-M")

# ==============================================================================
# 4. Extract Single Group Unique Genes
# ==============================================================================

extract_unique_single <- function(target_col, mat, cols) {
  other_cols <- setdiff(cols, target_col)
  mat[[target_col]] & rowSums(mat[, other_cols, drop = FALSE]) == 0
}

single_unique_genes <- list(
  "KICH_F_only" = rownames(gene_matrix)[extract_unique_single("KICH-F", gene_matrix, all_cols)],
  "KICH_M_only" = rownames(gene_matrix)[extract_unique_single("KICH-M", gene_matrix, all_cols)],
  "KIRC_F_only" = rownames(gene_matrix)[extract_unique_single("KIRC-F", gene_matrix, all_cols)],
  "KIRC_M_only" = rownames(gene_matrix)[extract_unique_single("KIRC-M", gene_matrix, all_cols)],
  "KIRP_F_only" = rownames(gene_matrix)[extract_unique_single("KIRP-F", gene_matrix, all_cols)],
  "KIRP_M_only" = rownames(gene_matrix)[extract_unique_single("KIRP-M", gene_matrix, all_cols)]
)


cat("\n Unique genes：\n")
sapply(single_unique_genes, length) %>% print()

# ==============================================================================
# 5. Subtype Specific
# ==============================================================================

extract_subtype_specific <- function(f_col, m_col, mat, cols) {
  other_cols <- setdiff(cols, c(f_col, m_col))
  mat[[f_col]] & mat[[m_col]] & rowSums(mat[, other_cols, drop = FALSE]) == 0
}

subtype_unique_genes <- list(
  "KICH_subtype_only" = rownames(gene_matrix)[extract_subtype_specific("KICH-F", "KICH-M", gene_matrix, all_cols)],
  "KIRC_subtype_only" = rownames(gene_matrix)[extract_subtype_specific("KIRC-F", "KIRC-M", gene_matrix, all_cols)],
  "KIRP_subtype_only" = rownames(gene_matrix)[extract_subtype_specific("KIRP-F", "KIRP-M", gene_matrix, all_cols)]
)


cat("\n📊 Subtype unique genes：\n")
sapply(subtype_unique_genes, length) %>% print()

# ==============================================================================
# 6. Save the extract results into files
# ==============================================================================

output_dir <- "Subgroup_Specific_Genes"
if (!dir.exists(output_dir)) dir.create(output_dir)

# 1. 保存为单个 TXT 文件
all_extracted_lists <- c(single_unique_genes, subtype_unique_genes)

for (set_name in names(all_extracted_lists)) {
  genes <- all_extracted_lists[[set_name]]
  txt_path <- file.path(output_dir, paste0(set_name, ".txt"))
  writeLines(genes, txt_path)
}

# 2. 保存为一个汇总的 Excel 工作簿 (推荐，方便后续批量分析)
if (!requireNamespace("writexl", quietly = TRUE)) install.packages("writexl")
library(writexl)

# 转换为长表格式存 Excel
excel_data_list <- lapply(names(all_extracted_lists), function(name) {
  data.frame(
    Category = name,
    Gene.Symbol = all_extracted_lists[[name]],
    stringsAsFactors = FALSE
  )
})
names(excel_data_list) <- names(all_extracted_lists)

write_xlsx(excel_data_list, path = file.path(output_dir, "Extracted_Specific_Genes_Summary.xlsx"))

message("\n✅ 所有特定基因集提取完毕！文件已存入文件夹：", file.path(getwd(), output_dir))
writeLines(core_17_genes, output_17_path)