library(clusterProfiler)
library(tidyverse)
library(enrichplot)

# 0. Configuration
gmt_folder_path <- "/GMT_Analysis_Ready" 
dir.create("GSEA_Result_2025", showWarnings = FALSE)

# 1. Retrieve Files
gmt_files <- list.files(path = gmt_folder_path, pattern = "\\.gmt$", full.names = TRUE)

# 2. Define Core Analysis Function
run_gsea_analysis <- function(deg_file_path, gmt_file_path) {
  
  # Extract Names
  ct_name <- gsub("DEG_Pseudobulk_MDD_vs_HC_|\\.csv", "", basename(deg_file_path))
  gmt_name <- gsub("\\.v2025.*", "", basename(gmt_file_path))
  
  # Load Differential Expression Data
  df <- read.csv(deg_file_path, row.names = 1)
  
  # Construct Ranked List
  gene_list <- df$log2FoldChange
  names(gene_list) <- rownames(df)
  gene_list <- sort(gene_list, decreasing = TRUE)
  
  # Load GMT
  gmt_data <- read.gmt(gmt_file_path)
  
  # Run GSEA
  set.seed(1234)
  
  em <- GSEA(gene_list, 
             TERM2GENE = gmt_data,
             minGSSize = 10,
             maxGSSize = 500,
             pvalueCutoff = 0.1,
             verbose = FALSE)
  
  # Save Results (CSV)
  out_name <- paste0(ct_name, "_", gmt_name)
  write.csv(as.data.frame(em), 
            paste0("GSEA_Result_2025/", out_name, ".csv"))
  
  # Plot Ridgeplot
  p_ridge <- ridgeplot(em, showCategory = 15) + 
    labs(title = paste0(gmt_name, ": ", ct_name)) +
    theme(axis.text.y = element_text(size = 7))
  
  ggsave(paste0("GSEA_Result_2025/Ridge_", out_name, ".pdf"), 
         p_ridge, width = 9, height = 7)
  
  # Plot GSEA Wave Plot (Top 3)
  p_wave <- gseaplot2(em, geneSetID = 1:3, pvalue_table = TRUE, 
                      title = paste0(gmt_name, " Top 3 Pathways"))
  
  ggsave(paste0("GSEA_Result_2025/Wave_", out_name, ".pdf"), 
         p_wave, width = 8, height = 6)
}

# 3. Batch Execution
deg_files <- list.files(pattern = "^DEG_Pseudobulk_.*\\.csv$")

for (d_file in deg_files) {
  for (g_file in gmt_files) {
    run_gsea_analysis(d_file, g_file)
  }
}