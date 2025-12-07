library(Seurat)
library(tidyverse)
library(Matrix)
library(DESeq2)
library(ggplot2)

# 1. Data Loading
obj <- readRDS("Treg_celltype.rds")
obj$celltype <- as.factor(obj$celltype)
celltypes <- levels(obj$celltype)

# 2. Define Covariates
patient_info <- data.frame(
  patient_id = c("SCH_1","SCH_2","SCH_5","SCH_6",
                 "SCM_2","SCM_3","SCM_4","SCM_5","SCM_8","SCM_9"),
  patient_sex = c("F","M","F","M","F","M","M","F","M","F"),
  patient_age = c(28,29,23,25,28,31,20,19,21,21)
)

# 3. Loop Analysis
analysis_groups <- c("All_Cells", celltypes)

for (group_name in analysis_groups) {
  
  # 3.1 Extract Cell IDs
  if (group_name == "All_Cells") {
    cells_to_keep <- colnames(obj)
  } else {
    cells_to_keep <- WhichCells(obj, expression = celltype == group_name)
  }
  
  # 3.2 Extract Expression Matrix
  current_mat <- GetAssayData(obj, layer = "counts", assay = "RNA")[, cells_to_keep]
  current_meta <- obj@meta.data[cells_to_keep, ]
  samples <- unique(current_meta$orig.ident)
  
  # 3.3 Construct Pseudo-bulk
  pseudo_bulk_list <- lapply(samples, function(sam) {
    cell_ids <- rownames(current_meta)[current_meta$orig.ident == sam]
    
    if (length(cell_ids) == 0) return(NULL)
    
    if (length(cell_ids) == 1) {
      return(as.numeric(current_mat[, cell_ids]))
    } else {
      return(Matrix::rowSums(current_mat[, cell_ids]))
    }
  })
  
  names(pseudo_bulk_list) <- samples
  pseudo_bulk_list <- pseudo_bulk_list[!sapply(pseudo_bulk_list, is.null)]
  pseudo_bulk <- do.call(cbind, pseudo_bulk_list)
  
  # 3.4 Construct ColData
  valid_samples <- colnames(pseudo_bulk)
  
  sample_info <- current_meta %>%
    select(orig.ident, Group) %>%
    distinct() %>%
    left_join(patient_info, by = c("orig.ident" = "patient_id")) %>%
    filter(orig.ident %in% valid_samples)
  
  rownames(sample_info) <- sample_info$orig.ident
  sample_info <- sample_info[valid_samples, ]
  
  # 3.5 Run DESeq2
  sample_info$Group <- factor(sample_info$Group, levels = c("HC", "MDD"))
  
  dds <- DESeqDataSetFromMatrix(
    countData = pseudo_bulk,
    colData = sample_info,
    design = ~ patient_sex + patient_age + Group
  )
  
  keep <- rowSums(counts(dds) > 10) >= 2
  dds <- dds[keep, ]
  
  dds <- DESeq(dds)
  res <- results(dds, contrast = c("Group", "MDD", "HC"))
  
  # 3.6 Save Results
  safe_name <- gsub("[^a-zA-Z0-9]", "_", group_name)
  res_df <- as.data.frame(res[order(res$padj), ])
  res_df$analysis_group <- group_name
  
  write.csv(res_df, paste0("DEG_Pseudobulk_MDD_vs_HC_", safe_name, ".csv"))
  
  # 3.7 Plot
  res_df$significant <- ifelse(res_df$padj < 0.05 & abs(res_df$log2FoldChange) > 0.25, "Sig", "Not Sig")
  
  p <- ggplot(res_df, aes(log2FoldChange, -log10(padj), color = significant)) +
    geom_point(alpha = 0.6) +
    scale_color_manual(values = c("grey", "red")) +
    theme_bw() +
    labs(title = paste0(group_name, ": MDD vs HC"), 
         subtitle = "Pseudo-bulk (Adj: Sex + Age)")
  
  ggsave(paste0("Volcano_Pseudobulk_", safe_name, ".pdf"), p, width = 6, height = 5)
}