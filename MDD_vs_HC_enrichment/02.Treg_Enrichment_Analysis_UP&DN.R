library(clusterProfiler)
library(org.Hs.eg.db) 
library(enrichplot)
library(ggplot2)
library(tidyverse)

set.seed(1234)

# 1. File Discovery
files <- list.files(pattern = "^DEG_Pseudobulk_.*\\.csv$")
dir.create("Enrichment_Results", showWarnings = FALSE)

# 2. Helper Function: ORA (GO/KEGG)
run_ora <- function(gene_ids, bg_ids, ct_name, label, type = "GO") {
  
  if (type == "GO") {
    ego <- enrichGO(
      gene          = gene_ids,
      OrgDb         = org.Hs.eg.db,
      ont           = "BP",
      pAdjustMethod = "BH",
      pvalueCutoff  = 0.05,
      qvalueCutoff  = 0.2,
      readable      = TRUE
    )
    
    write.csv(as.data.frame(ego), paste0("Enrichment_Results/GO_BP_", label, "_", ct_name, ".csv"))
    
    p <- dotplot(ego, showCategory=15) + 
      ggtitle(paste0("GO BP - ", label, ": ", ct_name))
    ggsave(paste0("Enrichment_Results/Plot_GO_BP_", label, "_", ct_name, ".pdf"), p, width=8, height=7)
    
  } else if (type == "KEGG") {
    ekegg <- enrichKEGG(
      gene         = gene_ids,
      organism     = "hsa",
      pvalueCutoff = 0.05
    )
    
    ekegg <- setReadable(ekegg, OrgDb = org.Hs.eg.db, keyType="ENTREZID")
    
    write.csv(as.data.frame(ekegg), paste0("Enrichment_Results/KEGG_", label, "_", ct_name, ".csv"))
    
    p <- barplot(ekegg, showCategory=15) +
      ggtitle(paste0("KEGG - ", label, ": ", ct_name))
    ggsave(paste0("Enrichment_Results/Plot_KEGG_", label, "_", ct_name, ".pdf"), p, width=8, height=6)
  }
}

# 3. Main Analysis Function
run_enrichment <- function(file_path) {
  
  ct_name <- gsub("DEG_Pseudobulk_MDD_vs_HC_|\\.csv", "", file_path)
  
  df <- read.csv(file_path, row.names = 1)
  
  # ID Conversion
  df$SYMBOL <- rownames(df)
  gene_map <- bitr(rownames(df), fromType="SYMBOL", toType="ENTREZID", OrgDb=org.Hs.eg.db)
  df_merged <- merge(df, gene_map, by="SYMBOL")
  
  all_gene_ids <- df_merged$ENTREZID
  
  # Filter genes
  sig <- df_merged %>% filter(padj < 0.05 & abs(log2FoldChange) > 0.25)
  
  sig_ids_all  <- sig$ENTREZID
  sig_ids_up   <- sig %>% filter(log2FoldChange > 0) %>% pull(ENTREZID)
  sig_ids_down <- sig %>% filter(log2FoldChange < 0) %>% pull(ENTREZID)
  
  # 4. Run ORA (GO / KEGG)
  run_ora(sig_ids_all,  all_gene_ids, ct_name, "ALL",  "GO")
  run_ora(sig_ids_up,   all_gene_ids, ct_name, "UP",   "GO")
  run_ora(sig_ids_down, all_gene_ids, ct_name, "DOWN", "GO")
  
  run_ora(sig_ids_all,  all_gene_ids, ct_name, "ALL",  "KEGG")
  run_ora(sig_ids_up,   all_gene_ids, ct_name, "UP",   "KEGG")
  run_ora(sig_ids_down, all_gene_ids, ct_name, "DOWN", "KEGG")
  
  # 5. Run GSEA (GO + KEGG)
  gene_list <- df_merged$log2FoldChange
  names(gene_list) <- df_merged$ENTREZID
  gene_list <- sort(gene_list, decreasing = TRUE)
  
  gse_go <- gseGO(geneList     = gene_list,
                  OrgDb        = org.Hs.eg.db,
                  ont          = "BP",
                  minGSSize    = 10,
                  maxGSSize    = 500,
                  pvalueCutoff = 0.1,
                  verbose      = FALSE,
                  seed         = TRUE)
  
  write.csv(as.data.frame(gse_go), paste0("Enrichment_Results/GSEA_GO_", ct_name, ".csv"))
  
  gse_k <- gseKEGG(geneList     = gene_list,
                   organism     = "hsa",
                   minGSSize    = 10,
                   pvalueCutoff = 0.1,
                   verbose      = FALSE,
                   seed         = TRUE)
  
  write.csv(as.data.frame(gse_k), paste0("Enrichment_Results/GSEA_KEGG_", ct_name, ".csv"))
}

# 6. Batch Execution
for (f in files) {
  run_enrichment(f)
}