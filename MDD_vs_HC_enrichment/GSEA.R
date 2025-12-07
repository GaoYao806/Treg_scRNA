library(clusterProfiler)
library(enrichplot)
library(tidyverse)
library(stringr)

# 1. Base Paths
gmt_folder_path <- "/GMT_Analysis_Ready"
deg_file <- "/DEG_Pseudobulk_MDD_vs_HC_Cytotoxic_.csv"
out_dir <- "GSEA_Result_2025/Cytotoxic_c7_SelectedPathways"

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# 2. Load Differential Expression Data
df <- read.csv(deg_file, row.names = 1)

gene_list <- df$log2FoldChange
names(gene_list) <- rownames(df)
gene_list <- sort(gene_list, decreasing = TRUE)

# 3. Load GMT
gmt_file <- list.files(
  path = gmt_folder_path,
  pattern = "c7\\.immunesigdb.*\\.gmt$",
  full.names = TRUE
)[1]

gmt_data <- read.gmt(gmt_file)

# 4. Run GSEA
set.seed(1234)
em <- GSEA(
  geneList      = gene_list,
  TERM2GENE     = gmt_data,
  minGSSize     = 10,
  maxGSSize     = 500,
  pvalueCutoff  = 0.1,
  verbose       = FALSE
)

# 5. Define Pathways
target_terms <- c(
  "GSE43955_TH0_VS_TGFB_IL6_TH17_ACT_CD4_TCELL_52H_UP",
  "GSE1432_1H_VS_24H_IFNG_MICROGLIA_UP"
)

# 6. Custom Plotting Function
plot_and_save <- function(em, term, out_dir) {
  
  # Extract Statistics
  res_df <- em@result[em@result$ID == term, ]
  nes_val <- res_df$NES
  nes_str <- round(nes_val, 3)
  padj_str <- formatC(res_df$p.adjust, format = "e", digits = 2)
  
  stats_text <- paste0("NES: ", nes_str, "\np.adjust: ", padj_str)
  
  clean_title <- str_wrap(term, width = 45) 
  
  # Base Plot
  p <- suppressWarnings(
    gseaplot2(
      em,
      geneSetID    = term,
      pvalue_table = FALSE, 
      title        = "",
      ES_geom      = "line"
    )
  )
  
  # Dynamic Text Positioning
  plot_data <- p[[1]]$data
  max_rank  <- max(plot_data$x)
  y_range   <- range(plot_data$runningScore)
  
  if (nes_val > 0) {
    text_x <- max_rank * 0.5
    text_y <- y_range[2] * 0.6 
    text_hjust <- 0
  } else {
    text_x <- max_rank * 0.1
    text_y <- y_range[1] * 0.6
    text_hjust <- 0
  }
  
  # Inject Title and Text
  p[[1]] <- p[[1]] + 
    labs(title = clean_title) + 
    annotate("text", 
             x = text_x, 
             y = text_y, 
             label = stats_text, 
             size = 4, 
             color = "black", 
             fontface = "bold", 
             hjust = text_hjust) +
    theme(
      plot.title = element_text(size = 10, face = "bold", hjust = 0.5),
      plot.margin = margin(t = 10, r = 10, b = 5, l = 10)
    )
  
  out_base <- file.path(out_dir, paste0("Cytotoxic_c7_", term))
  
  # Save Plot
  ggsave(
    filename = paste0(out_base, ".pdf"),
    plot     = p,
    width    = 6,
    height   = 5,
    device   = cairo_pdf
  )
}

# 7. Execute Loop
for (term in target_terms) {
  plot_and_save(em, term, out_dir)
}