library(tidyverse)
library(clusterProfiler)
library(ggplot2)
library(org.Hs.eg.db)
library(ggplot2)

# 1. Load Data
go_file <- "Enrichment_Results/GO_BP_UP_All_Cells.csv"
go_df <- read.csv(go_file)

# 2. Define Terms of Interest
terms_needed <- c(
  "endoplasmic reticulum unfolded protein response",
  "cellular response to unfolded protein",
  "response to unfolded protein",
  "establishment of protein localization to mitochondrion",
  "response to endoplasmic reticulum stress",
  "protein folding",
  "protein targeting to mitochondrion",
  "tail-anchored membrane protein insertion into ER membrane",
  "mitochondrion organization",
  "electron transport chain",
  "import into the mitochondrion",
  "respiratory electron transport chain",
  "oxidative phosphorylation",
  "mitochondrial transport",
  "protein targeting to ER",
  "ATP synthesis coupled electron transport",
  "mitochondrial ATP synthesis coupled electron transport",
  "regulation of endoplasmic reticulum unfolded protein response"
)

# 3. Filter and Process Data
go_select <- go_df %>% 
  filter(Description %in% terms_needed)

go_select$neg_log10_padj <- -log10(go_select$p.adjust)

go_select <- go_select %>% 
  arrange(neg_log10_padj) %>%
  mutate(Description = factor(Description, levels = Description))

# 4. Plotting
p <- ggplot(go_select, aes(x = neg_log10_padj, y = Description)) +
  geom_bar(stat = "identity", fill = "#AE3137", width = 0.7) +
  theme_bw(base_size = 14) +
  
  xlab("-log10(p.adjust)") +
  ylab("") +
  
  theme(
    text = element_text(family = "sans"), 
    plot.title = element_text(hjust = 0.5, size = 16, face = "bold"),
    axis.title.x = element_text(size = 14, face = "bold"),
    axis.title.y = element_text(size = 14, face = "bold"),
    axis.text.x = element_text(size = 12, face = "bold", color = "black"),
    axis.text.y = element_text(size = 12, face = "bold", color = "black"),
    legend.title = element_text(size = 14, face = "bold"),
    legend.text  = element_text(size = 12, face = "bold"),
    panel.grid.major.y = element_blank(),
    panel.grid.minor = element_blank()
  )

# 5. Save Output
ggsave("GO_Selected_UP_All_Cells_log10padj_barplot.pdf",
       plot     = p,, width = 10, height = 8,
       device   = cairo_pdf)