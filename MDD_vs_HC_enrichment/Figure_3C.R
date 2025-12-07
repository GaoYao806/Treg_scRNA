library(tidyverse)
library(ggplot2)
library(scales)

# 1. Load Data
go_file <- "Enrichment_Results/GO_BP_DOWN_Cytotoxic_.csv"
go_df <- read.csv(go_file)

# 2. Define Terms of Interest
terms_needed <- c(
  "positive regulation of cell activation",
  "positive regulation of lymphocyte activation",
  "alpha-beta T cell activation",
  "regulation of T cell migration",
  "cell activation involved in immune response",
  "regulation of lymphocyte mediated immunity",
  "negative regulation of adaptive immune response",
  "establishment or maintenance of cell polarity"
)

# 3. Filter and Process Data
go_sel <- go_df %>%
  filter(Description %in% terms_needed)

# Convert GeneRatio to numeric
go_sel$GeneRatio <- sapply(go_sel$GeneRatio, function(x) eval(parse(text=x)))

# Calculate -log10(p.adjust) and set factor levels
go_sel <- go_sel %>%
  mutate(
    neg_log10_padj = -log10(p.adjust),
    Description = factor(Description, levels = terms_needed)
  )

# 4. Plotting
p <- ggplot(go_sel,
            aes(x = GeneRatio,
                y = Description,
                size = Count,
                color = neg_log10_padj)) +
  
  geom_point() +
  
  scale_color_gradientn(
    colours = c("#3C73A8", "#8BD5C4", "#F4F482", "#E76E31", "#A30F2D"),
    values = c(0, 0.25, 0.5, 0.75, 1),
    limits = c(min(go_sel$neg_log10_padj), max(go_sel$neg_log10_padj)),
    oob = scales::squish,
    name = "-log10(p adjust)"
  ) +
  
  scale_size_continuous(range = c(3, 10)) +
  
  theme_classic(base_size = 16) +
  theme(
    text = element_text(family = "sans"),
    panel.border = element_rect(color = "black", fill = NA, size = 1),
    panel.grid = element_line(color = "grey85"),
    panel.grid.major = element_line(color = "grey80", linetype = "dashed"),
    panel.grid.minor = element_blank(),
    axis.title.x = element_text(size = 16, face = "bold"),
    axis.title.y = element_text(size = 16, face = "bold"),
    axis.text.x = element_text(size = 14, face = "bold"),
    axis.text.y = element_text(size = 12, face = "bold"),
    legend.title = element_text(size = 14, face = "bold"),
    legend.text = element_text(size = 12, face = "bold"),
    plot.title = element_blank()
  ) +
  
  ylab("") +
  xlab("GeneRatio")

# 5. Save Output
ggsave(
  filename = "Cytotoxic_GO_DOWN_BubblePlot_customStyle.pdf",
  plot     = p,
  width    = 10,
  height   = 6,
  device   = cairo_pdf
)