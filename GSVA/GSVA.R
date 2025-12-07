
install.packages("GSVA")
install.packages("pheatmap")
install.packages("tidyverse")


library(GSVA)
library(pheatmap)
library(tidyverse)
library(pheatmap)


avgexp <- read.csv("Treg_celltype_avgexp.csv", row.names = 1)


avgexp_matrix <- as.matrix(avgexp)

gene_sets <- list(
  TCR_signaling = c("PIK3CA", "PRKCA", "SOS1", "NFATC1", "CALM1", "CD3G", "CD3D", "CD3E", "CD247", "PPP3CA", "LAT", "MAPK3", "LCK", "ZAP70", "ELK1", "SHC1", "HRAS", "NFATC2", "NFATC4", "PPP3CB", "RELA", "NFKB1", "PTPN7", "PIK3R1", "PPP3CC", "VAV1", "CALM2", "FYN", "GRB2", "JUN", "PIK3CG", "PLCG1", "PRKCB", "MAPK8", "MAP2K1", "RAF1", "RASA1", "MAP2K4", "NFATC3", "CALM3", "FOS", "MAP3K1", "RAC1", "NFKBIA"),
  Activation = c("HLA-DRA", "HLA-DRB1", "CD44", "CD69"),
  Suppression = c("NT5E", "FGL2", "IL2RA", "CTLA4", "PRF1", "ENTPD1", "EBI3", "GZMA", "LGALS1", "TGFB1", "IL12A", "GZMB", "IL10", "TNFRSF18", "LAG3"),
  Migration = c("CCR1", "CCR2", "CCR3", "CCR4", "CCR5", "CCR6", "CCR7", "CCR8", "CCR9", "CCR10", "CXCR3", "CXCR4", "CXCR6", "SELL", "ITGAE"),
  Apoptosis = c("ACIN1", "AIFM1", "AIFM3", "APAF1", "BAD", "BAK1", "BAX", "BBC3", "BCL2L1", "BCL2L10", "BID", "BIK", "BNIP3", "CDIP1", "CASP2", "CASP3", "CASP7", "CASP8", "CASP8AP2", "CASP9", "CDKN2A", "CECR2", "CIDEA", "COL4A3", "CYCS", "DEDD2", "DFFA", "DFFB", "DIABLO", "DNM1L", "F2", "F2R", "FOXL2", "GPX1", "GZMA", "GZMB", "HIP1", "IFI6", "IFNB1", "IFT57", "LCK", "MCL1", "MOAP1", "MTCH1", "NDUFA13", "NLRC4", "PDIA2", "PMAIP1", "PPT1", "PSEN2", "SFN", "SMAD3", "SOD1", "STAT1", "TNFSF15", "TOP2A", "TP53", "TPD52L1", "VCP", "VDAC1"),
  S_cell_cycle = c("MCM5", "PCNA", "TYMS", "FEN1", "MCM2", "MCM4", "RRM1", "UNG", "GINS2", "MCM6", "CDCA7", "DTL", "PRIM1", "UHRF1", "MLF1IP", "HELLS", "RFC2", "RPA2", "NASP", "RAD51AP1", "GMNN", "WDR76", "SLBP", "CCNE2", "UBR7", "POLD3", "MSH2", "ATAD2", "RAD51", "RRM2", "CDC45", "CDC6", "EXO1", "TIPIN", "DSCC1", "BLM", "CASP8AP2", "USP1", "CLSPN", "POLA1", "CHAF1B", "BRIP1", "E2F8"),
  G2M_cell_cycle = c("HMGB2", "CDK1", "NUSAP1", "UBE2C", "BIRC5", "TPX2", "TOP2A", "NDC80", "CKS2", "NUF2", "CKS1B", "MKI67", "TMPO", "CENPF", "TACC3", "PIMREG", "SMC4", "CCNB2", "CKAP2L", "CKAP2", "AURKB", "BUB1", "KIF11", "ANP32E", "TUBB4B", "GTSE1", "KIF20B", "HJURP", "CDCA3", "JPT1", "CDC20", "TTK", "CDC25C", "KIF2C", "RANGAP1", "NCAPD2", "DLGAP5", "CDCA2", "CDCA8", "ECT2", "KIF23", "HMMR", "AURKA", "PSRC1", "ANLN", "LBR", "CKAP5", "CENPE", "CTCF", "NEK2", "G2E3", "GAS2L3", "CBX5", "CENPA"),
  Glycolysis = c("ALDOA", "ALDOB", "ALDOC", "BPGM", "ENO1", "ENO2", "GALM", "GCK", "GPI", "HK2", "HK3", "PFKL", "PGAM2", "PGK1", "PGK2", "PGM1", "PGM2", "PGM3", "PKLR", "TPI1"),
  TCA_cycle = c("ACLY", "ACO1", "ACO2", "CS", "DLAT", "DLD", "DLST", "FH", "IDH1", "IDH2", "IDH3A", "IDH3B", "IDH3G", "MDH1", "MDH1B", "MDH2", "OGDH", "PC", "PCK1", "PCK2", "PDHA1", "PDHB", "SDHA", "SDHB", "SDHD", "SUCLA2", "SUCLG1", "SUCLG2"),
  Fatty_acid_oxidation = c("IRS1", "CPT1A", "ABCD1", "AKT2", "TWIST1", "PPARA", "ABCD2", "PLIN5", "IRS2", "FABP1"),
  NKRs = c("KLRC1", "KLRC2", "KLRK1", "KLRG1"),
  Exhaustion = c("PDCD1", "CTLA4", "LAG3", "HAVCR2", "TIGIT")
)

#figure 3D GSVA

gsva_param <- gsvaParam(avgexp_matrix, gene_sets)
gsva_results <- gsva(gsva_param, verbose = FALSE)

desired_col_order <- c("Naive", "Memory", "RUNX1.", "CD79A.", "FOXP3.", "Cytotoxic.", "LGALS3.", "KLRB.", "MKi67.")

colnames(gsva_results)

rownames(gsva_results)

desired_row_order <- c("TCR_signaling", "Activation", "Suppression", "Migration", "Apoptosis", "S_cell_cycle", "G2M_cell_cycle", "Glycolysis", "TCA_cycle", "Fatty_acid_oxidation")

gsva_results_ordered <- gsva_results[desired_row_order, desired_col_order]

pheatmap(gsva_results_ordered, 
         cluster_rows = FALSE,        
         cluster_cols = FALSE,        
         show_rownames = TRUE,        
         show_colnames = TRUE,         
         scale = "row",                
         filename = "gsva_heatmap_ordered.pdf" 
)
