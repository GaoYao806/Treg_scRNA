## Treg1 up down
combined <- readRDS('Treg_combined_celltype.rds')
Treg1 <- c("ANGPTL6","APBA2","ARMC2","ARPC5","ASAH2B","ATP8A2","BRCA1","C20orf96","CBLB","CD27","CD38","CD86","CDCA5","CDCA7L","CDH20","CDK1","CXCR3","DECR1","DHFR","DOK6","E2F1","ENC1","EOMES","F2R","FLT4","FOXM1","GBP4","GFOD1","GNPTAB","GZMK","HJURP","HMGB2","HMGN2","IFNG","IL12RB2","IL15","KCNH2","KIAA1671","KIF20A","KIF2C","LYAR","MCM7","NAA50","NAPEPLD","NCAPD2","NEDD9","OGT","PACSIN1","PARP1","PCNA","PHKB","RAD54L","RGL1","RGS10","RNF175","RPS6KA2","S100PBP","SCD","SIPA1","SNRNP25","SPRY1","STIL","STMN1","TBKBP1","TBX21","TFDP1","TK1","TMCC2","TMEM109","TNIP3","TUBB","UBE2J1","VPS54","WDFY1","YES1","ZNF442","ZWINT","ABCA3","ADCY9","ALS2CL","ANKMY1","APP","ARHGAP31","ARVCF","ASPH","C1orf162","C4orf47","CABYR","CAMKK1","CARD14","CCDC71L","CIART","CTSA","CTSL","CYTH3","DAGLA","DGCR6","DOCK7","GALT","GLTSCR2","GLUL","GPSM1","GRASP","GRINA","HLF","IDUA","IFNGR2","IL11RA","KCNC3","KCNQ1","KIFC2","LMO4","LONRF1","LSS","MAGI3","MEGF6","METTL9","NDRG2","NEIL2","NKD1","NOL4L","NR1D1","NR3C2","NRBP2","PAIP2B","PER3","PHF1","PLXNA1","PPEF1","PPM1J","R3HDM2","RASGRP2","RNF169","RRP1","RRS1","SGSH","SLC9A3R2","SPEF2","SPIN2B","STK4","STX1A","SVIL","TANC2","TMEM117","TMEM8B","TNFRSF25","TNNC1","TSPYL5","VASH1","ZNF219","ZNF781","ZSWIM1")
Treg1 <- Treg1[Treg1 %in% rownames(combined)]
vag_exp=AverageExpression(combined,assays = "RNA",features = Treg1,slot="data")
vag_exp_RNA <- data.frame(t(vag_exp$RNA))

col_anno <- data.frame(Stat = c(rep("UP",77),rep("DOWN",74)),row.names = Treg1)


pdf("../plot_20250305/Treg1_heatmap.pdf",width = 30,height = 3)
pheatmap(vag_exp_RNA,scale = "column",legend = TRUE,
         cluster_rows = FALSE,cluster_cols = FALSE,angle = 90,
         color = colorRampPalette(c("blue", "white", "red"))(50),
         gaps_col = 77,annotation_col = col_anno)
dev.off()


png("../plot_20250305/Treg1_heatmap.png",width = 2000,height = 200)
pheatmap(vag_exp_RNA,scale = "column",legend = TRUE,
         cluster_rows = FALSE,cluster_cols = FALSE,angle = 90,
         color = colorRampPalette(c("blue", "white", "red"))(50),
         gaps_col = 77,annotation_col = col_anno)
dev.off()

## Treg2 up down
Treg2 <- c("AEBP1","ARHGEF10","ATN1","CLIP2","COL9A2","EXD3","GAB2","GATA3","NRIP3","P2RY1","PHLDB3","PTGDR2","RIMKLB","SYNE4","TNFSF11","CDC14B","COL5A2","INPP4A","RNF212","SBK1","SLC15A4")
Treg2 <- Treg2[Treg2 %in% rownames(combined)]
vag_exp=AverageExpression(combined,assays = "RNA",features = Treg2,slot="data")
vag_exp_RNA <- data.frame(t(vag_exp$RNA))

col_anno <- data.frame(Stat = c(rep("UP",15),rep("DOWN",6)),row.names = Treg2)


pdf("../plot_20250305/Treg2_heatmap.pdf",width = 10,height = 4)
pheatmap(vag_exp_RNA,scale = "column",legend = TRUE,
         cluster_rows = FALSE,cluster_cols = FALSE,angle = 90,
         color = colorRampPalette(c("blue", "white", "red"))(50),
         gaps_col = 15,annotation_col = col_anno)
dev.off()


png("../plot_20250305/Treg2_heatmap.png",width = 500,height = 200)
pheatmap(vag_exp_RNA,scale = "column",legend = TRUE,
         cluster_rows = FALSE,cluster_cols = FALSE,angle = 90,
         color = colorRampPalette(c("blue", "white", "red"))(50),
         gaps_col = 15,annotation_col = col_anno)
dev.off()


## Treg22 up down
Treg22 <- c("ABCC4","ACAP3","ACCS","C15orf52","C9orf89","CARNS1","CDHR1","CEP85L","CORO2A","DBP","DNAJC6","EPHB6","EVA1C","G0S2","HCK","IL17RE","KBTBD11","KCTD9","KIF13A","L1CAM","LPAR6","NAAA","PER3","PLEC","RAP2A","RNF157","TRIM3","TSC22D1","TTC39C","TUBG2","USP31","WDR47","ZFYVE28","ACTN1","ADAMTS10","AEBP1","AFF3","AK5","AKAP7","ALPK2","APBA2","APOOL","ARMC12","ATP10A","ATP6AP1L","BACH2","BCL2A1","BDH1","BHLHE40","BRSK1","BTLA","C3AR1","CCDC102A","CCR9","CD200","CD38","CDC6","CDCA7L","CDK4","CDT1","CERKL","CFAP36","CPNE5","CRB3","CXCR5","DHRS3","DTHD1","DTX1","EVI5","FAM195A","FHL1","FLOT1","GFI1","GIMAP5","GLB1L2","GLIS3","GPC2","GPR160","GPR174","GPX7","GSE1","H1F0","HAUS4","HIC1","HID1","HIP1R","HVCN1","IER3","IGF1R","ILDR2","INPP5F","IRF8","ITGA4","JUP","KCNK5","KDF1","LCA5L","LRMP","LRRC1","MAGI1","MAN1C1","MATK","MCOLN2","MDC1","MFI2","MSRB2","MT-ATP6","MT-ATP8","MT-CO2","MT-ND4","MT-ND6","NANP","NEFM","NHS","NRIP1","NUAK2","NUDT2","OR7D2","PACSIN1","PCDH1","PHKG1","PLAC8","PLAGL1","POLQ","POU2AF1","PRKCA","PSTPIP2","PTPRO","RAB43","RCC1","RIC3","RIMKLB","RNF144A","RNF207","RRAS2","SATB1","SCML1","SECTM1","SERPINB6","SNTB1","SOS2","SPRY1","SSRP1","SUSD4","TCF7","TLE2","TMCC2","TMEM30B","TONSL","TXK","WWC1","ZBTB10","ZIK1","ZNF227","ZNF253","ZNF264","ZNF320","ZNF431","ZNF442","ZNF518B","ZNF575","ZNF611","ZNF737","ZNF780B","ZNF827","ZNF844","ZNF93","ZNRF3","ZSCAN18")
Treg22 <- Treg22[Treg22 %in% rownames(combined)]
vag_exp=AverageExpression(combined,assays = "RNA",features = Treg22,slot="data")
vag_exp_RNA <- data.frame(t(vag_exp$RNA))

col_anno <- data.frame(Stat = c(rep("UP",31),rep("DOWN",134)),row.names = Treg22)


pdf("../plot_20250305/Treg22_heatmap.pdf",width = 30,height = 3)
pheatmap(vag_exp_RNA,scale = "column",legend = TRUE,
         cluster_rows = FALSE,cluster_cols = FALSE,angle = 90,
         color = colorRampPalette(c("blue", "white", "red"))(50),
         gaps_col = 31,annotation_col = col_anno)
dev.off()


png("../plot_20250305/Treg22_heatmap.png",width = 2000,height = 200)
pheatmap(vag_exp_RNA,scale = "column",legend = TRUE,
         cluster_rows = FALSE,cluster_cols = FALSE,angle = 90,
         color = colorRampPalette(c("blue", "white", "red"))(50),
         gaps_col = 31,annotation_col = col_anno)
dev.off()


## Th17 up down
Th17 <- c("AATK","ABCA1","ABCB1","ADAM10","AHCY","ALG1","AMMECR1","ANK1","ANO6","AP3S2","ATF5","BCCIP","C16orf74","C2CD4B","C4orf46","CASR","CCDC6","CEBPG","CEP97","CERK","CFL2","CMTM6","COMMD3","CR1","CTLA4","DAB1","DNAJC10","DST","DUSP16","EXT1","FAM126A","FAM63B","FBL","FRMD4A","FURIN","FUT10","GDF7","GMDS","GRAMD3","GTF3C4","HADHA","HERC6","HRH4","IKZF3","IL12RB1","IL1R2","INPP5F","JMY","KLHL42","KLHL5","LDLRAD4","LSM10","LTA4H","LTB","MAN1A1","MAP3K4","MGAT4A","MIEN1","MRPL34","NPAS2","PALB2","PANK4","PDDC1","PDE4D","PHF21A","PLXNC1","PPA1","PPIF","PRKRIR","PSD3","PSMG3","PTPN4","RAD54B","RANBP9","RPLP0","SBK1","SEMA6C","SESN1","SKA3","SLAMF1","SLC35F2","SLC35G1","SOCS2","SRD5A3","SYNGAP1","TBC1D4","TLR2","TMED8","TMEM156","TMEM60","TP53INP1","TRAF3IP2","UBAP1","UFC1","UROS","USP10","YEATS4","YWHAH","ZC3H12D","ACTR5","ADARB1","AMIGO2","ARHGAP12","BTG2","BTN3A1","C10orf54","CABLES2","CCND1","CHN2","CLK1","CNNM4","CPNE2","CXorf57","EDARADD","EPB41L5","ERBB3","ERRFI1","F11R","FAM109A","FAM193B","FCGRT","FER","FOXN3","GABARAPL1","GALNT6","GAS7","GRK5","GYLTL1B","ID3","IL10RA","IL21R","INPP5D","INPPL1","ITGB2","JMJD6","KANK3","KIF1B","KLF5","KRTAP5-1","LOXL2","MAGED2","MAT2A","MCC","MICU1","MMP25","MORC4","MPP2","MS4A1","MYADM","NDFIP2","NINJ2","NLRC5","P2RY8","PKNOX1","PLEK2","PLXDC1","PMEL","POFUT2","PSTPIP2","RAB27B","RGCC","RIMKLB","RXRA","S100Z","SAT1","SDK2","SEMA4C","SEMA4D","SERTAD1","SFXN3","SGSM2","SGSM3","SKIL","SLC12A4","SLC20A1","SLC27A3","SMURF2","SNAI1","SNTB1","SPATA32","SRSF7","SUPT20H","SYTL3","TGFBR3","TSPYL2","TUBA1B","TUBA4A","VIMP","XBP1","ZC3HAV1","ZFP36L2","ZNF251","ZNF853","ZNRF3")
Th17 <- Th17[Th17 %in% rownames(combined)]
vag_exp=AverageExpression(combined,assays = "RNA",features = Th17,slot="data")
vag_exp_RNA <- data.frame(t(vag_exp$RNA))

col_anno <- data.frame(Stat = c(rep("UP",95),rep("DOWN",90)),row.names = Th17)


pdf("../plot_20250305/Th17_heatmap.pdf",width = 40,height = 3)
pheatmap(vag_exp_RNA,scale = "column",legend = TRUE,
         cluster_rows = FALSE,cluster_cols = FALSE,angle = 90,
         color = colorRampPalette(c("blue", "white", "red"))(50),
         gaps_col = 95,annotation_col = col_anno)
dev.off()


png("../plot_20250305/Th17_heatmap.png",width = 3000,height = 200)
pheatmap(vag_exp_RNA,scale = "column",legend = TRUE,
         cluster_rows = FALSE,cluster_cols = FALSE,angle = 90,
         color = colorRampPalette(c("blue", "white", "red"))(50),
         gaps_col = 95,annotation_col = col_anno)
dev.off()
