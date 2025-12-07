## pySCENC shell anaylysis
# pyscenic grn \
#         --num_workers 20 \
#         --output adj.tsv \
#         --method grnboost2 \
#         --seed 777 \
#         original.loom \
#         hs_hgnc_tfs.txt

# pyscenic ctx \
#         adj.tsv \
#         hg38__refseq-r80__10kb_up_and_down_tss.mc9nr.feather \
#         --annotations_fname motifs-v9-nr.hgnc-m0.001-o0.0.tbl \
#         --expression_mtx_fname original.loom \
#         --mode "dask_multiprocessing" \
#         --output reg.csv \
#         --num_workers 20 \
#         --mask_dropouts

# pyscenic aucell \
#         original.loom \
#         reg.csv \
#         --output pySCENIC_result.loom \
#         --num_workers 20

## python implementation
# import loompy as lp
# import pandas as pd
# from pyscenic.rss import regulon_specificity_scores
# from pyscenic.binarization import binarize
# lf = lp.connect("pySCENIC_result.loom", mode='r+', validate=False)
# auc_mtx = pd.DataFrame(lf.ca.RegulonsAUC, index=lf.ca.CellID)
# lf.close()
# auc_mtx.columns=auc_mtx.columns.str.replace("\(\+\)","")
# auc_mtx.to_csv("auc_mtx.csv")

# clus=pd.read_csv(Barcode_clus,index_col=0)
# clus1 = clus.loc[auc_mtx.index]
# rss_cellType = regulon_specificity_scores( auc_mtx, clus1['Cluster'] )

# rss_cellType.to_csv("rss_cellType.csv")

# #Select the top n regulons from each cell type
# cats = list(set(clus1['Cluster']))
# topreg = []
# for i,c in enumerate(cats):
#     topreg.extend(
#         list(rss_cellType.T[c].sort_values(ascending=False)[:top_num].index)
#     )
# topreg = list(set(topreg))
# topn=pd.Series(topreg)
# topn.to_csv("topreg.csv",header=False,index=False)

# #Generate a Z-score for each regulon to enable comparison between regulons
# auc_mtx_Z = pd.DataFrame( index=auc_mtx.index )
# for col in list(auc_mtx.columns):
#     auc_mtx_Z[ col ] = ( auc_mtx[col] - auc_mtx[col].mean()) / auc_mtx[col].std(ddof=0)

# auc_mtx_Z.to_csv("auc_mtx_Z.csv")


# #Generate a binary regulon activity matrix
# binary_mtx, auc_thresholds = binarize( auc_mtx, num_workers=25 )
# binary_mtx.to_csv("binary_mtx.csv")

library(SCopeLoomR)
library(vctrs)
library(rlang)
library(tidyverse)
library(scales)
library(pheatmap)
library(argparse)
library(SCENIC)

auc_mtx_Z <- read.table("auc_mtx_Z.csv",sep=',',header = T,row.names=1,stringsAsFactors = F,check.names=F)
m1 <- match(regulon_plot$V1,colnames(auc_mtx_Z))
auc_mtx_Z_plot <- auc_mtx_Z[,m1]

# Barcode_clus.csv barcode and list of cell types
barcode_clus <- read.table("Barcode_clus.csv",sep=',',header = T,row.names=1,stringsAsFactors = F)
n1 <- na.omit(match(rownames(barcode_clus),rownames(auc_mtx_Z_plot)))
auc_mtx_Z_plot1 <- auc_mtx_Z_plot[n1,]
auc_mtx_Z_plot2 <- t(auc_mtx_Z_plot1)
rownames(auc_mtx_Z_plot2) <- regulon_plot_num$gene_has_num

barcode_clus1 <- as.data.frame(barcode_clus[rownames(auc_mtx_Z_plot1),])
rownames(barcode_clus1) <- rownames(auc_mtx_Z_plot1)
colnames(barcode_clus1) <- 'Cluster'


cluster_number <- length(unique(barcode_clus1$Cluster))
clus_col <- hue_pal()(cluster_number)
clus_level <- sort(unique(barcode_clus1$Cluster))


barcode_clus11 <- data.frame()
for (i in clus_level){
  bar_clus <- filter(barcode_clus1,Cluster==i)
  barcode_clus11 <- rbind(barcode_clus11,bar_clus)
}

auc_mtx_Z_plot22 <- auc_mtx_Z_plot2[,rownames(barcode_clus11)]

barcode_clus11$Cluster <-factor(barcode_clus11$Cluster,levels = clus_level)
Cluster_cols <- clus_col
names(Cluster_cols) <- clus_level
barcode_clus1_group <- cumsum(summary(barcode_clus11$Cluster))
barcode_clus1_group2 <- barcode_clus1_group[1:(length(clus_level)-1)]

limits=c(-3,3)
auc_mtx_Z_plot22[auc_mtx_Z_plot22<limits[1]] <- limits[1]
auc_mtx_Z_plot22[auc_mtx_Z_plot22>limits[2]] <- limits[2]

ann_colors = list(Cluster=Cluster_cols)

# Fig 2E
pdf(file="AUCell_heatmap.pdf", onefile=F)
pheatmap(auc_mtx_Z_plot22,annotation_col=barcode_clus11,annotation_colors = ann_colors,
         fontsize_row =4,cellheight = 5,cluster_cols = FALSE,cluster_rows = T,
         show_rownames = TRUE, show_colnames = FALSE, main ='',gaps_col=barcode_clus1_group2)
dev.off()

binary_mtx <- read.table('binary_mtx.csv',sep=',',header = T,row.names=1,stringsAsFactors = F,check.names=F)
binary_mtx_plot <- binary_mtx[colnames(auc_mtx_Z_plot22),]
binary_mtx_plot1 <- binary_mtx_plot[,colnames(auc_mtx_Z_plot1)]
binary_mtx_plot2 <- t(binary_mtx_plot1)
rownames(binary_mtx_plot2) <- regulon_plot_num$gene_has_num

# Fig s3J
pdf(file="binary_heatmap.pdf", onefile=F)
pheatmap(binary_mtx_plot2,color=c('#4E7DB8','#E1635C'),annotation_col=barcode_clus11,annotation_colors = ann_colors,fontsize_row =4,cellheight = 5,
         cluster_cols = FALSE,cluster_rows = T,  show_rownames = TRUE, show_colnames = FALSE, main ='',
         legend_breaks = c(0.25,0.75),legend_labels = c("off","on"),gaps_col=barcode_clus1_group2)
dev.off()

# Fig 2F
library(SCENIC)
rss <- read.delim("rss_cellType.csv",sep = ',',header = T,row.names = 1,stringsAsFactors=F)
celltype = rownames(rss)
rss <- data.frame(t(as.matrix(rss)))
colnames(rss) <- celltype


rssRanklist <- list()
for(i in 1:length(celltype)) {
  
  data_rank_plot <- cbind(as.data.frame(rownames(rss)),
                          as.data.frame(rss[,celltype[i]]))
  
  colnames(data_rank_plot) <- c("TF", "celltype")
  data_rank_plot=na.omit(data_rank_plot)
  data_rank_plot <- data_rank_plot[order(data_rank_plot$celltype,decreasing=T),]
  data_rank_plot$rank <- seq(1, nrow(data_rank_plot))
  
  p <- ggplot(data_rank_plot, aes(x=rank, y=celltype)) + 
    geom_point(size=3, shape=16, color="#1F77B4",alpha =0.4)+
    geom_point(data = data_rank_plot[1:6,],
               size=3, color='#DC050C')+ 
    theme_bw()+
    theme(axis.title = element_text(colour = 'black', size = 12),
          axis.text = element_text(colour = 'black', size = 10),
          axis.text.x = element_blank(),
          axis.ticks.x = element_blank())+
    labs(x='Regulons Rank', y='Specificity Score',title =celltype[i])+
    geom_text_repel(data= data_rank_plot[1:6,],
                    aes(label=TF), color="black", size=3, fontface="italic", 
                    arrow = arrow(ends="first", length = unit(0.01, "npc")), box.padding = 0.2,
                    point.padding = 0.3, segment.color = 'black', 
                    segment.size = 0.3, force = 1, max.iter = 3e3)
  rssRanklist[[i]] <- p
}

library(cowplot)
p <- plot_grid(rssRanklist[[1]],rssRanklist[[2]],rssRanklist[[3]],rssRanklist[[4]],rssRanklist[[5]],rssRanklist[[6]],rssRanklist[[7]],rssRanklist[[8]],rssRanklist[[9]])
ggsave('rssRank_plot.png',height=15,width=12)
ggsave('rssRank_plot.pdf',height=15,width=12)

