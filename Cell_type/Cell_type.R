# cat celltype
# Cluster celltype
# 0       Naive
# 1       FOXP3+
# 2       Memory
# 3       KLRB+
# 4       LGALS3+
# 5       RUNX1+
# 6       Cytotoxic+
# 7       Naive
# 8       CD79A+
# 9       MKi67+
combined <- readRDS('Treg_combined.rds')
celltype <- "celltype_annotation.txt"
CT <- read.delim(celltype,sep = "\t",header = T,stringsAsFactors = F)
metadata0 <- combined@meta.data
metadata0$barcode <- rownames(metadata0)
metadata0$seurat_clusters <- as.character(metadata0$seurat_clusters)
CT$Cluster <- as.character(CT$Cluster)
metadata <- left_join(metadata0,CT,by = c("seurat_clusters" = "Cluster"))
rownames(metadata) <- metadata$barcode
combined@meta.data <- metadata
saveRDS(combined, 'Treg_combined_celltype.rds')

# fig s3B TSNE plot
combined <- readRDS('Treg.rds')
tsne_p <- DimPlot(combined, reduction = "tsne",label = T)
ggsave("cluster_TSNE.pdf",tsne_p,width= 8, height= 6)

# fig s3C gene dotplot
gene <- c("PTPRC","CD3D","CD3G","CD3E","CD8A","CD8B","CD4","IL7R","CD19","CD79A","CD79B","MS4A1","BANK1","NKG7","GNLY","NCAM1","KLRD1","PPBP","PF4","TUBB1","CLEC1B","CD14","FCGR3A","S100A12","FCN1","CD1C","CD1E","FCER1A","GZMB","PTCRA","SCT","DNASE1L3","CPA3","CD34","LAPTM4B","HBD","GYPB") 
p <- DotPlot(combined,features=gene)+
        theme(axis.text.x = element_text(angle = 90,vjust = 0.5,hjust = 1,face = "bold",size = 15),
        axis.text.y = element_text(size = 15),
        axis.title = element_text(face = "bold"))
ggsave("dotplot.pdf",p,width= 8, height= 5)

# fig 2C cell type TSNE plot
combined <- readRDS('Treg_combined_celltype.rds')
tsne_p <- DimPlot(combined, reduction = "tsne",label = T,group.by = "celltype")
ggsave("Celltype_TSNE.pdf",tsne_p,width= 8, height= 6)
