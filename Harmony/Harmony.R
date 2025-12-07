library(harmony)
library(ggplot2)
library(tidyverse)
library(Seurat)

min_cells <- 3
UMAP_neighbors <- 30
UMAP_mindist   <- 0.3
ob.list <- list()
compare <- "SCH_1,SCH_2,SCH_5,SCH_6,SCM_2,SCM_3,SCM_4,SCM_5,SCM_8,SCM_9"
samples <- strsplit(compare, ',')[[1]]
numsap=1
for (each in samples){
  pbmc <- readRDS(paste0(path,'/',each,'_QC.rds'))
      colnames(pbmc@assays$RNA@counts) <- str_replace_all(colnames(pbmc@assays$RNA@counts), '-1',paste0('-',numsap))
      ob <- CreateSeuratObject(counts =pbmc@assays$RNA@counts,project =each,min.cells = min_cells)
      ob$stim <-each
      ob <- NormalizeData(ob)
      numsap=numsap+1
      ob.list[[each]] <- ob
}

seuratObj = merge(x=ob.list[[1]], y=ob.list[[2]])
if(length(ob.list) > 2){
  for (j in 3:length(ob.list)){
    seuratObj = merge(x=seuratObj, y=ob.list[[j]])
  }
}

seuratObj <- FindVariableFeatures(seuratObj,  selection.method = "vst", nfeatures = 2000)
seuratObj <- ScaleData(seuratObj)
seuratObj <- RunPCA(seuratObj, npcs = 20)
seuratObj <- RunHarmony(seuratObj, "stim", plot_convergence = TRUE)
seuratObj <- FindNeighbors(seuratObj, reduction = "harmony", dims = 1:20)
seuratObj <- FindClusters(seuratObj, resolution = 0.05)
seuratObj <- RunUMAP(seuratObj, reduction = "harmony", dims = 1:20)
seuratObj <- RunTSNE(seuratObj, reduction = "harmony", dims = 1:20)
saveRDS(seuratObj, 'Treg.rds')



# reclustering
seuratObj <- subset(seuratObj,seurat_clusters %in% c("0","1","2","5"))

combined <-seuratObj
DefaultAssay(combined) <- "RNA"
combined <- FindVariableFeatures(combined,nfeatures = 2000)
high_varience_gene <- data.frame(VariableFeatures(combined))
combined <- ScaleData(combined, features = VariableFeatures(combined),verbose = FALSE)
combined <- RunPCA(combined, npcs = 20, verbose = FALSE)
# t-SNE and Clustering
combined <- RunUMAP(combined, reduction = "harmony", dims = 1:20,metric = "correlation",n.neighbors=UMAP_neighbors ,min.dist=UMAP_mindist)
combined <- RunTSNE(combined, reduction = "harmony", dims = 1:20)
combined <- FindNeighbors(combined, reduction = "harmony", dims = 1:20)

combined <- FindClusters(combined, resolution = 0.4)
combined.markers <- FindAllMarkers(object = combined, only.pos = F, min.pct = 0.25,base=exp(1))
saveRDS(combined, 'Treg_combined.rds')
