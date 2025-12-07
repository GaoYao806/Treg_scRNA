library(dplyr)
library(Seurat)
library(ggplot2)
library(patchwork)
library(DoubletFinder)

compare <- "SCH_1,SCH_2,SCH_5,SCH_6,SCM_2,SCM_3,SCM_4,SCM_5,SCM_8,SCM_9"
samples <- strsplit(compare, ",")[[1]]
for (sample in samples) {
pbmc.data <- Read10X(data.dir = "filtered_feature_bc_matrix")
pbmc <- CreateSeuratObject(counts = pbmc.data, min.cells  = 3, project = "sample")
mito_genes <- grep("^MT-", rownames(pbmc@assays$RNA), value = TRUE)
HB_genes <- grep("^HB[ABEGMQZ]", rownames(pbmc@assays$RNA), value = TRUE)
pbmc[["percent.mt"]] <- PercentageFeatureSet(pbmc, features = mito_genes)
pbmc[["percent.HB"]] <- PercentageFeatureSet(pbmc, features = HB_genes)
pbmc <- subset(pbmc, subset = nFeature_RNA > 200 & percent.mt < 5 & percent.HB < 5)
pbmc <- NormalizeData(pbmc, normalization.method = "LogNormalize", scale.factor = 10000)
pbmc <- FindVariableFeatures(pbmc, selection.method = "vst", nfeatures = 2000)

varFet <- VariableFeatures(pbmc)
pbmc <- ScaleData(pbmc, features = varFet)
pbmc <- RunPCA(pbmc, features = varFet, npcs = 20)
pbmc <- FindNeighbors(pbmc, dims = 1:10)
pbmc <- FindClusters(pbmc, resolution = 0.6)
sweep.res.list <- paramSweep(pbmc, PCs = 1:10, sct = FALSE)
sweep.stats <- summarizeSweep(sweep.res.list, GT = FALSE)
bcmvn <- find.pK(sweep.stats)
bcmvn <-as.data.frame(bcmvn)
mpK<-as.numeric(as.vector(bcmvn$pK[which.max(bcmvn$BCmetric)]))
annotations <- pbmc@meta.data$seurat_clusters
homotypic.prop <- modelHomotypic(annotations)
nExp_poi <- round(0.075*nrow(pbmc@meta.data))
nExp_poi.adj <- round(nExp_poi*(1-homotypic.prop))
pbmc <- doubletFinder(pbmc, PCs = 1:20, pN = 0.25, pK = mpK, nExp = nExp_poi, reuse.pANN = NULL, sct = FALSE)

mypANN=paste0('DF.classifications_0.25_',mpK,'_',nExp_poi)
mypANN2=paste0('pANN_0.25_',mpK,'_',nExp_poi)
mypANN_adj =paste0('DF.classifications_0.25_',mpK,'_',nExp_poi.adj)
pbmc <- doubletFinder(pbmc, PCs = 1:20, pN = 0.25, pK = mpK, nExp = nExp_poi.adj, reuse.pANN = mypANN2, sct = FALSE)

SingletCell<-as.vector(rownames((pbmc@meta.data%>%filter(get(mypANN_adj)=='Singlet'))))
pbmc<-subset(pbmc,cells=SingletCell)
varFet<-VariableFeatures(object = pbmc)
pbmc <- ScaleData(object = pbmc,  features= varFet ,vars.to.regress = c("nCount_RNA", "percent.HB","percent.mt"),display.progress = FALSE)
pbmc <- RunPCA(object = pbmc, features = varFet, do.print = F)
pbmc <- FindNeighbors(pbmc, dims = 1:20)
pbmc <- FindClusters(object = pbmc, resolution = 0.6)
pbmc <- RunTSNE(object = pbmc, dims.use = 1:20, do.fast = TRUE)
pbmc <- RunUMAP(object = pbmc, dims = 1:20,metric = "correlation")
pbmc.markers <- FindAllMarkers(pbmc, only.pos = TRUE, min.pct = 0.25, logfc.threshold = 0)

saveRDS(pbmc, file = paste0(sample,"_QC.rds"))}

