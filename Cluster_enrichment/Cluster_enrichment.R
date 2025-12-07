# Fig 2B top10 heatmap
min.pct <- 0.25
combined <- readRDS('Treg_combined.rds')
combined.markers <- FindAllMarkers(object = combined, only.pos = F, min.pct = 0.25,base=exp(1))
colnames(combined.markers)[7] <- 'Gene_name'
top_markers <- combined.markers %>% group_by(cluster) %>% top_n(10, avg_logFC)
genes<-top_markers$Gene_name
Idents(combined) <- factor(combined$seurat_clusters,levels = c(0,7,1,2,3,4,5,6,8,9))
p <- DoHeatmap(combined,features=genes) + scale_fill_gradientn(colors = colorRampPalette(c("navy", "white", "firebrick3"))(100))
ggsave("top10_heatmap.pdf",p,width= 6, height= 10)


# DGE enrichment
combined <- readRDS('Treg_combined_celltype.rds')
Idents(object = combined)<-factor(combined$celltype)
DefaultAssay(combined) <- "RNA" # 20191118   https://github.com/satijalab/seurat/issues/1717

##Find All Markers
gene.names <- read.table(file = "gene.tsv",sep = '\t',header = F,stringsAsFactors = FALSE)  
# # gene.tsv is a file containing gene IDs and gene names, with each gene occupying one line and the gene ID and gene name separated by a tab.
# ENSG00000237613 FAM138A
# ENSG00000186092 OR4F5
# ENSG00000238009 AL627309.1
# ENSG00000239945 AL627309.3
# ENSG00000239906 AL627309.2
gene.names$V2 <- make.unique(gene.names$V2)
colnames(gene.names) <- c("Gene","Gene_name")
combined.markers <- FindAllMarkers(object = combined, only.pos = F, min.pct = min.pct,logfc.threshold=0,base=exp(1),test.use = 'MAST',latent.vars = c('patient_sex','patient_age'))
colnames(combined.markers)[7] <- 'Gene_name'
combined.markers <- left_join(combined.markers, gene.names, by="Gene_name")
combined.markers <- combined.markers[,c(8,7,6,2,1,5,3,4)]
cluster <- unique(combined.markers$cluster)

data <- filter(combined.markers,cluster == 'Cytotoxic+')
write.table(data,'Cluster_Cytotoxic+_diff.xls',quote=F,row.names=F,col.names=T,sep='\t')
data1 <- filter(combined.markers,cluster == 'Cytotoxic+', p_val_adj < 0.05, avg_logFC > 0)
write.table(data1,'Cluster_Cytotoxic+_diff_significant.xls',quote=F,row.names=F,col.names=T,sep='\t')


library(clusterProfiler)
go <- read.delim(go,header=TRUE,sep='\t')
term2gene_bp <- go[go[,'go_ontology']=='BP',c('go_id','gene_id')]
term2name_bp <- go[go[,'go_ontology']=='BP',c('go_id','go_term')]
term2gene_cc <- go[go[,'go_ontology']=='CC',c('go_id','gene_id')]
term2name_cc <- go[go[,'go_ontology']=='CC',c('go_id','go_term')]
term2gene_mf <- go[go[,'go_ontology']=='MF',c('go_id','gene_id')]
term2name_mf <- go[go[,'go_ontology']=='MF',c('go_id','go_term')]

clus<-read.delim('Cluster_Cytotoxic+_diff_significant.xls',header=T,sep='\t')
clustergene <- as.character(clus[,1])
backgene <- as.character(read.delim('backgene.csv',header=TRUE,sep=',')[,1])
# backgene.csv is a background gene set, a file containing the IDs and names of background genes. Each gene occupies one line, with the gene ID and gene name separated by a comma.
# ENSG00000243485 MIR1302-2HG
# ENSG00000237613 FAM138A
# ENSG00000186092 OR4F5
# ENSG00000238009 AL627309.1
# ENSG00000239945 AL627309.3
# ENSG00000239906 AL627309.2
BPenrich <- enricher(gene=clustergene,minGSSize = 0,universe=backgene,TERM2GENE=term2gene_bp,TERM2NAME=term2name_bp,pAdjustMethod='BH',pvalueCutoff=1,qvalueCutoff=1)
CCenrich <- enricher(gene=clustergene,minGSSize = 0,universe=backgene,TERM2GENE=term2gene_cc,TERM2NAME=term2name_cc,pAdjustMethod='BH',pvalueCutoff=1,qvalueCutoff=1)
MFenrich <- enricher(gene=clustergene,minGSSize = 0,universe=backgene,TERM2GENE=term2gene_mf,TERM2NAME=term2name_mf,pAdjustMethod='BH',pvalueCutoff=1,qvalueCutoff=1)

BPenrich <- as.data.frame(BPenrich)
BPenrich <- subset(BPenrich,select=-qvalue)
Category <- rep('BP',time=nrow(BPenrich))
BPenrich <- cbind(Category,BPenrich)

CCenrich <- as.data.frame(CCenrich)
CCenrich <- subset(CCenrich,select=-qvalue)
Category <- rep('CC',time=nrow(CCenrich))
CCenrich <- cbind(Category,CCenrich)

MFenrich <- as.data.frame(MFenrich)
MFenrich <- subset(MFenrich,select=-qvalue)
Category <- rep('MF',time=nrow(MFenrich))
MFenrich <- cbind(Category,MFenrich)

GOenrich <- rbind(BPenrich,CCenrich,MFenrich)

# Fig 2G barplot
term <- c("response to interferon-gamma","type I interferon signaling pathway","cellular response to type I interferon","interferon-gamma-mediated signaling pathway")
Cluster_Cytotoxic_4 <- GOenrich[GOenrich$Description %in% term,]
Cluster_Cytotoxic_4_sorted <- Cluster_Cytotoxic_4 %>%
  arrange(desc(p.adjust)) %>%  
  mutate(Description = factor(Description, levels = Description))  

p <- ggplot(Cluster_Cytotoxic_4_sorted, 
           aes(x = -log10(p.adjust), y = Description)) + 
  geom_bar(stat = "identity", fill = "#F8766D", width = 0.4) + 
  labs(
    title = "Interferon signaling",
    x = "-log10(p adjust)",
    y = ""
  ) +
  theme_minimal() +
  theme(
    panel.grid.major.y = element_blank(),
    panel.grid.minor = element_blank()
  ) +
  scale_x_continuous(limits = c(0, 1.8), breaks = seq(0, 1.8, 0.5))
ggsave("top4_Interferon_signaling.pdf",p,width= 6, height= 4)

# Fig 3B bubble plot
library(scplotter)
term <- c("protein targeting to ER","ATP synthesis coupled electron transport","oxidative phosphorylation","response to unfolded protein","respiratory electron transport chain","lymphocyte differentiation","response to hypoxia","positive regulation of cytokine production","endoplasmic reticulum unfolded protein response","response to oxygen levels","ATP metabolic process")
enrichment_data <- GOenrich[GOenrich$Description %in% term,]
p <- EnrichmentPlot(enrichment_data, plot_type = "dot",top_term = 100)
ggsave("enrich_dot.pdf",p,width= 10, height= 10)


# Fig 3E fragility score
gene <- c("IL7R","CD69","LGALS1","CSF2","TBX21","MTOR","IL6","GAPDH","IFNG","CCR5","CXCR3","ITGAE","RORC","IL13","CD28","CCR2","CCL4","KLRG1","HIF1A","BATF","PDCD1","IL17A","RORA","STAT3","IL22","ICOS","CXCR6","CD58","CCL5","CD27","IL2")
combined <- readRDS('Treg_combined_celltype.rds')
fragility_genes <- list (gene)
combined <- AddModuleScore(
  object = combined,
  features = fragility_genes,
  name = "fragility_score",
  ctrl = 100 
)
combined$fragility_score <- combined$fragility_score1
p <- VlnPlot(combined, features = "fragility_score", 
                    group.by = "celltype",pt.size=0)
ggsave("fragility_score.pdf",p,width= 8, height= 6)

