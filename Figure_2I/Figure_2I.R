# The mapfile is a list of contigs for a single sample. The first column is the sample name, and the second column is the path to the contig file.
list <- read.table(mapfile, header=FALSE, sep="\t")

list[,1] <- gsub("_", "-", list[,1])

for (i in 1:nrow(list)) {
        assign(list[i,1], read.csv(list[i,2]))
}

contig_list <- list()

for (i in 1:nrow(list)) {
        contig_list[[i]] <- get(list[i,1])
}

combined <- combineTCR(contig_list, 
                samples = list[,1],
                ID = rep("TCR", nrow(list)),
                removeNA = TRUE,
                removeMulti = T,
                filterMulti = T,
                filterNonproductive = T)

seurat <- readRDS('Treg_combined_celltype.rds')
seurat <- combineExpression(combined, seurat,
                            cloneCall="strict",
                            group.by = "sample",
                            proportion = FALSE,
                            chain = "both",
                            filterNA = FALSE,
                            addLabel = TRUE,
                            cloneSize=c(Single=1, Small=2, Medium=20, Large=100, Hyperexpanded=200))

for ( i in c('Hyperexpanded','Large','Medium','Small','Single')){
seurat[[i]] <- ''
seurat[[i]][grep(i,seurat[['cloneSize']])] <- i
}
#seurat$cloneSize <-  factor(seurat$cloneSize,levels = rev(levels(seurat$cloneSize)))
seurat$cloneSize <-  factor(seurat$cloneSize,levels = names(table(seurat[['cloneSize']])[table(seurat[['cloneSize']])>0]))
pdf('out_pies.pdf',height=5,width=10)
p <- CellStatPlot(seurat, plot_type = "pies", rows = rev(c('Hyperexpanded','Large','Medium','Small','Single')), group_by = "stim", ident = "celltype",
                show_row_names = TRUE, show_column_names = TRUE, column_names_side = "top",
                cluster_columns = FALSE, row_names_side = "left",cluster_rows = FALSE)
print(p)
dev.off()

pdf('out_bar.pdf',height=7,width=10)
p <- CellStatPlot(seurat,ident = "cloneSize", group_by = "stim", frac = "group",
                position = "stack",swap = TRUE)
print(p)
dev.off()

