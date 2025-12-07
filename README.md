# Single-cell Transcriptome and TCR Integrated Analysis Complete Workflow

## Project Overview

This project provides a comprehensive single-cell transcriptome data analysis workflow that integrates gene expression data and T-cell receptor (TCR) sequencing data. Through multi-level bioinformatics analysis, it deeply explores the transcriptional regulatory mechanisms, clone dynamics, and functional characteristics of immune cells.

## Complete Analysis Workflow

### Phase 1: Single-cell Transcriptome Data Analysis

#### 1. Single Sample Preprocessing and Quality Control 

**Function**: Basic processing and quality control of individual samples
- 10X Genomics data reading and basic filtering
- Strict quality control (mitochondrial genes, hemoglobin genes)
- DoubletFinder doublet detection and removal
- Preliminary clustering and marker gene identification

#### 2. Multi-sample Integration and Batch Correction 

**Function**: Multi-sample data integration and batch effect correction
- Harmony algorithm for batch effect correction between samples
- Cell subset selection and fine clustering
- TSNE and UMAP visualization

#### 3. Cell Type Annotation and Visualization 

**Function**: Cell type identification and visualization analysis
- Cell type annotation based on predefined marker genes
- Cluster TSNE plots and marker gene dot plots
- Cell type-specific visualization

### Phase 2: Functional Analysis Modules

#### 4. Differential Expression and Functional Enrichment Analysis 

**Function**: Gene expression differences and functional pathway analysis
- Cluster-specific marker gene identification
- GO and GSEA functional enrichment analysis 

#### 5. Pseudobulk Differential Expression Analysis 

**Function**: Bulk-level analysis based on cell types
- Construct pseudobulk expression matrices by cell type
- DESeq2 differential expression analysis (adjusted for sex and age)

#### 6. Transcriptional Regulatory Network Analysis 

**Function**: Transcription factor regulatory network inference
- **Three-stage pySCENIC analysis**:
  - GRNBoost2 co-expression network inference
  - RcisTarget motif enrichment analysis
  - AUCell regulon activity scoring
- Regulon specificity score (RSS) analysis
- Heatmap and ranking plot visualization

### Phase 3: TCR Data Integration Analysis

#### 7. TCR Sequencing Data Integration 

**Function**: TCR clone data integration and visualization
- Multi-sample TCR contig file reading and processing
- TCR data integration using scRepertoire package
- Clone size classification and statistics
- Integration with single-cell transcriptome data
