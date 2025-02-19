library(data.table)
library(GenomicRanges)
library(Matrix)
library(strex)
library(qs)
library(Seurat)
library(Signac)
library(ArchR)
library(ggplot2)
library(GSEABase)
library(AUCell)
library(viridis)
library(ggrastr)

###########################
## Seurat obj generation ##
###########################

# barcode matching
atac <- fread("ATAC/barcodes.tsv.gz", header = T)
atac$x <- sub("chromap#","",atac$x)

rna <- fread("RNA/barcodes.tsv.gz", header = T)

bc <- atac[atac$x %in% rna$x,]

# atac data
peaks <- readMM("ATAC/matrix.mtx.gz") # peak matrix generated with ArchR
colnames(peaks) <- fread("ATAC/barcodes.tsv.gz", header = T)$x
rownames(peaks) <- fread("ATAC/features.tsv.gz", header = T)$x

colnames(peaks) <- sub("chromap#","",colnames(peaks))

peaks <- peaks[,colnames(peaks) %in% bc$x]

# rna data
genes <- readMM("RNA/matrix.mtx.gz") # GEX matrix filtered by UMI rank knee plot
colnames(genes) <- fread("RNA/barcodes.tsv.gz", header = T)$x
rownames(genes) <- fread("RNA/features.tsv.gz", header = T)$x

genes <- genes[,colnames(genes) %in% bc$x]

# seurat obj
seurat <- CreateSeuratObject(counts = genes)
archr <- qread("ATAC/ArchRProject.peakCall.qs")

seurat[['ATAC']] <- CreateChromatinAssay(counts = peaks, ranges = getPeakSet(archr))

# meta
seurat$cellbarcode <- sub("-.*","",rownames(seurat@meta.data))
seurat$sampleID <- sub("Macrophages_","",sub(".*-","",rownames(seurat@meta.data)))
seurat$state <- sub("_.*","",seurat$sampleID)
seurat$timepoint <- sub("_.*","",str_after_first(seurat$sampleID, "_"))
seurat$timepoint[seurat$timepoint == "unstim"] <- "0h"

seurat$stateAndTimepoint <- paste0(seurat$state,"-",seurat$timepoint)

# filter too high collision rate
freq <- table(seurat@meta.data$cellbarcode)
seurat@meta.data$class <- "multiplet"
seurat@meta.data$class[seurat@meta.data$cellbarcode %in% names(freq[freq == 1])] <- "singlet"
seurat@meta.data$nucleiInDroplet <- as.numeric(freq[match(seurat@meta.data$cellbarcode,names(freq))])

ggplot(seurat@meta.data, aes(as.factor(nucleiInDroplet), log10(nFeature_RNA))) +
  geom_boxplot(fill = "forestgreen",alpha = .5,outlier.shape = NA, color = "black") +
  theme_minimal() +
  xlab("") + ylab("log10(Genes)") +
  theme(axis.title = element_text(color = "black", size = 16),
        axis.text = element_text(color = "black", size = 12)) +
  ggplot(seurat@meta.data, aes(as.factor(nucleiInDroplet), log10(nFeature_ATAC))) +
  geom_boxplot(fill = "steelblue",alpha = .5,outlier.shape = NA, color = "black") +
  theme_minimal() +
  xlab("") + ylab("log10(Peaks)") +
  theme(axis.title = element_text(color = "black", size = 16),
        axis.text = element_text(color = "black", size = 12))

# RNA: dip after 5 nuclei
# ATAC: similar to RNA

# filter out > 5 nuclei in droplet
cbKeep <- names(freq[freq <= 5])
seurat <- subset(seurat, subset = cellbarcode %in% cbKeep)


######################################
### RNA QC, normalization, dim red ###
######################################

seurat[["percent.mt"]] <- PercentageFeatureSet(seurat, pattern = "^MT-")
seurat$log_nCount_RNA <- log10(seurat$nCount_RNA)
seurat$log_nFeature_RNA <- log10(seurat$nFeature_RNA)

v1 <- VlnPlot(seurat, features = c("log_nFeature_RNA", "log_nCount_RNA", "percent.mt"), ncol = 3, pt.size = 0.1)
p1 <- FeatureScatter(seurat, feature1 = "nCount_RNA", feature2 = "percent.mt")
p2 <- FeatureScatter(seurat, feature1 = "nCount_RNA", feature2 = "nFeature_RNA")
v1 | (p1 + p2)

# RNA normalization done with scripts/rna_normalisation.py
normRNA <- Matrix::readMM("combined/matrix.RNA.matched.normalised.mtx.gz")
colnames(normRNA) <- fread("combined/barcodes.RNA.matched.tsv.gz", header = T)$x
rownames(normRNA) <- fread("combined/features.RNA.matched.tsv.gz", header = T)$x

seurat@assays$RNA@data <- as.matrix(normRNA[,colnames(normRNA) %in% colnames(seurat)])
DefaultAssay(seurat) <- "RNA"
seurat <- FindVariableFeatures(seurat)
seurat <- RunPCA(seurat)


#######################################
### ATAC QC, normalization, dim red ###
#######################################

DefaultAssay(seurat) <- "ATAC"
seurat <- RunTFIDF(seurat)
seurat <- FindTopFeatures(seurat, min.cutoff = 'q0')
seurat <- RunSVD(seurat)
seurat <- RunUMAP(seurat, reduction = 'lsi', dims = 2:50, reduction.name = "umap.atac", reduction.key = "atacUMAP_")

seurat@meta.data$log10_nCount_ATAC <- log10(seurat@meta.data$nCount_ATAC)
FeaturePlot(seurat, "log10_nCount_ATAC")

# ther are some oddly separated cells (~800) in the ATAC embedding
# remove these cells and repeat basic norm and dim reduction for both RNA and ATAC
cellsToRemove <- rownames(seurat@meta.data) %in% rownames(seurat@reductions$umap.atac@cell.embeddings[seurat@reductions$umap.atac@cell.embeddings[,1] > 5,])
cellsToRemove <- colnames(seurat)[cellsToRemove]

seurat <- subset(seurat, cells = cellsToRemove, invert = T)

qsave(seurat, "combined/seuratObj.full.filtered.qs")

writeMM(peaks, "combined/matrix.ATAC.matched.filt.mtx")
write.table(colnames(peaks), "combined/barcodes.ATAC.matched.filt.tsv", sep = "\t", row.names = F, quote = F)
write.table(rownames(peaks), "combined/features.ATAC.matched.filt.tsv", sep = "\t", row.names = F, quote = F)

genes <- genes[,!colnames(genes) %in% cellsToRemove]

writeMM(genes, "combined/matrix.RNA.matched.filt.mtx")
write.table(colnames(genes), "combined/barcodes.RNA.matched.filt.tsv", sep = "\t", row.names = F, quote = F)
write.table(rownames(genes), "combined/features.RNA.matched.filt.tsv", sep = "\t", row.names = F, quote = F)


###########
### WNN ###
###########

seurat <- FindMultiModalNeighbors(seurat, reduction.list = list("pca", "lsi"), dims.list = list(1:50, 2:50))
seurat <- RunUMAP(seurat, nn.name = "weighted.nn", reduction.name = "wnn.umap", reduction.key = "wnnUMAP_")
umap <- data.frame(Reductions(seurat, 'wnn.umap')@cell.embeddings)


#########################
### Signature scoring ###
#########################

exprMat <- as(seurat[['RNA']]@data,"dgCMatrix")

M1genes <- read.csv("M1_signature.txt",header=F) # provided in repo
M2genes <- read.csv("M2_signature.txt",header=F) # provided in repo
M1geneSet <-  GeneSet(M1genes$V1, setName ="M1")
M2geneSet <-  GeneSet(M2genes$V1, setName ="M2")
geneSets <- GeneSetCollection(list(M1geneSet,M2geneSet))
geneSets <- subsetGeneSets(geneSets, rownames(exprMat))

# Random sets
set.seed(321)
extraGeneSets <- c(
  GeneSet(sample(rownames(exprMat), 20), setName="Random (20g)"),
  GeneSet(sample(rownames(exprMat), 200), setName="Random (200g)"))

BPPARAM = BiocParallel::MulticoreParam(6)
cells_AUC <- AUCell_run(exprMat, geneSets, BPPARAM=BPPARAM)

auc <- data.frame(t(getAUC(cells_AUC)))
auc$state <- sub("_.*","",str_after_nth(rownames(auc),"_",1))
auc$timepoint <- sub("_.*","",str_after_nth(rownames(auc),"_",2))
auc$timepoint[auc$timepoint == "unstim"] <- "0h"
auc$stateAndTimepoint <- factor(paste0(auc$state,"-",auc$timepoint), levels = c("M0-0h",
                                                                                paste0("M1-",unique(auc$timepoint)[-1]),
                                                                                paste0("M2-",unique(auc$timepoint)[-1])))

auc$umap1 <- umap$wnnUMAP_1[match(rownames(auc),rownames(umap))]
auc$umap2 <- umap$wnnUMAP_2[match(rownames(auc),rownames(umap))]

umapcols <- c("#33CCEE",
              c("#CEF19D","#77BD98","#398684","#094869"),
              c("#FEDA84","#FF9B83","#976393","#43457F"))
names(umapcols) <- levels(umap$stateAndTimepoint)

auc$M1[auc$M1 > quantile(auc$M1,.99)] <- quantile(auc$M1,.99)
auc$M2[auc$M2 > quantile(auc$M2,.99)] <- quantile(auc$M2,.99)


# load source data to generate plot (Figure2/fig2bc_source_data.csv)
ggplot(auc[sample(1:nrow(auc),nrow(auc)),], aes(umap1,umap2,color=stateAndTimepoint)) +
  ggrastr::geom_point_rast(size=.2) +
  theme_void() + scale_color_manual(values = umapcols, name = "") +
  guides(colour = guide_legend(override.aes = list(size=4))) +
  ggplot(auc[sample(1:nrow(auc),nrow(auc)),], aes(umap1,umap2,color=M1)) + ggrastr::geom_point_rast(size=.2) + theme_void() + scale_color_viridis(name = "M1 marker\nAUC\nscore") +
  ggplot(auc[sample(1:nrow(auc),nrow(auc)),], aes(umap1,umap2,color=M2)) + ggrastr::geom_point_rast(size=.2) + theme_void() + scale_color_viridis(name = "M2 marker\nAUC\nscore")
