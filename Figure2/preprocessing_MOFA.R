################################
### Per polarization objects ###
################################

polarizaiton <- "M1"

genes <- readMM("combined/matrix.RNA.matched.filt.mtx")
colnames(genes) <- fread("combined/barcodes.RNA.matched.filt.tsv")$x
rownames(genes) <- fread("combined/features.RNA.matched.filt.tsv")$x

peaks <- readMM("combined/matrix.ATAC.matched.filt.mtx")
colnames(peaks) <- fread("combined/barcodes.ATAC.matched.filt.tsv")$x
rownames(peaks) <- fread("combined/features.ATAC.matched.filt.tsv")$x

pranges <- makeGRangesFromDataFrame(data.frame(chr = sub("-.*","",rownames(peaks)),
                                               start = sub("-.*","",strex::str_after_first(rownames(peaks),"-")),
                                               end = sub(".*-","",rownames(peaks))))

seurat <- CreateSeuratObject(counts = genes[,grepl(polarization,colnames(genes)) | grepl("M0",colnames(genes))])
seurat[['ATAC']] <- CreateChromatinAssay(counts = peaks[,colnames(seurat)], ranges = pranges)

rm(genes,peaks)
gc()

featureFilt_RNA <- data.frame(count = rowSums(seurat.M1[["RNA"]]@counts > 0))
featureFilt_ATAC <- data.frame(count = rowSums(seurat.M1[["ATAC"]]@counts > 0))

# filter RNA for features present in 0.1% of cells and ATAC for features present in 1% of cells
genesToKeep <- rownames(featureFilt_RNA[featureFilt_RNA$count > 0.001*ncol(seurat),,drop=F])
length(genesToKeep)
genes.sub <- seurat[["RNA"]]@counts[genesToKeep,]

peakToKeep <- rownames(featureFilt_ATAC[featureFilt_ATAC$count > 0.01*ncol(seurat),,drop=F])
length(peakToKeep)
peaks.sub <- seurat[["ATAC"]]@counts[peakToKeep,]
pranges <- makeGRangesFromDataFrame(data.frame(chr = sub("-.*","",rownames(peaks.sub)),
                                               start = sub("-.*","",strex::str_after_first(rownames(peaks.sub),"-")),
                                               end = sub(".*-","",rownames(peaks.sub))))


seurat <- CreateSeuratObject(counts=genes.sub)
seurat[['ATAC']] <- CreateChromatinAssay(counts = peaks.sub, ranges = pranges)

# meta
seurat$cellbarcode <- sub("-.*","",rownames(seurat@meta.data))
seurat$sampleID <- sub("Macrophages_","",sub(".*-","",rownames(seurat@meta.data)))
seurat$state <- sub("_.*","",seurat$sampleID)
seurat$timepoint <- sub("_.*","",str_after_first(seurat$sampleID, "_"))
seurat$timepoint[seurat$timepoint == "unstim"] <- "0h"

seurat$stateAndTimepoint <- paste0(seurat$state,"-",seurat$timepoint)

qsave(seurat, paste0("combined/seuratObj.",polarization,".only.qs"))
      
# add normalised RNA (normalize with scripts/rna_normalisation.py)
writeMM(seurat[["RNA"]]@counts, "combined/matrix.RNA.matched.filt.M1only.mtx")
write.table(colnames(seurat[["RNA"]]@counts), "combined/barcodes.RNA.matched.filt.M1only.tsv", sep = "\t", row.names = F, quote = F)
write.table(rownames(seurat[["RNA"]]@counts), "combined/features.RNA.matched.filt.M1only.tsv", sep = "\t", row.names = F, quote = F)
      
normRNA <- readMM("combined/matrix.RNA.matched.filt.M1only.normalised.mtx")
rownames(normRNA) <- fread("combined/features.RNA.matched.filt.M1only.tsv")$x
colnames(normRNA) <- fread("combined/barcodes.RNA.matched.filt.M1only.tsv")$x
      
seurat[["RNA"]]@data <- Matrix::as.matrix(normRNA)
      
################
### cistopic ###
################

rownames(peaks.sub) <- sub("-",":",rownames(peaks.sub))
cisTopicObject <- createcisTopicObject(
  count.matrix = peaks.sub,
  project.name = 'macrophages.M1'
)

# Train cistopic
topics <- c(5,10,20,30,40,50)
cisTopicObject <- runWarpLDAModels(cisTopicObject,
                                   topic=topics,
                                   seed=123, nCores=length(topics),
                                   addModels=FALSE)

# Model selection
par(mfrow=c(3,3))
cisTopicObject <- selectModel(cisTopicObject, type='maximum')
cisTopicObject <- selectModel(cisTopicObject, type='perplexity')
cisTopicObject <- selectModel(cisTopicObject, type='derivative')

# get topic matrix
cistopics_embeddings <- modelMatSelection(
  cisTopicObject,
  target = "cell",
  method = "Z-score"
)
dim(cistopics_embeddings)

seurat[["cistopic"]] <- CreateAssayObject(data = cistopics_embeddings)

qsave(seurat, paste0("combined/seuratObj.",polarization,".only.qs"))
      
      
      
      