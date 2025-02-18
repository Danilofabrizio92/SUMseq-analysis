library(ArchR)
library(Seurat)
library(qs)
library(data.table)
library(Matrix)

##########
## ATAC ##
##########

## To make peak matrices again, download fastq files, map with chromap against Hg38/mm10 reference, split by species and read in to ArchR as follows
for(species in c("K562","3T3")) {
  if(species == "K562") {
    ## Set genome
    addArchRGenome("hg38")
    
    ## Set threads
    addArchRThreads(threads = 12)
    
    samples <- read.table(".../SampleSheet_ATAC.csv")
    samples <- samples[10:25,] 
    samples <- data.frame(str_split_fixed(samples,",",n=2))$X1
    samples <- samples[grepl("K562",samples)]
    
    ArrowFiles <- createArrowFiles(
      inputFiles = paste0(dir,samples,"/",samples,".fragments.human.regularChr.sorted.bed.gz"),
      sampleNames = samples,
      minTSS = 3,
      minFrags = 500,
      addTileMat = TRUE,
      addGeneScoreMat = FALSE,
      force = T
    )
  } else if(species == "3T3") {
    x
  }
  
  ArchRProject <- ArchRProject(ArrowFiles = ArrowFiles,
                               outputDirectory = ".../",
                               copyArrows = F)
  
  # annotate
  names <- rownames(ArchRProject@cellColData)
  ArchRProject$state <- sub("_.*","",names)
  ArchRProject$PEG <- sub("_.*","",str_after_nth(names,"_",2))
  ArchRProject$tn5 <- sub("_.*","",str_after_nth(names,"_",3))
  ArchRProject$cycles <- sub("#.*","",str_after_nth(names,"_",4))
  
  # remove faulty sample
  ArchRProject <- ArchRProject[!ArchRProject$Sample == "fresh_K562_PEG_100_4cycles"]
  
  # filter
  nFrags <- 1000
  TSS <- 3
  Pr <- 0.08
  
  ArchRProject <- ArchRProject[ArchRProject$TSSEnrichment >= TSS & ArchRProject$nFrags >= nFrags & ArchRProject$PromoterRatio >= Pr]
  
  ## peak calling
  ArchRProject <- addGroupCoverages(ArchRProj = ArchRProject,
                                    groupBy = "Sample",
                                    force = F)

  pathToMacs2 <- ".../peakCalling/bin/macs2"
  ArchRProject <- addReproduciblePeakSet(
    ArchRProj = ArchRProject,
    groupBy = "Sample",
    pathToMacs2 = pathToMacs2,
    force = T)
  
  ArchRProject <- addPeakMatrix(ArchRProject)
  
  ## output peak matrix
  peakMatrix <- getMatrixFromProject(
    ArchRProj = ArchRProject,
    useMatrix = "PeakMatrix",
    verbose = TRUE,
    binarize = FALSE)
  
  
  peaks <- peakMatrix@assays@data$PeakMatrix
  rownames(peaks) <- paste0(peakMatrix@rowRanges@seqnames,"-",
                            peakMatrix@rowRanges@ranges@start,"-",
                            (peakMatrix@rowRanges@ranges@start + peakMatrix@rowRanges@ranges@width - 1))
  
  writeMM(peaks, paste0(".../",species,"/matrix.mtx"))
  write.table(colnames(peaks), paste0(".../",species,"/barcodes.tsv"), sep = "\t", row.names = F, quote = F)
  write.table(rownames(peaks), paste0(".../",species,"/features.tsv"), sep = "\t", row.names = F, quote = F)
 
  qsave(ArchRProject, paste0(".../",species,"ArchRProject.filtered.qs")) 
}

#########
## RNA ##
#########

seurat_RNA <- list()
for(i in samples) {
  d <- Read10X(data.dir = paste0(".../",i,"/Solo.out/GeneFull/filtered/"))
  seurat_RNA[[i]] <- CreateSeuratObject(counts = d, project = i, min.cells = 20, min.features = 200)
}

one <- seurat_RNA[[1]]
seurat <- merge(one, seurat_RNA[-1], project = "speciesMixture", add.cell.ids = samples)
seurat <- RenameCells(seurat, new.names = sub("no_PEG","noPEG",sub("Fixed_","",colnames(seurat))))

qsave(seurat, ".../seuratFull.qs")

##############
## Combined ##
##############

atac_K562 <- qread(".../K562/ArchRProject.filtered.qs")
atac_3T3 <- qread(".../3T3/ArchRProject.filtered.qs")

atac <- c(rownames(atac_K562@cellColData),rownames(atac_3T3@cellColData))
atac <- sub("#","_",atac)

rna <- colnames(seurat)
bc <- atac[atac %in% rna]

seurat <- subset(seurat, cells = bc)
qsave(seurat, ".../seuratMatched.qs")
