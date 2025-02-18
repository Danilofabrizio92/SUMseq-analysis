library(ggplot2)
library(patchwork)
library(plyr)
library(strex)
library(parallel)
library(Matrix)
library(data.table)

#########
## RNA ##
#########

# alternatively use matrix in seurat object created in preprocessing 
SUMseq <- list()
for(sample in c("Fixed_fresh_K562_PEG_100_4cycles","Fixed_fresh_K562_PEG_200_4cycles",
                "Fixed_fresh_3T3_PEG_100_4cycles","Fixed_fresh_3T3_PEG_200_4cycles",
                "Fixed_fresh_K562_no_PEG_100_4cycles","Fixed_fresh_K562_no_PEG_200_4cycles",
                "Fixed_fresh_3T3_no_PEG_100_4cycles","Fixed_fresh_3T3_no_PEG_200_4cycles",
                "Fixed_frozen_K562_PEG_100_4cycles","Fixed_frozen_K562_PEG_200_4cycles",
                "Fixed_frozen_3T3_PEG_100_4cycles","Fixed_frozen_3T3_PEG_200_4cycles")) {
  print(sample)
  mtx <- readMM(paste0(".../",sample,"/Solo.out/GeneFull/filtered/matrix.mtx.gz"))
  colnames(mtx) <- fread(paste0(".../",sample,"/Solo.out/GeneFull/filtered/barcodes.tsv.gz"), header = F)$V1
  rownames(mtx) <- fread(paste0(".../",sample,"/Solo.out/GeneFull/filtered/features.tsv.gz"), header = F)$V1
  
  colnames(mtx) <- paste0(colnames(mtx),"-",sample)
  
  SUMseq[[sample]] <- mtx
}

SUMseq <- do.call(cbind,SUMseq)

meta_sumseq <- data.frame(nCounts = colSums(SUMseq),
                          nFeatures = colSums(SUMseq != 0),
                          sample = sub(".*-","",colnames(SUMseq)),
                          id = "SUM-seq")

# Z-score UMI/genes to compare accross droplet loadings
meta_sumseq$nCountsZ <- NA
meta_sumseq$nCountsZ[grepl("K562",rownames(meta_sumseq))] <- scale(meta_sumseq[grepl("K562",rownames(meta_sumseq)),"nCounts"])
meta_sumseq$nCountsZ[grepl("3T3",rownames(meta_sumseq))] <- scale(meta_sumseq[grepl("3T3",rownames(meta_sumseq)),"nCounts"])

meta_sumseq$nFeaturesZ <- NA
meta_sumseq$nFeaturesZ[grepl("K562",rownames(meta_sumseq))] <- scale(meta_sumseq[grepl("K562",rownames(meta_sumseq)),"nFeatures"])
meta_sumseq$nFeaturesZ[grepl("3T3",rownames(meta_sumseq))] <- scale(meta_sumseq[grepl("3T3",rownames(meta_sumseq)),"nFeatures"])

# annotate 
rownames(meta_sumseq) <- sub("Fixed_","",colnames(SUMseq))
meta_sumseq$species <- sub("_.*","",str_after_nth(meta_sumseq$sample,"_",2))
meta_sumseq$state <- sub("_.*","",str_after_nth(meta_sumseq$sample,"_",1))
meta_sumseq$cycles <- sub(".*_","",meta_sumseq$sample) 
meta_sumseq$PEG <- sub("_.*","",str_after_nth(meta_sumseq$sample,"_",3))
meta_sumseq$plotID <- paste0(meta_sumseq$species,"-",meta_sumseq$PEG)

meta_sumseq$plotID[meta_sumseq$plotID == "3T3-PEG"] <- "with PEG\n3T3"
meta_sumseq$plotID[meta_sumseq$plotID == "K562-PEG"] <- "with PEG\nK562"

# droplet loading frequency
bcFreq <- table(speciesCount_RNA$cb)
meta_sumseq$bc <- sub("-.*","",rownames(meta_sumseq))
meta_sumseq$dropletFreq <- bcFreq[match(meta_sumseq$bc,names(bcFreq))]

limit <- 6
meta_sumseq$dropletFreq[meta_sumseq$dropletFreq >= 6] <- ">=6"
meta_sumseq$dropletFreq <- factor(meta_sumseq$dropletFreq, levels = c(1:5,">=6"))

# for counting number of cells in droplets
meta_sumseq$pseudoCount <- 1

# Paired-seq
# download paired-seq data, accession can be found in the publication
paired <- Matrix::readMM(".../Paired_seq_Cell_Mix_matrix/Cell_Mix_RNA/matrix.mtx")
rownames(paired) <- fread(".../Paired_seq_Cell_Mix_matrix/Cell_Mix_RNA/genes.tsv", header =F)$V2
colnames(paired) <-fread(".../Paired_seq_Cell_Mix_matrix/Cell_Mix_RNA/barcodes.tsv", header = F)$V1
paired_emb <- data.frame(fread(".../Paired_seq_Cell_Mix_matrix/Cell_embeddings.xls"))

meta_paired <- data.frame(nCounts = Matrix::colSums(paired),
                          nFeatures = Matrix::colSums(paired != 0),
                          id = "Paired-seq")

meta_paired$class <- paired_emb[match(rownames(meta_paired),paired_emb$ID),"Ident"]

# knee plot
meta_paired <- meta_paired[order(meta_paired$nCounts, decreasing = T),]
meta_paired$rank <- 1:nrow(meta_paired)

ggplot(meta_paired, aes(rank, nCounts)) + geom_line() + scale_x_log10()+ scale_y_log10()

# filter by UMI
meta_paired <- meta_paired[meta_paired$nCounts > 150,]
dim(meta_paired)

meta_paired$id <- paste0(meta_paired$id,"\n",meta_paired$class)
meta_paired <- meta_paired[!meta_paired$class == "Mix",]

# SHARE-seq
# download SHARE-seq data, accession can be found in the publication
shareseq <- list()
shareseq[["GM_rep2"]] <- fread(".../GSM4156602_GM12878.rep2.rna.counts.txt.gz")
shareseq[["GM_rep3"]] <- fread(".../GSM4156603_GM12878.rep3.rna.counts.txt.gz")
shareseq[["3T3"]] <- fread(".../GSM4156605_GM12878.3T3.rna.mm10.counts.txt.gz")
shareseq[["K562"]] <- fread(".../GSM4156607_K562.Raw.rna.mm10.counts.txt.gz") # I think authors mixed up mm10 and hg38, hence the mm10 file although looking at K562

shareseq[["GM_rep2"]] <- data.frame(nCounts = colSums(shareseq[["GM_rep2"]][,-1]),
                                    nFeatures = colSums(shareseq[["GM_rep2"]][,-1] != 0),
                                    id = "SHARE-seq\nGM12878")

shareseq[["GM_rep3"]] <- data.frame(nCounts = colSums(shareseq[["GM_rep3"]][,-1]),
                                    nFeatures = colSums(shareseq[["GM_rep3"]][,-1] != 0),
                                    id = "SHARE-seq\nGM12878")

shareseq[["3T3"]] <- data.frame(nCounts = colSums(shareseq[["3T3"]][,-1]),
                                nFeatures = colSums(shareseq[["3T3"]][,-1] != 0),
                                id = "SHARE-seq\n3T3")

shareseq[["K562"]] <- data.frame(nCounts = colSums(shareseq[["K562"]][,-1]),
                                 nFeatures = colSums(shareseq[["K562"]][,-1] != 0),
                                 id = "SHARE-seq\nK562")

# knee plots
share_kneeplots <- list()
for(i in names(shareseq)) {
  
  
  shareseq[[i]] <- shareseq[[i]][order(shareseq[[i]]$nCounts, decreasing = T),]
  shareseq[[i]]$rank <- 1:nrow(shareseq[[i]])
  
  share_kneeplots[[i]] <- ggplot(shareseq[[i]], aes(rank, nCounts)) + geom_line() + scale_x_log10()+ scale_y_log10()
}

wrap_plots(share_kneeplots)

meta_share <- do.call(rbind,shareseq)

# filter by UMI
meta_share <- meta_share[meta_share$nCounts > 150,]
dim(meta_share)

## scifi-RNA-seq
# download scifi-RNA-seq data, accession can be found in the publication
scifi <- readMM(".../raw.PD212.mtx")
rownames(scifi) <- fread(".../barcodes.PD212.csv", header = F)$V1
colnames(scifi) <- fread(".../features.PD212.csv", header = F)$V1

scifi <- t(scifi)
meta_scifi <- data.frame(nCounts = colSums(scifi),
                         nFeatures = colSums(scifi != 0),
                         id = "scifi-RNA-seq")

# knee plot
meta_scifi <- meta_scifi[order(meta_scifi$nCounts, decreasing = T),]
meta_scifi$rank <- 1:nrow(meta_scifi)

ggplot(meta_scifi[meta_scifi$nCounts > 1,], aes(rank, nCounts)) + geom_line() + scale_x_log10()+ scale_y_log10()

# EmptyDrops for filtering
library(DropletUtils)
si <- unique(sub("-.*","",colnames(scifi)))

edrops <- mclapply(si, function(x) {
  sub <- scifi[,grepl(x, colnames(scifi))]
  e <- emptyDrops(sub)
  return(e)
},mc.cores = 24)
names(edrops) <- si

edrops.filt <- lapply(edrops, function(x) {
  e.filt <- x[!is.na(x$FDR),]
  e.filt <- e.filt[e.filt$FDR <= 0.0001,]
  return(e.filt)
})

cells <- as.character(unlist(lapply(edrops.filt, function(x) {rownames(x)})))
length(cells)

# scifi paper mentioned min 200 umi hard cut, let's have that too
hardcut <- 200

# mark cells
meta_scifi$isCell <- "no"
meta_scifi$isCell[rownames(meta_scifi) %in% cells & meta_scifi$nCounts > hardcut] <- "yes"
meta_scifi_plt <- meta_scifi[meta_scifi$isCell == "yes",]

# add metadata
scifi_metadata <- fread(".../GSM5151368_PD212_scifi_1N_4lines_7650_nuclei.csv.gz")
meta_scifi_plt$wellID <- sub("-.*","",rownames(meta_scifi_plt))
meta_scifi_plt$cell_line <- scifi_metadata$cell_line[match(meta_scifi_plt$wellID,scifi_metadata$plate_well)]
meta_scifi_plt <- meta_scifi_plt[meta_scifi_plt$cell_line == "K562",]
meta_scifi_plt$id <- "scifi-RNA-seq\nK562"

# multi-Perturb-seq
x <- readRDS("/scratch/marttine/otherMethods/multiperturb/GSM8528725_MPS.RDS")

# pull RNA mat
mat <-x@assays@data$counts

# split by species
mat_human <- mat[grepl("ENSG",rownames(mat)),]
mat_mouse <- mat[grepl("ENSMUSG",rownames(mat)),]

# count UMIs
df <- data.frame(human = colSums(mat_human),
                 mouse = colSums(mat_mouse))

# kneeplot
df$sum <- df$human + df$mouse
df <- df[order(df$sum, decreasing = T),]
df$rank <- 1:nrow(df)

ggplot(df, aes(rank,sum)) + geom_line() + scale_x_log10() + scale_y_log10() + theme_linedraw()
df <- df[df$sum > 500,]

# no species metadata provided
# classify cells by SUM-seq thresholds
df$class <- "mix"
df$human_frac <- df$human/df$sum
df$mouse_frac <- df$mouse/df$sum
df$class[df$human_frac > .8] <- "human"
df$class[df$mouse_frac > .8] <- "mouse"

# take 3T3 for comparison 
df <- df[df$class == "mouse",]
rna_mat_sub <- mat[,colnames(mat) %in% rownames(df)]

meta_multi_perturb <- data.frame(nCounts = colSums(rna_mat_sub),nFeatures = colSums(rna_mat_sub > 0), id ="multiPerturb\n3T3")

##########
## ATAC ##
##########

# peak matrices from preprocessing
# alternatively just use the matrices in the preprocessing generated seurat object 
sumseq_ATAC <- readMM(".../K562/matrix.mtx") # peak matrix K562
colnames(sumseq_ATAC) <- fread(".../K562/barcodes.tsv")$x
rownames(sumseq_ATAC) <- fread(".../K562/features.tsv")$x

sumseq_ATAC <- data.frame(nCounts = colSums(sumseq_ATAC),
                          nFeatures = colSums(sumseq_ATAC != 0),
                          sample = sub(".*-","",colnames(sumseq_ATAC)),
                          id = "SUM-seq\nK562")

sumseq_ATAC2 <- readMM(".../3T3/matrix.mtx") # peak matrix 3T3
colnames(sumseq_ATAC2) <- fread(".../3T3/barcodes.tsv")$x
rownames(sumseq_ATAC2) <- fread(".../3T3/features.tsv")$x

sumseq_ATAC2 <- data.frame(nCounts = colSums(sumseq_ATAC2),
                           nFeatures = colSums(sumseq_ATAC2 != 0),
                           sample = sub(".*-","",colnames(sumseq_ATAC2)),
                           id = "SUM-seq\n3T3")

sumseq_ATAC <- rbind(sumseq_ATAC,sumseq_ATAC2)
rownames(sumseq_ATAC) <- paste0(sub(".*#","",rownames(sumseq_ATAC)),"-",sub("#.*","",rownames(sumseq_ATAC)))

## annotate
sumseq_ATAC$cycles <- sub("#.*","",sub(".*_","",sumseq_ATAC$sample)) 
sumseq_ATAC$state <- sub(".*-","",str_before_first(sumseq_ATAC$sample,"_")) 
sumseq_ATAC$PEG <- sub("_.*","",str_after_nth(sumseq_ATAC$sample,"_",2))

# z-scoring of fragments in peaks and peaks to compare across droplet loadings
sumseq_ATAC$nCountsZ <- NA
sumseq_ATAC$nCountsZ[grepl("K562",rownames(sumseq_ATAC))] <- scale(sumseq_ATAC[grepl("K562",rownames(sumseq_ATAC)),"nCounts"])
sumseq_ATAC$nCountsZ[grepl("3T3",rownames(sumseq_ATAC))] <- scale(sumseq_ATAC[grepl("3T3",rownames(sumseq_ATAC)),"nCounts"])

sumseq_ATAC$nFeaturesZ <- NA
sumseq_ATAC$nFeaturesZ[grepl("K562",rownames(sumseq_ATAC))] <- scale(sumseq_ATAC[grepl("K562",rownames(sumseq_ATAC)),"nFeatures"])
sumseq_ATAC$nFeaturesZ[grepl("3T3",rownames(sumseq_ATAC))] <- scale(sumseq_ATAC[grepl("3T3",rownames(sumseq_ATAC)),"nFeatures"])

# droplet frequency
sumseq_ATAC$bc <- sub("-.*","",rownames(sumseq_ATAC))
bcFreq <- table(sumseq_ATAC$bc)
sumseq_ATAC$dropletFreq <- bcFreq[match(sumseq_ATAC$bc,names(bcFreq))]

# limit to >=6 as for RNA (just to simplify plotting)
sumseq_ATAC$dropletFreq[sumseq_ATAC$dropletFreq >= 6] <- ">=6"
sumseq_ATAC$dropletFreq <- factor(sumseq_ATAC$dropletFreq, levels = c(1:5,">=6"))

# add metadata from preprocessing
meta <- rbind(qread(".../K562/metadata.qs"),
              qread(".../3T3/metadata.qs"))
rownames(meta) <- paste0(sub(".*#","",rownames(meta)),"-",sub("#.*","",rownames(meta)))

sumseq_ATAC$TSSscore <- meta$TSSEnrichment[match(rownames(sumseq_ATAC),rownames(meta))]

# for counting number of cells in droplets
sumseq_ATAC$pseudoCount <- 1

## SHARE-seq
shareseq_ATAC <- list()
shareseq_ATAC[["GM"]] <- readMM(".../GSM4156590_GM12878.rep1.counts.txt.gz")
shareseq_ATAC[["3T3"]] <- readMM(".../GSM4156594_GM12878.3T3.mm10.counts.txt.gz")
shareseq_ATAC[["K562"]] <- readMM(".../GSM4156596_K562.Raw.mm10.counts.txt.gz")

shareseq_ATAC[["GM"]] <- data.frame(nCounts = colSums(shareseq_ATAC[["GM"]][,-1]),
                                    nFeatures = colSums(shareseq_ATAC[["GM"]][,-1] != 0),
                                    id = "SHARE-seq\nGM12878")

shareseq_ATAC[["3T3"]] <- data.frame(nCounts = colSums(shareseq_ATAC[["3T3"]][,-1]),
                                     nFeatures = colSums(shareseq_ATAC[["3T3"]][,-1] != 0),
                                     id = "SHARE-seq\n3T3")

shareseq_ATAC[["K562"]] <- data.frame(nCounts = colSums(shareseq_ATAC[["K562"]][,-1]),
                                      nFeatures = colSums(shareseq_ATAC[["K562"]][,-1] != 0),
                                      id = "SHARE-seq\nK562")

# filtering
share_ATAC_vlnplots <- list()
for(i in names(shareseq_ATAC)) {
  if(i == "GM") {
    int <- 500
  } else if(i == "3T3") {
    int <- 300
  } else if(i == "K562") {
    int = 250
  }
  share_ATAC_vlnplots[[i]] <- ggplot(shareseq_ATAC[[i]], aes(id,nCounts)) + geom_violin() + scale_y_log10() + theme_minimal() + geom_hline(yintercept = int)
}
wrap_plots(share_ATAC_vlnplots)

shareseq_ATAC[["GM"]] <- shareseq_ATAC[["GM"]][shareseq_ATAC[["GM"]]$nCounts > 500,]
shareseq_ATAC[["3T3"]] <- shareseq_ATAC[["3T3"]][shareseq_ATAC[["3T3"]]$nCounts > 300,]
shareseq_ATAC[["K562"]] <- shareseq_ATAC[["K562"]][shareseq_ATAC[["K562"]]$nCounts > 250,]

share_atac <- do.call(rbind,shareseq_ATAC)

## Paired-seq
paired <- Matrix::readMM(".../Paired_seq_Cell_Mix_matrix/Cell_Mix_DNA/matrix.mtx")
rownames(paired) <- fread(".../Paired_seq_Cell_Mix_matrix/Cell_Mix_DNA/genes.tsv", header =F)$V2
colnames(paired) <-fread(".../Paired_seq_Cell_Mix_matrix/Cell_Mix_DNA/barcodes.tsv", header = F)$V1
paired_emb <- data.frame(fread(".../Paired_seq_Cell_Mix_matrix/Cell_embeddings.xls"))

paired_atac <- data.frame(nCounts = Matrix::colSums(paired),
                          nFeatures = Matrix::colSums(paired != 0),
                          id = "Paired-seq")

paired_atac$class <- paired_emb[match(rownames(paired_atac),paired_emb$ID),"Ident"]
paired_atac$id <- paste0(paired_atac$id,"\n",paired_atac$class)
paired_atac <- paired_atac[!paired_atac$class == "Mix",]

## dsci-atac
dsci <- fread(".../GSM3507387_Exp115-Sample1.QCstats.csv.gz")

dsci$readInPeaks <- dsci$uniqueNuclearFrags * dsci$FRIP
dsci$pseudoID <- "dsciATAC-seq"

dsci$species <- "human"
dsci$species[dsci$nHumanReads < dsci$nMouseReads] <- "mouse"

dsci_atac <- data.frame(nCounts = dsci$readInPeaks[dsci$species == "mouse"],
                        id = "dsci-ATAC-seq\n3T3")


# multi-Perturb-seq
x <- readRDS("/scratch/marttine/otherMethods/multiperturb/GSM8528725_MPS.RDS")

atac_exp <- altExp(x, "ATAC")
mat_atac <- atac_exp@assays@data$counts

# split by species
mat_human_atac <- mat_atac[grepl("GRCh38",rownames(mat_atac)),]
mat_mouse_atac <- mat_atac[grepl("mm10",rownames(mat_atac)),]

# count fragments
df_atac <- data.frame(human = colSums(mat_human_atac),
                      mouse = colSums(mat_mouse_atac))

# classify cells
df_atac$sum <- df_atac$human + df_atac$mouse
df_atac$class <- "mix"
df_atac$human_frac <- df_atac$human/df_atac$sum
df_atac$mouse_frac <- df_atac$mouse/df_atac$sum
df_atac$class[df_atac$human_frac > .9] <- "human"
df_atac$class[df_atac$mouse_frac > .9] <- "mouse"

# take 3T3 for comparison 
df_atac <- df_atac[df_atac$class == "mouse",]

# cutoff
ggplot(df_atac, aes(class, sum)) + geom_violin() + theme_linedraw() + scale_y_log10()

# difficult call for thresholding, odd data, set at 100 frags in peaks/cell 
df_atac <- df_atac[df_atac$sum > 100,]
atac_mat_sub <- mat_atac[,colnames(mat_atac) %in% rownames(df_atac)]

multi_perturb_atac <- data.frame(nCounts = colSums(atac_mat_sub), 
                                 id ="multiPerturb\n3T3")


##############
## Plotting ##
##############

# confirm multiome cells
meta_sumseq <- meta_sumseq[rownames(meta_sumseq) %in% rownames(sumseq_ATAC),]
sumseq_ATAC <- sumseq_ATAC[rownames(sumseq_ATAC) %in% rownames(meta_sumseq),] 

# Define condition combination to plot
state = "fresh"
cycles = "4cycles"
PEG = "PEG"

meta_sumseq <- meta_sumseq[meta_sumseq$state == state &
                             meta_sumseq$cycles == cycles &
                             meta_sumseq$PEG == PEG,]

sumseq_ATAC <- sumseq_ATAC[sumseq_ATAC$state == state &
              sumseq_ATAC$cycles == cycles &
              sumseq_ATAC$PEG == PEG,]


# Overloading effects on data quality
sums <- aggregate(pseudoCount ~  dropletFreq, sumseq_ATAC, sum)
(ggplot(meta_sumseq, aes(factor(dropletFreq),nCountsZ)) +
    geom_violin(fill = "#195871", alpha = .4, width = 1) +
    geom_boxplot(width = .075, fill = "#195871", outlier.colour = NA) + ylim(-2,5.5) +
    #scale_y_log10() +
    theme_classic() +
    ylab("UMI/cell\n(z-score)") +
    xlab("Number of nuclei in a droplet") +
    geom_hline(yintercept = median(meta_sumseq$nCountsZ[meta_sumseq$dropletFreq == 1]),
               linetype = "dashed") +
    geom_text(data = sums, mapping=aes(x = dropletFreq, y=5,label = round(pseudoCount,0)),
              size = 3.5, angle = 0) + theme(axis.text = element_text(color = "black"))) 
  (ggplot(meta_sumseq[meta_sumseq$nFeaturesZ < 4.5,], aes(factor(dropletFreq),nFeaturesZ)) +
   geom_violin(fill = "#195871", alpha = .4, width = 1) +
   geom_boxplot(width = .075, fill = "#195871", outlier.colour = NA) +
   #scale_y_log10() +
   theme_classic() +
   ylab("Genes/cell\n(z-score)") +
   geom_hline(yintercept = median(meta_sumseq$nFeaturesZ[pltCells &
                                                         meta_sumseq$dropletFreq == 1]),
              linetype = "dashed") +
   xlab("Number of nuclei in a droplet") + theme(axis.text = element_text(color = "black")))


# Comparison of methods
meta_sumseq$id <- paste0("SUM-seq\n",meta_sumseq$species)
plt <- rbind(meta_sumseq[grepl("fresh",rownames(meta_sumseq)) & meta_sumseq$PEG == "PEG",
                         c("nCounts","nFeatures","id")],
             meta_share[,c("nCounts","nFeatures","id")],
             meta_paired[,c("nCounts","nFeatures","id")],
             meta_scifi_plt[,c("nCounts","nFeatures","id")],
             meta_multi_perturb[,c("nCounts","nFeatures","id")])


# from source data
plt <- read.csv("/g/scb/zaugg/zaugg_shared/projects/midaseq/interpretation/sum-seq_analysis/Figure1/fig1e_rna_source_data.csv")
plt$id <- factor(plt$id, levels = c("SUM-seq\nK562","SUM-seq\n3T3","scifi-RNA-seq\nK562","SHARE-seq\nGM12878",
                                    "SHARE-seq\n3T3","SHARE-seq\nK562","Paired-seq\nHepG2","Paired-seq\nHEK293","MultiPerturb-seq\n3T3"))
meds <- aggregate(nFeatures ~  id, plt, median)
ggplot(plt, aes(id,nFeatures,fill = id)) +
  geom_violin(position = position_dodge(0.03), width = 0.8, lwd = .3, color = "black") +
  geom_boxplot(position = position_dodge(0.03), width = 0.1,outlier.colour = NA, color ="black", lwd = .3) +
  theme_classic() + scale_y_log10() +
  theme(axis.text = element_text(color ="black"), legend.position = "none") +
  geom_text(data = meds, mapping=aes(x = id, y=max(plt$nFeatures)+10000,label = round(nFeatures,0)),
            size = 3.5, angle = 30) +
  xlab("") + ylab("Unique genes/cell") +
  scale_fill_manual(values = c("#195871","#47798d","#7fa2b0","#F8766D","#c65e57","#954741","#9cd349","#cde9a4","darkblue"), name = "")

