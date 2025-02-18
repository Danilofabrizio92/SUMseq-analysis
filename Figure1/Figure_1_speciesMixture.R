library(ggplot2)
library(data.table)
library(Matrix)
library(strex)
library(patchwork)
library(pbmcapply)
library(qs)

cells <- colnames(qread(".../seuratMatched.qs"))

##########
## ATAC ##
##########

# to make needed fragment files
# download fastq files from GSE253165
# map/generate fragment file for each sample with chromap using Hg38/mm10 combined reference
# split fragment file to human and mouse mapped fragments (bed file contains this information appended to peak chr)

samples <-read.table(".../sampleSheet_ATAC.csv")$V1
speciesCount_ATAC <- list()
for(sample in samples) {
  hgCount <- fread(paste0(".../",sample,"/hg38fragments.tsv")) # bed containing fragments mapped to Hg38 when using Hg38/mm10 combined reference
  mmCount <- fread(paste0(".../",sample,"/mm10fragments.tsv")) # bed containing fragments mapped to mm10 when using Hg38/mm10 combined reference
  
  colnames(hgCount) <- c("hg38Count","cb")
  colnames(mmCount) <- c("mm10Count","cb")
  
  hgCount$id <- paste0(hgCount$cb,"-",sample)
  mmCount$id <- paste0(mmCount$cb,"-",sample)
  
  count <- merge(hgCount[,c("hg38Count","id")],mmCount[,c("mm10Count","id")], by = "id", all = T)
  count[is.na(count)] <- 0
  
  speciesCount_ATAC[[sample]] <- count
}

# consider only total >500 frag cells
speciesCount_ATAC <- data.frame(do.call(rbind,speciesCount_ATAC))
speciesCount_ATAC$total <- speciesCount_ATAC$hg38Count + speciesCount_ATAC$mm10Count
speciesCount_ATAC <- speciesCount_ATAC[speciesCount_ATAC$total > 500,]

# annotate
speciesCount_ATAC$species <- sub("_.*","",str_after_first(speciesCount_ATAC$id,"_")) # speices according to SUM-seq index
speciesCount_ATAC$state <- sub(".*-","",str_before_first(speciesCount_ATAC$id,"_")) # fresh frozen
speciesCount_ATAC$cycles <- sub(".*_","",speciesCount_ATAC$id) # number of cell barcoding cycles
speciesCount_ATAC$PEG <- sub(".*_","",str_before_nth(speciesCount_ATAC$id,"_",3)) # Use of PEG in RT reaction
speciesCount_ATAC$tn5 <- sub(".*_","",str_before_nth(speciesCount_ATAC$id,"_",4)) # Tn5 dilution in cDNA/RNA tagmentation

speciesCount_ATAC$simpleID <- sub(".*-","",speciesCount_ATAC$id)

# Define singlet/multiplets without SUM-seq index
speciesCount_ATAC$cb <- sub("-.*","",speciesCount_ATAC$id)
freq <- table(speciesCount_ATAC$cb)
freqplt <- table(freq)
singlets <- names(freq[freq == 1])

speciesCount_ATAC$dropFreq <- "multiplet"
speciesCount_ATAC$dropFreq[speciesCount_ATAC$cb %in% singlets] <- "singlet"

# fresh_K562_PEG_100_4cycles only has 4 cells
# fresh_K562_PEG_100_12cycles only has 23 cells
speciesCount_ATAC <- speciesCount_ATAC[!speciesCount_ATAC$simpleID == "fresh_K562_PEG_100_4cycles",]
speciesCount_ATAC <- speciesCount_ATAC[!speciesCount_ATAC$simpleID == "fresh_K562_PEG_100_12cycles",]

# Calculate species mixture %
speciesCount_ATAC$human_pct <- speciesCount_ATAC$hg38Count / (speciesCount_ATAC$hg38Count + speciesCount_ATAC$mm10Count)
speciesCount_ATAC$mouse_pct <- speciesCount_ATAC$mm10Count / (speciesCount_ATAC$hg38Count + speciesCount_ATAC$mm10Count)

# define mixture - <90% of fragments to single species
speciesCount_ATAC$class <- "mix"
speciesCount_ATAC$class[speciesCount_ATAC$species == "K562" & speciesCount_ATAC$human_pct > .9] <- "K562"
speciesCount_ATAC$class[speciesCount_ATAC$species == "3T3" & speciesCount_ATAC$mouse_pct > .9] <- "3T3"

mixtureRate <- function(state,PEG,cycles,tn5,species) {
  d <- speciesCount_ATAC[speciesCount_ATAC$state %in% state &
                           speciesCount_ATAC$PEG %in% PEG &
                           speciesCount_ATAC$cycles %in% cycles &
                           speciesCount_ATAC$tn5 %in% tn5 &
                           speciesCount_ATAC$species %in% species,]
  cat(state,"-",PEG,"-",cycles,"-",species,"\n")
  
  #cat(round(table(d$class)[["mix"]]/nrow(d)*100,2),"% mixture cells\n")
  if(length(species) == 2 & length(table(d$class)) == 3) {
    mix <- round(((table(d$class)[["mix"]])/nrow(d))*100,2)
    cat(mix,"% mixture cells\n")
    
    s <- table(d$dropFreq[d$class == "mix"])
    s <- s[names(s) == "multiplet"]
    cat(s / length(d$dropFreq[d$class == "mix"]) * 100, "% of mixture cells are multiplets\n\n")
    
    return(data.frame(mixturePct = mix))
  } else if (length(species) == 1 & length(table(d$class)) == 2) {
    mix <- round(((table(d$class)[["mix"]])/nrow(d))*100,2)
    cat(mix,"% mixture cells\n")
    
    s <- table(d$dropFreq[d$class == "mix"])
    s <- s[names(s) == "multiplet"]
    cat(s / length(d$dropFreq[d$class == "mix"]) * 100, "% of mixture cells are multiplets\n\n")
    
    return(data.frame(mixturePct = mix))
  } else {
    cat("No mixture cells!\n\n")
    return(data.frame(mixturePct = 0))
  }
}

mixture <- list()
for(state in unique(speciesCount_ATAC$state)) {
  for(PEG in unique(speciesCount_ATAC$PEG)) {
    for(cycles in unique(speciesCount_ATAC$cycles)) {
      for(tn5 in unique(speciesCount_ATAC$tn5)) {
        for(species in unique(speciesCount_ATAC$species)) {
          mixture[[paste0(state,"_",species,"_",PEG,"_",tn5,"_",cycles)]] <- mixtureRate(state,PEG,cycles,tn5,species)
        }
      }
    }
  }
}

#########
## RNA ##
#########

samples = unique(read.table("../sampleSheet_RNA.txt")$V1)

# read in matrix
# alternatively use matrix in seurat object created in preprocessing 
matrix = pbmclapply(samples, function(i) {
  # read matrix
  mtx = readMM(paste0(".../",i,"/Solo.out/GeneFull/filtered/matrix.mtx.gz")) # EmptyDrop filtered matrix
  
  # assign col/rownames
  rownames(mtx) = read.table(paste0(".../",i,"/Solo.out/GeneFull/filtered/features.tsv.gz"))$V2
  colnames(mtx) = read.table(paste0(".../",i,"/Solo.out/GeneFull/filtered/barcodes.tsv.gz"))$V1
  
  colnames(mtx) <- paste0(colnames(mtx),"-",i)
  
  return(mtx)
},mc.cores = length(samples))
names(matrix) = samples

# bind matrices
matrix <- do.call(cbind,matrix)

# count human/mouse UMIs
c <- colnames(matrix)
r <- pbmclapply(c, function(j) {
  h <- sum(matrix[grepl("GRCh38",rownames(matrix)),colnames(matrix) == j,drop=F])
  m <- sum(matrix[grepl("mm10",rownames(matrix)),colnames(matrix) == j,drop=F])
  return(data.frame(hg38_count = h, mm10_count = m))
}, mc.cores = 12)

names(r) <- c
speciesCount_RNA <- do.call(rbind,r)

# annotate
rownames(speciesCount_RNA) <- sub("no_PEG","noPEG",rownames(speciesCount_RNA))
rownames(speciesCount_RNA) <- sub("Fixed_","",rownames(speciesCount_RNA))

speciesCount_RNA$state <- sub("_.*","",str_after_nth(rownames(speciesCount_RNA),"-",1)) # fresh/frozen
speciesCount_RNA$species <- sub("_.*","",str_after_nth(rownames(speciesCount_RNA), "_",1)) # species according to index
speciesCount_RNA$PEG <- sub("_.*","",str_after_nth(rownames(speciesCount_RNA), "_",2)) # use of PEG
speciesCount_RNA$tn5 <- sub("_.*","",str_after_nth(rownames(speciesCount_RNA), "_",3)) # Tn5 dilution in cDNA/RNA hybrid tagmentation
speciesCount_RNA$cycles <- sub("_.*","",str_after_nth(rownames(speciesCount_RNA), "_",4)) # number of cell barcoding cycles

speciesCount_RNA$total <- speciesCount_RNA$hg38_count + speciesCount_RNA$mm10_count # total UMI
speciesCount_RNA$simpleID <- gsub("_","\n",sub(".*-","",rownames(speciesCount_RNA)))


# singlet/doublet without SUM-seq index assignment
speciesCount_RNA$cb <- sub("-.*","",rownames(speciesCount_RNA))
freq <- table(speciesCount_RNA$cb)
freqplt <- table(freq)
singlets <- names(freq[freq == 1])

speciesCount_RNA$dropFreq <- "multiplet"
speciesCount_RNA$dropFreq[speciesCount_RNA$cb %in% singlets] <- "singlet"

# Calculate species mix %
speciesCount_RNA$human_pct <- speciesCount_RNA$hg38_count / (speciesCount_RNA$hg38_count + speciesCount_RNA$mm10_count)
speciesCount_RNA$mouse_pct <- speciesCount_RNA$mm10_count / (speciesCount_RNA$hg38_count + speciesCount_RNA$mm10_count)

# define mixture - <80% of fragments to single species
speciesCount_RNA$class <- "mix"
speciesCount_RNA$class[speciesCount_RNA$species == "K562" & speciesCount_RNA$human_pct > .8] <- "K562"
speciesCount_RNA$class[speciesCount_RNA$species == "3T3" & speciesCount_RNA$mouse_pct > .8] <- "3T3"

# calculate mixture rates
mixture <- list()
for(state in unique(speciesCount_RNA$state)) {
  for(PEG in unique(speciesCount_RNA$PEG)) {
    for(cycles in unique(speciesCount_RNA$cycles)) {
      for(tn5 in unique(speciesCount_RNA$tn5)) {
        for(species in unique(speciesCount_RNA$species)) {
          mixture[[paste0(state,"_",species,"_",PEG,"_",tn5,"_",cycles)]] <- mixtureRate(state,PEG,cycles,tn5,species)
        }
      }
    }
  }
}


##############
## Plotting ##
##############

## Overlap RNA/ATAC cells to plot "multiome" cells
speciesCount_RNA <- speciesCount_RNA[rownames(speciesCount_RNA) %in% speciesCount_ATAC$id,]
speciesCount_ATAC <- speciesCount_ATAC[speciesCount_ATAC$id %in% rownames(speciesCount_RNA),]

# Define best condition combination
state = "fresh"
cycles = "4cycles"
PEG = "PEG"

atac_plot <- speciesCount_ATAC[speciesCount_ATAC$state == state &
                               speciesCount_ATAC$cycles == cycles &
                               speciesCount_ATAC$PEG == PEG,]

rna_plot <- speciesCount_RNA[speciesCount_RNA$state == state &
                               speciesCount_RNA$cycles == cycles &
                               speciesCount_RNA$PEG == PEG,]

# ready made source data
atac_plot <- read.csv("/g/scb/zaugg/zaugg_shared/projects/midaseq/interpretation/sum-seq_analysis/Figure1/fig1c_source_data.csv")
rna_plot <- read.csv("/g/scb/zaugg/zaugg_shared/projects/midaseq/interpretation/sum-seq_analysis/Figure1/fig1d_source_data.csv")

# Figure plot (Figure 1C)
ggplot(data.frame(atac_plot),
       aes_string("hg38Count","mm10Count", color = "class")) +
  geom_point(size = .5) + theme_classic() +
  scale_color_manual(values = c("#41146B","#9A4A06","grey70"), labels = c("Mouse","Human","mix"), name = "") +
  xlab("Hg38 UMI") + ylab("mm10 UMI") +
  theme(axis.text = element_text(color = "black", size = 12), axis.title = element_text(size = 12)) +
  guides(color = guide_legend(override.aes = list(size=5))) +
  geom_abline(intercept = 0, slope = 1, linetype = "dashed", size = .5, alpha = .6) +
  scale_x_continuous(expand = c(0.02,0.02)) + scale_y_continuous(expand = c(0.02,0.02))

# Figure plot (Figure 1D)
ggplot(data.frame(rna_plot),
       aes_string("hg38_count","mm10_count", color = "class")) +
  geom_point(size = .5) + theme_classic() +
  scale_color_manual(values = c("#41146B","#9A4A06","grey70"), labels = c("Mouse","Human","mix"), name = "") +
  xlab("Hg38 UMI") + ylab("mm10 UMI") +
  theme(axis.text = element_text(color = "black", size = 12), axis.title = element_text(size = 12)) +
  guides(color = guide_legend(override.aes = list(size=5))) +
  geom_abline(intercept = 0, slope = 1, linetype = "dashed", size = .5, alpha = .6) +
  scale_x_continuous(expand = c(0.02,0.02)) + scale_y_continuous(expand = c(0.02,0.02))
