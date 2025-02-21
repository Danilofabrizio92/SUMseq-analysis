library(MOFA2)
library(MOFAdata)
library(Seurat)
library(Signac)
library(ggplot2)
library(qs)
library(reticulate)
library(data.table)
library(viridis)
library(cisTopic)
library(patchwork)
library(ggrepel)
library(ComplexHeatmap)
library(ggplotify)
library(strex)
library(SummarizedExperiment)


source("/g/scb/zaugg/zaugg_shared/projects/midaseq/interpretation/sum-seq_analysis/Figure2/MOFA_functions.R")

polarisations <- c("M1","M2")


cols <- list("M1_gradient" = c("#33CCEE","#CEF19D","#77BD98","#398684","#094869"))
cols[["M2_gradient"]] <- c("#33CCEE","#FEDA84","#FF9B83","#976393","#43457F")
cols[["reds"]] <- function(data){circlize::colorRamp2(c(0, max(data)), c("white", "#a70000"))}
cols[["greens"]] <- function(data){circlize::colorRamp2(c(0, max(data)), c("white", "#344E41"))}
cols[["blues"]] <- function(data){circlize::colorRamp2(c(0, max(data)), c("white", "#053061"))}
cols[["bw"]] <- function(data){circlize::colorRamp2(c(0, max(data)), c("white", "black"))}
cols[["redsAlt"]] <- function(data){circlize::colorRamp2(c(0, max(data)), c("white", "#512029"))}
cols[["greensAlt"]] <- function(data){circlize::colorRamp2(c(0, max(data)), c("white", "grey14"))}


##############
## RUN MOFA ##
##############

peaks <- list()
for(polarisation in polarisations) {
  
  ##########
  ## Data ##
  ##########
  
  # read in seurat obj
  seurat <- qread(paste0("combined/seuratObj.",polarisation,"only.qs"))
  
  # how many var features already assigned?
  print(length(seurat[["RNA"]]@var.features))
  
  # RNA to 4k var genes
  seurat <- FindVariableFeatures(seurat, selection.method = "vst", nfeatures = 4000, assay = "RNA")
  print(length(seurat[["RNA"]]@var.features))
  
  seurat@assays$cistopic@var.features <- rownames(seurat[["cistopic"]]@data)
  seurat[["cistopic"]]@scale.data <- seurat[["cistopic"]]@data
  
  # we need all peaks for LDSC later on, take now
  peaks[[polarisation]] <- data.frame(id=rownames(seurat@assays$ATAC))
  
  # MOFA object and training 
  mofa <- create_mofa(seurat, assays = c("RNA","cistopic"))
  
  model_opts <- get_default_model_options(mofa)
  model_opts$num_factors <- 10
  
  mofa <- prepare_mofa(mofa, model_options = model_opts)
  
  # run mofa
  outfile <- paste0("mofa.cistopic.filt.full.",polarisation,"only.hdf5")
  .run_mofa_reticulate(mofa, outfile, save_data=TRUE)
  
}

# export peakset
peaks <- do.call(rbind, peaks)
peaks <- peaks[!duplicated(peaks),]
peaks <- data.frame(chr = str_before_first(peaks,"-"),
                    start = sub("-.*","",str_after_first(peaks,"-")),
                    end = str_after_last(peaks,"-"))

write.table(peaks,
            'LDSC/allPeaks.bed',
            row.names = F, col.names = F, quote = F, sep = "\t")


# import mofa results
extraMeta <- read.csv("/g/scb/zaugg/zaugg_shared/projects/midaseq/interpretation/sum-seq_analysis/Figure2/fig2bc_source_data.csv", row.names = 1)
mofaList <- list()
for(polarisation in polarisations) {
  outfile <- paste0("/g/scb/zaugg/zaugg_shared/projects/midaseq/interpretation/macrophages/mofa.cistopic.filt.full.",polarisation,"only.new.hdf5")
  mofa <- load_model(outfile)
  
  # pull metadata
  mofa@samples_metadata$state <- sub("_.*","",str_after_first(mofa@samples_metadata$sample,"_"))
  mofa@samples_metadata$timepoint <- sub("_.*","",str_after_nth(mofa@samples_metadata$sample,"_",2))
  mofa@samples_metadata$timepoint[mofa@samples_metadata$timepoint == "unstim"] <- "0h"
  mofa@samples_metadata$stateAndTimepoint <- paste0(mofa@samples_metadata$state,"-",mofa@samples_metadata$timepoint)
  
  if(polarisation == "M1") {
    mofa@samples_metadata$PolarisationScore <- extraMeta[match(mofa@samples_metadata$sample,rownames(extraMeta)),"M1score"]
  } else {
    mofa@samples_metadata$PolarisationScore <- extraMeta[match(mofa@samples_metadata$sample,rownames(extraMeta)),"M2score"]
  }
  
  mofaList[[polarisation]] <- mofa
}

##################
## Run overview ##
##################

plot_factor_cor(mofaList[[1]])
plot_factor_cor(mofaList[[2]])

meta <- c("state","timepoint","nCount_RNA","nCount_ATAC")
runOverview <- lapply(mofaList,mofaRunOverview)

runOverview$M1 + scale_x_discrete(labels=c("state" = "Polarisation\nM0/M1/M2",
                                           "timepoint" = "Timepoint",
                                           "nCount_RNA" = "UMI/\ncell",
                                           "nCount_ATAC" = "Fragments/\ncell")) + ggtitle("") +
  scale_size_continuous(name = "-log10\n(adj.pval)")


# based on feature vs metadata associations select factors of interest
factorsOfInterest <- list("M1" = c(1,4,7), "M2" = c(3,5,7))

# get densities of cell weights per factor grouped by timepoint
factors.dt <- list()
factorList <- list()
for(polarisation in polarisations) {
  
  # get factor weights
  factors <- 1:ncol((mofaList[[polarisation]]@expectations$Z$group1))
  factorList[[polarisation]] <- factors
  dt <- get_factors(mofaList[[polarisation]], factors=factors)[[1]] %>%
    as.data.table(keep.rownames = T) %>%
    setnames("rn","sample")
  
  # add metadata
  dt$timepoint <- mofaList[[polarisation]]@samples_metadata$timepoint
  dt$timepoint <- factor(dt$timepoint, c("0h","1h","6h","10h","24h"))
  dt$state <- mofaList[[polarisation]]@samples_metadata$state
  dt$stateAndTimepoint <- mofaList[[polarisation]]@samples_metadata$stateAndTimepoint
  dt <- data.frame(dt)
  
  factors.dt[[polarisation]] <- dt
}



# load source data to produce density
factors.dt <- list()
for(polarisation in polarisations) {
  factors.dt[[polarisation]] <- read.csv("./Figure2/mofa_",polarisation,"_cell_weights.csv")
}

densityPlots <- list()
for(polarisation in polarisations) {
  for(factor in factorsOfInterest[[polarisation]]) {
    if(polarisation == "M1") {
      col <- cols[["M1_gradient"]]
    } else {
      col <- cols[["M2_gradient"]]
    }
    
    tmp <- factors.dt[[polarisation]]
    
    tmp[tmp[,paste0("Factor",factor)] > quantile(tmp[,paste0("Factor",factor)],.9999),paste0("Factor",factor)] <- quantile(tmp[,paste0("Factor",factor)],.99)
    tmp[tmp[,paste0("Factor",factor)] < quantile(tmp[,paste0("Factor",factor)],.0001),paste0("Factor",factor)] <- quantile(tmp[,paste0("Factor",factor)],.01)
    
    
    if(factor == 4 | factor == 5) {
      pos <- "right"
    } else {
      pos <- "none"
    }
    
    
    if((polarisation == "M1" & factor == 7) | (polarisation == "M2" & factor == 3)) {
      densityPlots[[polarisation]][[paste0("Factor",factor)]] <- ggplot(tmp, aes_string(paste0("Factor",factor),
                                                                                        color = "timepoint",
                                                                                        fill = "timepoint"
      )) +
        geom_density(size = .7, alpha = .6) +
        scale_colour_manual(values=col, name = "") +
        scale_fill_manual(values=col, name = "") +
        scale_x_reverse(expand = c(0, 0)) +
        scale_y_continuous(expand = c(0, 0)) +
        theme_classic() +
        theme(axis.text = element_text(color = "black", size = 14),
              axis.title = element_text(color = "black", size = 14),
              legend.position = pos
        ) +
        guides(colour = guide_legend(override.aes = list(size=4))) +
        ylab("Density")
    } else {
      densityPlots[[polarisation]][[paste0("Factor",factor)]] <- ggplot(tmp, aes_string(paste0("Factor",factor),
                                                                                        color = "timepoint",
                                                                                        fill = "timepoint"
      )) +
        geom_density(size = .7, alpha = .6) +
        scale_colour_manual(values=col, name = "") +
        scale_fill_manual(values=col, name = "") +
        scale_x_continuous(expand = c(0, 0)) +
        scale_y_continuous(expand = c(0, 0)) +
        theme_classic() +
        theme(axis.text = element_text(color = "black", size = 14),
              axis.title = element_text(color = "black", size = 14),
              legend.position = pos
        ) +
        guides(colour = guide_legend(override.aes = list(size=4))) +
        ylab("Density")
    }
    
  }
}



##########
## GSEA ##
##########

utils::data(reactomeGS)

# conversion table from symbol to ensg
anno <- read.table("/g/scb2/zaugg/zaugg_shared/annotations/hg38/10x/refdata-cellranger-arc-GRCh38-2020-A-2.0.0/star/geneInfo.tab", sep = "\t", skip = 1)
colnames(anno) <- c("ENS","symbol","class")

# check for odd annotations
annoList <- list()
for(polarisation in polarisations) {
  table(rownames(mofaList[[polarisation]]@data$RNA$group1) %in% anno$symbol)
  n <- data.frame(symbol = rownames(mofaList[[polarisation]]@data$RNA$group1),
                  ens = NA)
  n$ens <- anno$ENS[match(n$symbol, anno$symbol)]
  print(polarisation)
  print(n[!complete.cases(n),])
  
  annoList[[polarisation]] <- n
}

# seems one symbol is oddly marked in M2 (transcript specific version), fix and annotation is found
annoList[["M2"]]$symbol[annoList[["M2"]]$symbol == "TBCE.1"] <- "TBCE"
annoList[["M2"]]$ens <- anno$ENS[match(annoList[["M2"]]$symbol, anno$symbol)]
annoList[["M2"]][!complete.cases(annoList[["M2"]]),]

rownames(mofaList[["M1"]]@data$RNA$group1) <- annoList[["M1"]]$ens
features_names(mofaList[["M1"]])$RNA <- annoList[["M1"]]$ens

rownames(mofaList[["M2"]]@data$RNA$group1) <- annoList[["M2"]]$ens
features_names(mofaList[["M2"]])$RNA <- annoList[["M2"]]$ens

gsea <- list()
for(polarisation in polarisations) {
  for(data in c("reactomeGS")) {
      gsea[[polarisation]][["reactomeGS"]][["res.positive"]] <- run_enrichment(mofaList[[polarisation]],
                                                                               feature.sets = reactomeGS,
                                                                               view = "RNA",
                                                                               sign = "positive",
                                                                               factors = factorsOfInterest[[polarisation]])
      
      gsea[[polarisation]][["reactomeGS"]][["res.negative"]] <- run_enrichment(mofaList[[polarisation]],
                                                                               feature.sets = reactomeGS,
                                                                               view = "RNA",
                                                                               sign = "negative",
                                                                               factors = factorsOfInterest[[polarisation]])
      gsea[[polarisation]][["reactomeGS"]][["all"]] <- run_enrichment(mofaList[[polarisation]],
                                                                      feature.sets = reactomeGS,
                                                                      view = "RNA",
                                                                      sign = "all",
                                                                      factors = factorsOfInterest[[polarisation]])
  }
}


## plot top terms per factor 
minQval <- 0.05
nTerms <- 10
fs <- list()
fs[["M1"]] <- paste0("Factor",factorsOfInterest[["M1"]])
fs[["M2"]] <- paste0("Factor",factorsOfInterest[["M2"]])


# order
ord <- list()
ord[["M1"]] <- c(2,1,3)
ord[["M2"]] <- c(3,2,1)

res <- list()
for(polarisation in polarisations) {
  for(f in fs[[polarisation]]) {
    if(f %in% paste0("Factor",c(3,7))) {
      res[[polarisation]][[f]] <- gsea[[polarisation]][["reactomeGS"]][["res.negative"]]
    } else {
      res[[polarisation]][[f]] <- gsea[[polarisation]][["reactomeGS"]][["res.positive"]]
    }
  }
}


# read in source data to produce gsea heat maps
res <- list()
for(polarisation in polarisations) {
  for(factor in factorsOfInterest[[polarisation]]) {
    res[[polarisation]] <- read.csv("./Figure2/gsea_",polarisation,"_",factor,"_gsea_results.csv") 
  }
}


topTerms <- list()
for(polarisation in polarisations) {
  for(f in fs[[polarisation]]) {
    r <- res[[polarisation]][[f]]$pval.adj[order(res[[polarisation]][[f]]$pval.adj[,f],decreasing = F),]
    r <- r[r[,f] < minQval,,drop=F]
    
    if(length(rownames(r)) > nTerms) {
      topTerms[[polarisation]][[f]] <- rownames(r)[1:nTerms]
    } else {
      topTerms[[polarisation]][[f]] <- rownames(r)
    }
  }
}

# get pvalues for terms for each factor
topTerms <- unique(c(unique(unlist(topTerms[["M1"]][ord[["M1"]]])),unique(unlist(topTerms[["M2"]][ord[["M2"]]]))))
topTerms <- topTerms[!is.na(topTerms)]
pvalM1 <- matrix(nrow = length(topTerms), ncol = 3,
                 dimnames = list(topTerms, fs[["M1"]]))
pvalM2 <- matrix(nrow = length(topTerms), ncol = 3,
                 dimnames = list(topTerms, fs[["M2"]]))

for(f in fs[["M1"]]) {
  for(i in rownames(pvalM1)) {
    pvalM1[i,f] <- res[["M1"]][[f]]$pval.adj[i,f]
  }
}

for(f in fs[["M2"]]) {
  for(i in rownames(pvalM2)) {
    pvalM2[i,f] <- ifelse(i %in% rownames(res[["M2"]][[f]]$pval.adj),
                          res[["M2"]][[f]]$pval.adj[i,f],1)
  }
}

pvalM1 <- -log10(pvalM1)
pvalM1[pvalM1 > 15] <- 15

pvalM2 <- -log10(pvalM2)
pvalM2[pvalM2 > 15] <- 15


# plot
draw(
  Heatmap(pvalM1[,ord[["M1"]]],
          col = circlize::colorRamp2(c(0, max(pvalM1)), c("white", "#a70000")),
          row_names_side = "left",
          show_column_names = TRUE,
          row_names_gp = gpar(fontsize = 10),
          column_names_gp = gpar(fontsize = 10),
          cluster_columns = FALSE,
          cluster_rows = F,
          column_title = "M1",
          column_title_gp = gpar(fontsize = 12),
          name = "-log10(padj)",
          rect_gp = gpar(col = "black", lwd = 1),
          border_gp = gpar(col = "black", lty = 1)) +
    Heatmap(pvalM2[,ord[["M2"]]],
            col = circlize::colorRamp2(c(0, max(pvalM2)), c("white", "#a70000")),
            row_names_side = "left",
            show_column_names = TRUE,
            row_names_gp = gpar(fontsize = 10),
            column_names_gp = gpar(fontsize = 10),
            cluster_columns = FALSE,
            column_title = "M2",
            column_title_gp = gpar(fontsize = 12),
            cluster_rows = F,
            name = "-log10(padj)",
            rect_gp = gpar(col = "black", lwd = 1),
            border_gp = gpar(col = "black", lty = 1)),
  padding = unit(c(5, 75, 2, 10), "mm"))


#################################
## Feature weights for factors ##
#################################

featWeightDf <- list()
featWeightPlots <- list()

cutRNA <- .02 # quantile cutoff % for defining interesting features
cutATAC <- .03 # quantile cutoff % for defining interesting features

# renaming to symbols
rownames(mofaList[["M1"]]@data$RNA$group1) <- annoList[["M1"]]$symbol
features_names(mofaList[["M1"]])$RNA <- annoList[["M1"]]$symbol

rownames(mofaList[["M2"]]@data$RNA$group1) <- annoList[["M2"]]$symbol
features_names(mofaList[["M2"]])$RNA <- annoList[["M2"]]$symbol

for(polarisation in polarisations) {
  
  omics <- names(mofaList[[polarisation]]@data)
  for(i in omics) {
    for(j in factorsOfInterest[[polarisation]]) {
      featWeight <- plot_weights(mofaList[[polarisation]], view = i, factors = j,
                                 abs = F, nfeatures = 10, return_data = T)
      featWeight$rank <- 1:nrow(featWeight)
      
      featWeightDf[[polarisation]][[i]][[paste0("Factor",j)]] <- featWeight
    }
  }
  
  
  for(i in omics) {
    for(j in factorsOfInterest[[polarisation]]) {
      df <- featWeightDf[[polarisation]][[i]][[paste0("Factor",j)]]
      
      if(i == "RNA") {
        valpos <- quantile(df$value, (1-cutRNA)) # set RNA cut
        valneg <- quantile(df$value, cutRNA)
      } else if(i == "cistopic") {
        valpos <- quantile(df$value, (1-cutATAC)) # set ATAC cut
        if(valpos < 0.5) {
          valpos <- 0.5
        }
        valneg <- quantile(df$value, cutATAC)
        if(valneg > -0.5) {
          valneg <- -0.5
        }
      }
      
      df$interest <- "no"
      df$interest[df$value > valpos] <- "yes"
      df$interest[df$value < valneg] <- "yes"
      
      featWeightDf[[polarisation]][[i]][[paste0("Factor",j)]] <- df
    }
  }
  
  # make feature weight plots highlighting top features
  for(i in omics) {
    for(j in factorsOfInterest[[polarisation]]) {
      pltdf <- featWeightDf[[polarisation]][[i]][[paste0("Factor",j)]]
      featWeightPlots[[polarisation]][[i]][[paste0("Factor",j)]] <- ggplot(pltdf, aes(value, rank, col = interest)) +
        geom_point(size = 0.75) +
        scale_color_manual(values = c("grey60","steelblue")) +
        theme_minimal() +
        #geom_text_repel(data = pltdf[pltdf$interest == "yes",],
        #  aes_string(label = "feature", col = "interest"),
        #  size = 4, segment.alpha = 0.25, segment.color = "black",
        #  segment.size = 0.3, show.legend = FALSE, max.overlaps = Inf) +
        theme(axis.text = element_text(color = "black")) +
        xlab("abs(Feature weight)") + ylab("Rank") +
        theme(legend.position = "none") +
        ggtitle(paste0(j," - ",i))
    }
  }
}

wrap_plots(featWeightPlots[["M1"]][["cistopic"]], ncol = 3)
wrap_plots(featWeightPlots[["M1"]][["RNA"]], ncol = 3)

wrap_plots(featWeightPlots[["M2"]][["cistopic"]], ncol = 2)
wrap_plots(featWeightPlots[["M2"]][["RNA"]], ncol = 3)

# make list of interesting features
featuresOfInterest <- list()
for(polarisation in polarisations) {
  for(omic in names(featWeightDf[[polarisation]])) {
    for(factor in names(featWeightDf[[polarisation]][[omic]])) {
      df <- featWeightDf[[polarisation]][[omic]][[factor]]
      featuresOfInterest[[polarisation]][[omic]][[factor]] <- as.character(df[df$interest == "yes","feature"])
    }
  }
}


#############################################
## Motif enrichment for interesting topics ##
#############################################

library(monaLisa)
library(SummarizedExperiment)
library(chromVARmotifs)
library(BSgenome.Hsapiens.UCSC.hg38)
library(qs)
library(TFBSTools)

motifs <- qread("/HOCOMOCOv12.pwmList.qs") # PWM list of HOCOMOCO v12 H12 INVIVO motifs
motifs <- do.call(PWMatrixList, motifs)

# load and format cistopicobj
cistopicObj <- list()
for(polarisation in polarisations) {
  cisTopicObject <- qread(paste0("./cistopicobj.filt.full.",polarisation,"only.qs"))
  cisTopicObject <- selectModel(cisTopicObject, type = 'maximum')
  cisTopicObject <- getRegionsScores(cisTopicObject, method = 'NormTop', scale = TRUE)
  cisTopicObject <- binarizecisTopics(cisTopicObject, thrP = 0.975, plot = FALSE)
  
  cistopicObj[[polarisation]] <- cisTopicObject
}


peakSets <- list()
for(polarisation in polarisations) {
  peakSet <- cistopicObj[[polarisation]]@binarized.cisTopics
  for(i in names(peakSet)) {
    peakSet[[i]]$id <- i
    colnames(peakSet[[i]]) <- c("score","id")
  }
  
  peakSet <- do.call(rbind, peakSet)
  peakSet$chr <- sub(".*\\.", "", sub(":.*", "",rownames(peakSet)))
  peakSet$start <- sub(".*:", "", sub("-.*", "",rownames(peakSet)))
  peakSet$end <- sub(".*-", "",rownames(peakSet))
  
  peakSets[[polarisation]] <- peakSet
}

rm(cistopicObj)
gc()

# get granges of topics of interest
peaksOfInterest <- list()
for(polarisation in polarisations){
  
  peakSet <- peakSets[[polarisation]]
  
  peakSet <- peakSet[peakSet$id %in% unique(unlist(featuresOfInterest[[polarisation]]$cistopic)),]
  peakSet <- makeGRangesFromDataFrame(peakSet, keep.extra.columns = T)
  
  peaksOfInterest[[polarisation]] <- peakSet
}

# get background peakset
allPeaks <- list()
for(polarisation in polarisations) {
  peakSet <- peakSets[[polarisation]][,c("chr","start","end")]
  peakSet <- peakSet[!duplicated(peakSet),]
  
  allPeaks[[polarisation]] <- makeGRangesFromDataFrame(peakSet)
}

# output background of LDSC
for(polarisation in polarisations) {
  peakSet <- data.frame(allPeaks[[polarisation]])[,c(1:3)]
  write.table(peakSet,
              paste0('/g/scb/zaugg/zaugg_shared/projects/midaseq/interpretation/macrophages/LDSC/',polarisation,'_allPeaks.bed'),
              row.names = F, col.names = F, quote = F, sep = "\t")
}

# get granges of topics of interest split by factor for LDSC reg.
peaksOfInterestByFactor <- list()
for(polarisation in polarisations) {
  for(factor in factorsOfInterest[[polarisation]]) {
    peakSet <- peakSets[[polarisation]]
    
    peakSet <- peakSet[peakSet$id %in% unique(unlist(featuresOfInterest[[polarisation]]$cistopic[[paste0("Factor",factor)]])),]
    peakSet <- makeGRangesFromDataFrame(peakSet, keep.extra.columns = T)
    
    peaksOfInterestByFactor[[polarisation]][[paste0("Factor",factor)]] <- peakSet
  }
}

for(polarisation in polarisations) {
  for(factor in names(peaksOfInterestByFactor[[polarisation]])) {
    peakSet <- peaksOfInterestByFactor[[polarisation]][[factor]]
    peakSet <- peakSet[,c("id")]
    colnames(peakSet@elementMetadata) <- "topic"
    
    peakSet <- sortSeqlevels(peakSet)
    peakSet <- sort(peakSet)
    
    peakSet <- data.frame(peakSet)[,c(1:3,6)]
    
    write.table(peakSet,
                paste0('/g/scb/zaugg/zaugg_shared/projects/midaseq/interpretation/macrophages/LDSC/',polarisation,'_',factor,'.bed'),
                row.names = F, col.names = F, quote = F, sep = "\t")
  }
}


# get region seqs
seq <- lapply(peaksOfInterest, function(x) getSeq(Hsapiens, x))

# motif enrichment
se <- list()
for(polarisation in polarisations) {
  se[[polarisation]] <- calcBinnedMotifEnrR(seqs = seq[[polarisation]],
                                            bins = factor(peaksOfInterest[[polarisation]]$id),
                                            pwmL = motifs,
                                            BPPARAM = BiocParallel::MulticoreParam(9),
                                            background = "genome",
                                            genome = BSgenome.Hsapiens.UCSC.hg38,
                                            verbose = T)
}


for(polarisation in polarisations) {
  #qsave(se, paste0("/g/scb/zaugg/zaugg_shared/projects/midaseq/interpretation/macrophages/monalisa.macrophages.",polarisation,"only.new.hocomoco.qs"))
  se <- qread(paste0("/g/scb/zaugg/zaugg_shared/projects/midaseq/interpretation/macrophages/monalisa.macrophages.",polarisation,"only.new.hocomoco.qs"))
}

write.csv(se$M1@assays@data$negLog10Padj, "/g/scb/zaugg/zaugg_shared/projects/midaseq/interpretation/macrophages/motifEnrich_pval_M1.csv",row.names = T, quote = F)
write.csv(se$M1@assays@data$log2enr, "/g/scb/zaugg/zaugg_shared/projects/midaseq/interpretation/macrophages/motifEnrich_enrichment_M1.csv",row.names = T, quote = F)
write.csv(se$M2@assays@data$negLog10Padj, "/g/scb/zaugg/zaugg_shared/projects/midaseq/interpretation/macrophages/motifEnrich_pval_M2.csv",row.names = T, quote = F)
write.csv(se$M2@assays@data$log2enr, "/g/scb/zaugg/zaugg_shared/projects/midaseq/interpretation/macrophages/motifEnrich_enrichment_M2.csv",row.names = T, quote = F)


motifPvalList <- list()
motifLogEnrList <- list()
topTFs <- list()
for(polarisation in polarisations) {
  for(i in factorsOfInterest[[polarisation]]) {
    ts <- colnames(se[[polarisation]])
    
    ## Take top TF hits per topic
    # cutoff at 0.001 and FC > abs(1.5)
    s <- SummarizedExperiment::assay(se[[polarisation]], "negLog10Padj")
    s2 <- SummarizedExperiment::assay(se[[polarisation]], "log2enr")
    
    top <- list()
    for(j in featuresOfInterest[[polarisation]]$cistopic[[paste0("Factor",i)]]) {
      x <- apply(s, 1, function(x) max(abs(x), 0, na.rm = TRUE)) > 3.0
      tmp <- s[x,j]
      
      tmp <- s[,j]
      tmp <- tmp[order(tmp,decreasing = T)]
      tmp <- tmp[tmp > -log10(0.001)]
      
      tmp2 <- s2[,j]
      vcHigh <- quantile(s2[,j],.9,na.rm=T)
      vcLow <- quantile(s2[,j],.1,na.rm=T)
      tmp2 <- tmp2[tmp2 < vcLow | tmp2 > vcHigh]
      
      tmp <- tmp[!is.na(tmp)]
      tmp2 <- tmp2[!is.na(tmp2)]
      
      tmp <- tmp[names(tmp) %in% names(tmp2)]
      
      tmp <- s[names(tmp[!is.na(tmp)]),,drop=F]
      #keep <- apply(tmp, 1, function(x) x[j] == max(x))
      #top[[j]] <- names(keep[keep == TRUE])
      #top[[j]] <- names(keep[keep == TRUE])[1:5]
      top[[j]] <- rownames(tmp)[1:15]
    }
    
    topTFs[[polarisation]][[paste0("Factor",i)]] <- unique(unlist(top))
    
    # subset by top TFs
    s <- unique(unlist(top))
    s <- s[!is.na(s)]
    
    s <- se[[polarisation]][s,ts]
    metadata(s)$bins <- factor(metadata(s)$bins, levels = unique(metadata(s)$bins))
    sel <- s
    
    # get pvals and cap
    motifPval <- sel@assays@data$negLog10Padj[,featuresOfInterest[[polarisation]]$cistopic[[paste0("Factor",i)]],drop = F]
    #rownames(motifPval) <- sub("_.*","",str_after_nth(rownames(motifPval),"_",2))
    rownames(motifPval) <- str_before_nth(sub("\\.H12INVIVO","",rownames(motifPval)),"\\.",2)
    
    motifPval[motifPval > quantile(motifPval,.9)] <- quantile(motifPval,.9)
    
    motifPvalList[[polarisation]][[paste0("Factor",i)]] <- motifPval
    
    # get log2enrich
    motifLogEnr <- sel@assays@data$log2enr[,featuresOfInterest[[polarisation]]$cistopic[[paste0("Factor",i)]],drop = F]
    #rownames(motifLogEnr) <- sub("_.*","",str_after_nth(rownames(motifLogEnr),"_",2))
    rownames(motifLogEnr) <- str_before_nth(sub("\\.H12INVIVO","",rownames(motifLogEnr)),"\\.",2)
    
    motifLogEnrList[[polarisation]][[paste0("Factor",i)]] <- motifLogEnr
  }
}


motifDotplot <- list()
for(polarisation in polarisations) {
  for(i in names(motifPvalList[[polarisation]])) {
    p <- reshape2::melt(motifPvalList[[polarisation]][[i]])
    e <- reshape2::melt(motifLogEnrList[[polarisation]][[i]])
    
    colnames(p) <- c("TF","Topic","pvalue")
    p$log2Enr <- e$value
    
    if(nrow(p) >=2) {
      clust <- hclust(dist(motifPvalList[[polarisation]][[i]]))
      dd <- as.dendrogram(clust)
      h <- ggtree::ggtree(dd)
      
      dplt <- ggplot(p, aes(Topic,TF,fill=pvalue,size=log2Enr)) +
        geom_point(pch=21) +
        scale_fill_gradient(low = "white",high="#a70000") +
        theme_minimal() + xlab("") + ylab("") +
        theme(axis.text = element_text(color = "black"),
              axis.text.x = element_text(angle = 90)) + ggtitle(i)
      
      motifDotplot[[polarisation]][[i]] <- cowplot::plot_grid(h, dplt, nrow = 1, rel_widths = c(0.2,2), align = 'h')
    } else {
      motifDotplot[[polarisation]][[i]] <- ggplot(p, aes(Topic,TF,fill=pvalue,size=log2Enr)) +
        geom_point(pch=21) +
        scale_fill_gradient(low = "white",high="#a70000") +
        theme_minimal() + xlab("") + ylab("") +
        theme(axis.text = element_text(color = "black"),
              axis.text.x = element_text(angle = 90)) + ggtitle(i)
    }
    
  }
}

# supp fig motif enrichment dot plots
wrap_plots(motifDotplot$M1, ncol = 3)
wrap_plots(motifDotplot$M2, ncol = 3)

