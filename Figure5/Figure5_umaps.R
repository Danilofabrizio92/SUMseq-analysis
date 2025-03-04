library(Seurat)
library(Signac)
library(Matrix)
library(dplyr)
library(strex)
library(qs)
library(ggplot2)
library(patchwork)
library(viridis)
library(tidyverse)
library(Nebulosa)
library(AUCell)
library(GSEABase)

lines <- c("OE","KD")

##########
## Data ##
##########

# Cell barcodes
cells <- data.table::fread("cells.tsv", header = FALSE)$V1

# Gene-cell matrix
gene_cell_matrix_raw <- readMM("gene_cell_matrix.mtx")
gene_cell_matrix_normalized <- readMM("gene_cell_matrix_pflogpf_normalised.mtx")
genes <- read.table("genes.tsv", header = FALSE)$V1
rownames(gene_cell_matrix_normalized) <- rownames(gene_cell_matrix_raw)  <- genes
colnames(gene_cell_matrix_normalized) <- colnames(gene_cell_matrix_raw) <- cells

# filter genes
rs <- data.frame(rowSums(gene_cell_matrix_raw))
colnames(rs) <- "rowSums"
ggplot(rs, aes(rowSums)) + geom_histogram(bins = 100) + scale_x_log10() + geom_vline(xintercept = 50)
rs <- rs[rs$rowSums > 50,, drop = F]
keepGenes <- rownames(rs)

gene_cell_matrix_raw <- gene_cell_matrix_raw[rownames(gene_cell_matrix_raw) %in% keepGenes,]
gene_cell_matrix_normalized <- gene_cell_matrix_normalized[rownames(gene_cell_matrix_normalized) %in% keepGenes,]

# Peak-cell matrix 
peak_cell_matrix <- readMM("peak_cell_matrix.mtx")
peaks <- read.table("peaks.tsv", header = FALSE)$V1
rownames(peak_cell_matrix) <- peaks
colnames(peak_cell_matrix) <- cells

# Peak ranges
peak_ranges <- data.frame(chr = str_before_first(peaks,"-"), 
                          start = sub("-.*","",str_after_first(peaks,"-")), 
                          end = str_after_last(peaks,"-"))
peak_ranges <- GenomicRanges::makeGRangesFromDataFrame(peak_ranges)

# seurat object
seurat <- CreateSeuratObject(counts = gene_cell_matrix_raw)
seurat[['ATAC']] <- CreateChromatinAssay(counts = peak_cell_matrix, ranges = peak_ranges)

meta <- data.table::fread("metadata.tsv")
seurat@meta.data <- cbind(seurat@meta.data, meta)

# normalisation
seurat@assays$RNA@data <- as.matrix(gene_cell_matrix_normalized)

DefaultAssay(seurat) <- "ATAC"
seurat <- RunTFIDF(seurat)

#########
## WNN ##
#########

seurat_list <- list()
for(line in lines) {
  DefaultAssay(seurat) <- "RNA"
  seurat_list[[line]] <- subset(seurat, subset = CRISPR_line == line)
}

rm(seurat)
gc()

for(line in lines) {
  DefaultAssay(seurat_list[[line]]) <- "RNA"
  seurat_list[[line]] <- FindVariableFeatures(seurat_list[[line]])
  seurat_list[[line]] <- ScaleData(seurat_list[[line]])
  seurat_list[[line]] <- RunPCA(seurat_list[[line]]) 
  seurat_list[[line]] <- RunUMAP(seurat_list[[line]], dims = 1:50, reduction.name = 'umap.rna', reduction.key = 'rnaUMAP_')
  
  DefaultAssay(seurat_list[[line]]) <- "ATAC"
  seurat_list[[line]] <- FindTopFeatures(seurat_list[[line]], min.cutoff = 'q0')
  seurat_list[[line]] <- RunSVD(seurat_list[[line]])
  seurat_list[[line]] <- RunUMAP(seurat_list[[line]], reduction = 'lsi', dims = 2:50, reduction.name = "umap.atac", reduction.key = "atacUMAP_")
  
  seurat_list[[line]] <- FindMultiModalNeighbors(seurat_list[[line]], reduction.list = list("pca", "lsi"), dims.list = list(1:50, 2:50))
  seurat_list[[line]] <- RunUMAP(seurat_list[[line]], nn.name = "weighted.nn", reduction.name = "wnn.umap", reduction.key = "wnnUMAP_")
}

for(line in lines) {
  seurat_list[[line]]@meta.data$Day <- factor(seurat_list[[line]]@meta.data$Day, levels = c("Day_0","Day_4","Day_12","Day_18"))
}

DimPlot(seurat_list[["OE"]], 
        cols = DiscretePalette(n = 4, palette = "polychrome"),
        reduction = "wnn.umap", 
        group.by = "Day", 
        repel = TRUE) + ggtitle("OE line") + theme_void() +
  
  (DimPlot(seurat_list[["KD"]], 
           cols = DiscretePalette(n = 4, palette = "polychrome"),
           reduction = "wnn.umap", 
           group.by = "Day", 
           repel = TRUE) + ggtitle("KD line") + theme_void())

for(line in lines) {
  seurat_list[[line]] <- FindClusters(seurat_list[[line]], 
                                      graph.name = "wsnn", 
                                      algorithm = 3, 
                                      resolution = .4)
}


###############
## Filtering ##
###############

table(seurat_list[["OE"]]$seurat_clusters)
table(seurat_list[["KD"]]$seurat_clusters)

# filter cluters with < 10 cells
for(line in lines) {
  clusFilter <- table(seurat_list[[line]]$seurat_clusters)
  clusFilter <- names(clusFilter[clusFilter > 10])
  seurat_list[[line]] <- subset(seurat_list[[line]], subset = seurat_clusters %in% clusFilter)
}


for(line in lines) {
  DefaultAssay(seurat_list[[line]]) <- "RNA"
  seurat_list[[line]] <- FindVariableFeatures(seurat_list[[line]])
  seurat_list[[line]] <- ScaleData(seurat_list[[line]])
  seurat_list[[line]] <- RunPCA(seurat_list[[line]]) 
  seurat_list[[line]] <- RunUMAP(seurat_list[[line]], dims = 1:50, reduction.name = 'umap.rna', reduction.key = 'rnaUMAP_')
  
  DefaultAssay(seurat_list[[line]]) <- "ATAC"
  seurat_list[[line]] <- FindTopFeatures(seurat_list[[line]], min.cutoff = 'q0')
  seurat_list[[line]] <- RunSVD(seurat_list[[line]])
  seurat_list[[line]] <- RunUMAP(seurat_list[[line]], reduction = 'lsi', dims = 2:50, reduction.name = "umap.atac", reduction.key = "atacUMAP_")
  
  seurat_list[[line]] <- FindMultiModalNeighbors(seurat_list[[line]], reduction.list = list("pca", "lsi"), dims.list = list(1:50, 2:50))
  seurat_list[[line]] <- RunUMAP(seurat_list[[line]], nn.name = "weighted.nn", reduction.name = "wnn.umap", reduction.key = "wnnUMAP_")
  
  seurat_list[[line]] <- FindClusters(seurat_list[[line]], 
                                      graph.name = "wsnn", 
                                      algorithm = 3, 
                                      resolution = .4)
}

table(seurat_list[["OE"]]$seurat_clusters)
table(seurat_list[["KD"]]$seurat_clusters)

# filter cluters with < 10 cells in OE
for(line in "OE") {
  clusFilter <- table(seurat_list[[line]]$seurat_clusters)
  clusFilter <- names(clusFilter[clusFilter > 10])
  seurat_list[[line]] <- subset(seurat_list[[line]], subset = seurat_clusters %in% clusFilter)
}

for(line in "OE") {
  DefaultAssay(seurat_list[[line]]) <- "RNA"
  seurat_list[[line]] <- FindVariableFeatures(seurat_list[[line]])
  seurat_list[[line]] <- ScaleData(seurat_list[[line]])
  seurat_list[[line]] <- RunPCA(seurat_list[[line]]) 
  seurat_list[[line]] <- RunUMAP(seurat_list[[line]], dims = 1:50, reduction.name = 'umap.rna', reduction.key = 'rnaUMAP_')
  
  DefaultAssay(seurat_list[[line]]) <- "ATAC"
  seurat_list[[line]] <- FindTopFeatures(seurat_list[[line]], min.cutoff = 'q0')
  seurat_list[[line]] <- RunSVD(seurat_list[[line]])
  seurat_list[[line]] <- RunUMAP(seurat_list[[line]], reduction = 'lsi', dims = 2:50, reduction.name = "umap.atac", reduction.key = "atacUMAP_")
  
  seurat_list[[line]] <- FindMultiModalNeighbors(seurat_list[[line]], reduction.list = list("pca", "lsi"), dims.list = list(1:50, 2:50))
  seurat_list[[line]] <- RunUMAP(seurat_list[[line]], nn.name = "weighted.nn", reduction.name = "wnn.umap", reduction.key = "wnnUMAP_")
  
  seurat_list[[line]] <- FindClusters(seurat_list[[line]], 
                                      graph.name = "wsnn", 
                                      algorithm = 3, 
                                      resolution = .6)
}

#########################
## Clusters within day ##
#########################

for (line in lines) {
  for (day in unique(seurat_list[[line]]$Day)) {
    Idents(seurat_list[[line]]) <- "Day"
    seurat_list[[line]] <- FindSubCluster(seurat_list[[line]],cluster = day, subcluster.name = paste0(day,"_sub"), graph.name = "wsnn", resolution = .1)
  }
}


for (line in lines) {
  seurat_list[[line]]$day_clusters <- NA
  for (day in unique(seurat_list[[line]]$Day)) {
    seurat_list[[line]]$day_clusters[seurat_list[[line]]$Day == day] <- seurat_list[[line]]@meta.data[seurat_list[[line]]$Day == day,paste0(day,"_sub")] 
    Idents(seurat_list[[line]]) <- "day_clusters"
  }
}

## annotate clusters with target gene
seurat_list[["OE"]]$cluster_annotation <- NA
seurat_list[["KD"]]$cluster_annotation <- NA

for(line in lines) {
  seurat_list[[line]]$cluster_annotation <- paste0(seurat_list[[line]]$day_clusters,"-",seurat_list[[line]]$Conditions)  
}


###################
## UMAP plotting ##
###################

## load source data
umap <- list()
for(line in lines) {
  umap[[line]] <- read.csv(paste0("Figure5/",line,"_umap.csv"))
}

daySplit <- paste0("Day_18_",c(1,3)) 
umap[[line]]$Day_new <- as.character(umap[[line]]$Day)
umap[[line]]$Day_new[umap[[line]]$day_clusters %in% daySplit] <- "Day_18-2"
umap[[line]]$Day <- umap[[line]]$Day_new

umap_plots <- list()
for(line in lines) {
  # drop small clusters
  keep <- table(umap[[line]]$cluster_annotation)
  keep <- names(keep)[keep > 100]
  umap[[line]] <- umap[[line]][umap[[line]]$cluster_annotation %in% keep,]
  
  require(colorspace)
  generate_shades <- function(base_color) {
    shades <- darken(base_color, amount = seq(0.3, 0, length.out = 4))
    return(shades)
  }
  
  if(line == "OE") {
    umap[[line]] <- umap[[line]] %>%
      mutate(
        group = case_when(
          grepl("OE_ctrl", cluster_annotation) ~ "OE_ctrl",
          grepl("GATA2_OE", cluster_annotation) ~ "GATA2_OE",
          grepl("NR4A2_OE", cluster_annotation) ~ "NR4A2_OE",
          grepl("SOX17_OE", cluster_annotation) ~ "SOX17_OE"
        ),
        state = as.numeric(sub(".*Day_\\d+_(\\d+)-.*", "\\1", cluster_annotation))
      )
    
    base_colors <- list(
      "OE_ctrl" = "#33CCEE",
      "GATA2_OE" = "#CEF19D",
      "NR4A2_OE" = "#77BD98",
      "SOX17_OE" = "#094869"
    )
    
  } else {
    umap[[line]] <- umap[[line]] %>%
      mutate(
        group = case_when(
          grepl("KD_ctrl", cluster_annotation) ~ "KD_ctrl",
          grepl("GATA2_KD", cluster_annotation) ~ "GATA2_KD",
          grepl("NR4A2_KD", cluster_annotation) ~ "NR4A2_KD",
          grepl("SOX17_K", cluster_annotation) ~ "SOX17_KD"
        ),
        state = as.numeric(sub(".*Day_\\d+_(\\d+)-.*", "\\1", cluster_annotation))
      )
    
    base_colors <- list(
      "KD_ctrl" = "#33CCEE",
      "GATA2_KD" = "#CEF19D",
      "NR4A2_KD" = "#77BD98",
      "SOX17_KD" = "#094869"
    )
  }
  
  color_map <- lapply(base_colors, generate_shades)
  
  umap[[line]] <- umap[[line]] %>%
    rowwise() %>%
    mutate(color = color_map[[group]][state + 1]) %>%
    ungroup()
  
  umap[[line]] <- umap[[line]] %>%
    mutate(group_state = paste(group, state, sep = "_"))
  color_legend <- setNames(umap[[line]]$color, umap[[line]]$group_state)
  
  umap_plots[[line]] <- ggplot(umap[[line]][sample(1:nrow(umap[[line]]),nrow(umap[[line]])),], aes(x = wnnUMAP_1, y = wnnUMAP_2, color = group_state)) +
    ggrastr::geom_point_rast(size = .25) +
    scale_color_manual(values = color_legend, 
                       name = "",
                       guide = guide_legend(override.aes = list(size = 3))) +
    scale_fill_identity() +
    theme_void()
}

wrap_plots(umap_plots)
