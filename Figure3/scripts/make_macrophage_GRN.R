########################################################################################
############################# scGRaNIE on macrophages data #############################
########################################################################################

#SET UP
library(qs)
library(Seurat)
library(tidyverse)
library(GRaNIE)
library(data.table)
library(Signac)

#DIRECTORIES
outdir <- "figure3/data"

#SETUP
source("figure3/scripts/src/singleCell.R")
source("figure3/scripts/src/runGRaNIE.R")
genomeAssembly = "hg38"

#READ DATA
seur <- qread("figure3/data/seuratObj.full.filtered.qs")

#Move the RNA normalisation PFlogPF into @assays$PFlogPF@data to make it work with GRaNIE
PFlogPF_assay <- CreateAssayObject(data =  seur@assays$RNA@scale.data)
seur[["PFlogPF"]] <- PFlogPF_assay

#Clean files and downsize seurat object
rm(PFlogPF_assay)

#PREPARE DATA FOR GRN CREATION
#Following vignette https://grp-zaugg.embl-community.io/GRaNIE/articles/GRaNIE_singleCell_eGRNs.html
prepareSeuratData_GRaNIE(seur, 
                         assayName_RNA="PFlogPF", assayName_ATAC="ATAC",
                         outputDir = "pseudobulk_100cells",
                         prepareData = FALSE, #skip QC
                         doDimPlots = TRUE,
                         pseudobulk_source = "cluster", #include clustering
                         clusterResolutions = 1,
                         minCellsPerCluster = 100, 
                         countAggregation = "mean", #calculate pseudobulk based on the mean expression across cells
                         file_RNA_features = "figure3/data/features_RNA_hg38.tsv.gz", #Gene definition file
                         saveSeuratObject = FALSE,
                         forceRerun = TRUE)

#RUN GRANIE
#create output dir
dir_output = paste0("GRN_HOCOMOCOv12/res1_100cells")
if (!dir.exists(dir_output)){
  dir.create(dir_output, recursive = T)
  } else {
    print("dir exists")
  }

#specify TFBS location
TFBS_folder = "" #TFBS database

#run GRaNIE
GRN = runGRaNIE(
  datasetName = "SUMseq_macrophages_HOCOMOCOv12",
  dir_output = dir_output,
  file_peaks = paste0(outdir, "pseudobulk_100cells/atac.pseudobulkFromClusters_res1_mean.tsv.gz"),
  file_rna = paste0(outdir, "pseudobulk_100cells/rna.pseudobulkFromClusters_res1_mean.tsv.gz"),
  file_metadata = paste0(outdir, "pseudobulk_100cells/metadata_res1_mean.tsv.gz"),
  normalization_peaks = "none", 
  normalization_rna = "none", 
  genomeAssembly = "hg38",
  nCores = 8,
  runNetworkAnalyses = FALSE,
  forceRerun = TRUE,
  TFBS_folder = TFBS_folder)
