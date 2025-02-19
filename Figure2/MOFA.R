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


source("mofaFunctions.R")

polarisations <- c("M1","M2")


#cols <- list("M1_gradient" = c("#0077b6",scales::seq_gradient_pal("#fbd9d3", "#a70000")(seq(0,1,length.out=4))))
cols <- list("M1_gradient" = c("#33CCEE","#CEF19D","#77BD98","#398684","#094869"))
cols[["M2_gradient"]] <- c("#33CCEE","#FEDA84","#FF9B83","#976393","#43457F")
cols[["reds"]] <- function(data){circlize::colorRamp2(c(0, max(data)), c("white", "#a70000"))}
cols[["greens"]] <- function(data){circlize::colorRamp2(c(0, max(data)), c("white", "#344E41"))}
cols[["blues"]] <- function(data){circlize::colorRamp2(c(0, max(data)), c("white", "#053061"))}
cols[["bw"]] <- function(data){circlize::colorRamp2(c(0, max(data)), c("white", "black"))}
cols[["redsAlt"]] <- function(data){circlize::colorRamp2(c(0, max(data)), c("white", "#512029"))}
cols[["greensAlt"]] <- function(data){circlize::colorRamp2(c(0, max(data)), c("white", "grey14"))}