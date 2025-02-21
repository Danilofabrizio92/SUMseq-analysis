#######################################
# Script to make panels from Figure 3 # 
#######################################

##### SET UP ##### 
library(qs)
library(GRaNIE)
library(data.table)
library(tidyverse)
library(igraph)
library(qgraph)
library(Matrix)
library(ggrastr)
library(Seurat)
library(plotgardener)
library(TxDb.Hsapiens.UCSC.hg38.knownGene)
library(SNPlocs.Hsapiens.dbSNP155.GRCh38)

filter <- dplyr::filter
select <- dplyr::select

##### READ DATA #####

#GRN data
grn <- qread("Figure3/data/GRN_HOCOMOCOv12/res1_100cells/GRN.qs")
grn_filt = getGRNConnections(grn, type = "all.filtered", include_TF_gene_correlations = TRUE,
                             include_geneMetadata = TRUE)
#Seurat object
seur <- qread("Figure3/data/seuratObj.full.filtered.qs")

#TF activity from chromVAR
chrom_z <- qread("Figure3/data/TFactivity.chromVARzscore.HOCOMOCOv12.qs")

#MOFA factors
mofa <- qread("Figure3/data/mofaFactors_M1M2.qs")

#Cluster information
clus <- fread("Figure3/data/pseudobulk_100cells/cluster_info_res1_mean.tsv.gz")
clusmeta <- fread("Figure3/data/pseudobulk_100cells/metadata_res1_mean.tsv.gz")

#AUCell scores per motif
auc <- qread("Figure3/data/AUC_scores_per_cell_per_TF.qs")

#LDSC results
res.filt <- fread("Figure3/data/LDSC_results_combined_filtered_h2_0.05_significant_0.1_2024-01-08.tsv")

#Disease SNPs that overlap STAT1, STAT2, IRF9 regulon
STAT1_GRN <- fread("Figure3/data/Disease_SNP_overlap_STAT1_STAT2_IRF9_regulon.tsv")


##### PREP #####
#get UMAP data for plotting
umap_data <- seur@reductions$wnn.umap@cell.embeddings %>% as.data.frame()

#get all genes present in seurat object
gene_list <- rownames(seur[["RNA"]])

#get all TFs from the GRN
TFs <- grn_filt %>% select(TF.name) %>% distinct() %>% pull()

#colour palette
state_cols <- c("M0-0h" = "#33CCEE",
                "M1-1h" = "#CEF19D", "M1-6h" = "#77BD98", "M1-10h" = "#398684", "M1-24h" = "#094869",
                "M2-1h" = "#FEDA84", "M2-6h" = "#FF9B83", "M2-10h" = "#976393", "M2-24h" = "#43457F")


##### FIGURE 3A: GRN PLOT #####

#save highly connected TFs
TF_connected <- grn_filt %>% 
  select(TF.name, gene.name) %>%
  distinct() %>%
  group_by(TF.name) %>%
  tally() %>%
  filter(n >= 4) %>%
  pull(TF.name)

#Make igraph object
# Create a unique identifier for each node
grn_filt_plot <- grn_filt %>%
  mutate(TF_id = paste0("TF_", TF.name),
         gene_id = paste0("Gene_", gene.name)) %>%
  filter(TF.name %in% TF_connected) %>% #save only highly connected TFs
  select(TF_id, gene_id) %>%
  distinct()

# Create a directed graph
g <- graph_from_data_frame(grn_filt_plot, directed = F)

#save vertex types
V(g)$type <- ifelse(V(g)$name %in% grn_filt_plot$TF_id, "TF", "Gene")

#save edges and vertices
e <- get.edgelist(g, names = FALSE)
v <- get.data.frame(g, what="vertices")

#Label only TFs and scale nodes based on degree
V(g)$label <- "" 
V(g)$label = ifelse(v$name %in% grn_filt_plot$TF_id, v$name, V(g)$label)
V(g)$label <- gsub("TF_", "", V(g)$label)

#Save g - source data for this plot
saveRDS(g, "Figure3/source_data/Figure3a_GRN_network.rds")

#Plot
pdf(file = "Figure3/plots/Figure3a_GRN_network.pdf", width = 7, height = 7)
plot(g, 
     vertex.label.font=1,
     vertex.label.cex=0.9, 
     vertex.color=ifelse(V(g)$type == "TF", "#33CCEE", "#FEDA84"),
     vertex.frame.color = NA,
     vertex.size=ifelse(V(g)$type == "TF", 6, 1.5),
     vertex.label.color="black",
     layout=layout_with_kk(g),
     edge.width = 0.06)
dev.off()

#NB this plot was made beautiful with CytoScape


##### FIGURE 3B: TF activities #####

#select relevant meta data columns
meta_data <- seur@meta.data %>% as.data.frame() %>% select(stateAndTimepoint, M1score1, M2score1)

#reshape chromVAR Z-score values
chrom_zt <- t(chrom_z) %>%
  as.data.frame() %>%
  rownames_to_column(var = "cell") 

#reshape and combine umap, AUC score, M1 and M2 module scores and chromVAR score data for plotting
plot_data_chrom <- do.call(cbind, list(meta_data, umap_data, auc)) %>% 
  rownames_to_column(var = "cell") %>%
  inner_join(chrom_zt, by = "cell") %>%
  pivot_longer(cols = c(-cell, -wnnUMAP_1, -wnnUMAP_2, -stateAndTimepoint, -M1score1, -M2score1),
               names_to = "TF",
               values_to = "value") %>%
  mutate(TF_source = case_when(str_detect(TF, "H12INVIVO") ~ "chromVAR",
                               !str_detect(TF, "H12INVIVO") ~ "AUCscore")) %>%
  mutate(TF_full = TF,
         TF = str_replace(TF, ".H12INVIVO.*", "")) %>% #change TF names to remove motif names
  mutate(stateAndTimepoint = factor(stateAndTimepoint, levels = c("M0-0h", "M1-1h", "M1-6h", "M1-10h", "M1-24h", "M2-1h", "M2-6h", "M2-10h", "M2-24h")))

#STAT1 line plot
TF_name = "STAT1"

line_colours <- c("#77BD98", "#398684", "#094869")

# Prepare label data frame
label_data <- data.frame(
  TF = c(TF_name, TF_name, TF_name),  # Facet variables
  x = c(-1, -0.7, 2), 
  y = c(19, 3, 18), 
  label = c("homodimer\nTF motif activity", "regulon activity", "heterodimer\nTF motif activity"),
  TF_full = c("STAT1.H12INVIVO.0.P.B", TF_name, "STAT1.H12INVIVO.1.P.B")
)

#Select the right TF
plot_data_chrom_STAT1 <- plot_data_chrom %>%
  filter(TF == TF_name) %>%
  filter(!str_detect(stateAndTimepoint, "M2")) %>%
  left_join(mofa$M1, by = c("cell" = "sample", "stateAndTimepoint")) %>%
  mutate(rank_value = (rank(value, ties.method = "min") / 1000), .by = TF_full)

#Save dataframe - source data for this plot
fwrite(plot_data_chrom_STAT1, "Figure3/source_data/Figure3b_STAT1_lineplot.tsv", sep = "\t")

#Plot
ggplot(plot_data_chrom_STAT1) +
  geom_smooth(aes(x = Factor1, y = rank_value, colour = TF_full), method = "gam", se = F) +
  theme_classic() +
  xlab("\nM1 sustained response") +
  ylab(expression(STAT1 ~ "(Rank" ~ "[x10"^"3"~"])")) +
  scale_color_manual(values = line_colours)  +
  theme(legend.title = element_blank(),
        legend.position = "none") +
  geom_text(data = label_data, aes(x = x, y = y, label = label, colour = TF_full), inherit.aes = FALSE)
ggsave("Figure3/plots/Figure3b_STAT1_lineplot.pdf", width = 4, height = 3, dpi = 300)

#NFKB line plot
TF_name = "NFKB1"
TF_motif = "NFKB1.H12INVIVO.0.PS.A"

line_colours <- c("gold2", "darkorange3")

# Prepare label data frame
label_data <- data.frame(
  TF = c(TF_name, TF_name),  # Facet variables
  x = c(-0.5, 0), 
  y = c(17, 8), 
  label = c("TF motif activity", "regulon activity"),
  TF_full = c(TF_motif, TF_name)
)

#Select the right TF
plot_data_chrom_NFKB1 <- plot_data_chrom %>%
  filter(TF == TF_name, TF_full == TF_motif | TF_full == TF_name) %>%
  filter(!str_detect(stateAndTimepoint, "M2")) %>%
  left_join(mofa$M1, by = c("cell" = "sample", "stateAndTimepoint")) %>%
  mutate(rank_value = (rank(value, ties.method = "min") / 1000), .by = TF_full)
  
#Save dataframe - source data for this plot
fwrite(plot_data_chrom_NFKB1, "Figure3/source_data/Figure3b_NFKB1_lineplot.tsv", sep = "\t")

#Plot
ggplot(plot_data_chrom_NFKB1) +
  geom_smooth(aes(x = Factor1, y = rank_value, colour = TF_full), method = "gam", se = F) +
  theme_classic() +
  xlab("\nM1 sustained response") +
  ylab(expression(NFKB1 ~ "\n(Rank" ~ "[x10"^"3"~"])")) +
  scale_color_manual(values = line_colours)  +
  theme(legend.title = element_blank(),
        legend.position = "none") +
  geom_text(data = label_data, aes(x = x, y = y, label = label, colour = TF_full), inherit.aes = FALSE)
ggsave("Figure3/plots/Figure3b_NFKB1_lineplot.pdf", width = 4, height = 3, dpi = 300)


##### FIGURE 3C: TF activities #####

#STAT1 HOMODIMER
TF_name = "STAT1"
TF_motif = "STAT1.H12INVIVO.0.P.B"

#Select the right TF
plot_data_chrom_STAT1_0.P.B <- plot_data_chrom %>%
  filter(TF == TF_name, TF_full == TF_motif | TF_full == TF_name) %>%
  select(-TF_full) %>% 
  filter(!str_detect(stateAndTimepoint, "M2")) %>%
  pivot_wider(names_from = TF_source, values_from = value)

#Save dataframe - source data for this plot
fwrite(plot_data_chrom_STAT1_0.P.B, "Figure3/source_data/Figure3c_STAT1_homodimer.tsv", sep = "\t")

#Plot
p <- ggplot(plot_data_chrom_STAT1_0.P.B) +
  geom_point(aes(x = AUCscore, y = chromVAR, color = stateAndTimepoint), alpha = 0.5, size = 0.2) +
  scale_color_manual(values = state_cols) +
  theme_classic() +
  theme(legend.title = element_blank()) +
  xlab(paste0("Regulon activity ", TF_name, "\n(AUC score)")) +
  ylab(paste0("TF motif activity\n", TF_name, " homodimer")) +
  guides(colour = guide_legend(override.aes = list(size=5)))
p2 <- rasterize(input=p, layers='Point', dpi=300) #make plot size smaller
ggsave(plot = p2, "Figure3/plots/Figure3c_STAT1_homodimer.pdf", width = 6, height = 6)

#STAT1 HETERODIMER
TF_name = "STAT1"
TF_motif = "STAT1.H12INVIVO.1.P.B"

plot_data_chrom_STAT1_1.P.B <- plot_data_chrom %>%
  filter(TF == TF_name, TF_full == TF_motif | TF_full == TF_name) %>%
  select(-TF_full) %>% 
  filter(!str_detect(stateAndTimepoint, "M2")) %>%
  pivot_wider(names_from = TF_source, values_from = value)

#Save dataframe - source data for this plot
fwrite(plot_data_chrom_STAT1_0.P.B, "Figure3/source_data/Figure3c_STAT1_heterodimer.tsv", sep = "\t")

#Plot
p <- ggplot(plot_data_chrom_STAT1_0.P.B) +
  geom_point(aes(x = AUCscore, y = chromVAR, color = stateAndTimepoint), alpha = 0.5, size = 0.2) +
  scale_color_manual(values = state_cols) +
  theme_classic() +
  theme(legend.title = element_blank()) +
  xlab(paste0("Regulon activity ", TF_name, "\n(AUC score)")) +
  ylab(paste0("TF motif activity\n", TF_name, " heterodimer")) +
  guides(colour = guide_legend(override.aes = list(size=5))) 
p2 <- rasterize(input=p, layers='Point', dpi=300)
ggsave(plot = p2, "Figure3/plots/Figure3c_STAT1_heterodimer.pdf", width = 6, height = 6)


##### FIGURE 3D: TF activities STAT1 AND STAT2 #####

#AUCell scores
plot_data_3d_AUC <- plot_data_chrom %>%
  filter(TF == "STAT1" | TF == "STAT2") %>%
  filter(TF_full == "STAT1" | TF_full == "STAT2") %>%
  select(-TF_full) %>% 
  filter(!str_detect(stateAndTimepoint, "M2")) %>%
  pivot_wider(names_from = TF, values_from = value)

#Save dataframe - source data for this plot
fwrite(plot_data_3d_AUC, "Figure3/source_data/Figure3d_STAT1_STAT2_AUC.tsv", sep = "\t")

#Plot
p <- ggplot(plot_data_3d_AUC) +
  geom_point(aes(x = STAT1, y = STAT2, color = stateAndTimepoint), alpha = 0.5, size = 0.2) +
  scale_color_manual(values = state_cols) +
  theme_classic() +
  theme(legend.title = element_blank()) +
  xlab("Regulon activity STAT1 \n(AUC score)") +
  ylab("Regulon activity STAT2 \n(AUC score)") +
  guides(colour = guide_legend(override.aes = list(size=3)))
p2 <- rasterize(input=p, layers='Point', dpi=300)
ggsave(plot = p2, "Figure3/plots/Figure3d_STAT1_STAT2_AUC.pdf", width = 6, height = 6)

#TF motif activity
plot_data_3d_chrom <- plot_data_chrom %>%
  filter(TF == "STAT1" | TF == "STAT2") %>%
  filter(TF_full == "STAT1.H12INVIVO.0.P.B" | TF_full == "STAT2.H12INVIVO.0.P.B") %>%
  select(-TF_full) %>% 
  filter(!str_detect(stateAndTimepoint, "M2")) %>%
  pivot_wider(names_from = TF, values_from = value)

#Save dataframe - source data for this plot
fwrite(plot_data_3d_chrom, "Figure3/source_data/Figure3d_STAT1_STAT2_chrom.tsv", sep = "\t")

#Plot
p <-  ggplot(plot_data_3d_chrom) +
  geom_point(aes(x = STAT1, y = STAT2, color = stateAndTimepoint), alpha = 0.5, size = 0.2) +
  scale_color_manual(values = state_cols) +
  theme_classic() +
  theme(legend.title = element_blank()) +
  xlab("TF motif activity \n STAT1 homodimer") +
  ylab("TF motif activity \n STAT2") +
  guides(colour = guide_legend(override.aes = list(size=3)))
p2 <- rasterize(input=p, layers='Point', dpi=300)
ggsave(plot = p2, "Figure3/plots/Figure3d_STAT1_STAT2_chromVAR.pdf", width = 6, height = 6)


##### FIGURE 3F: LDSC ENRICHMENT #####

#Dot plot of only GRN
plot_data_3e_GRN <- res.filt %>%
  filter(Name == "GRN_TFPeak02_peakGene01" | Name == "GRN_STAT1_STAT2_IRF9") %>%
  filter(adjP_trait < 0.05) %>%
  mutate(short_name = str_replace(Name, "GRN_TFPeak02_peakGene01", "GRN peaks"),
         short_name = str_replace(short_name, "GRN_STAT1_STAT2_IRF9", "ISGF3 complex peaks"),
         short_trait = str_replace(short_trait, "DNA methylation-estimated granulocyte pr", "Granulocyte proportions"),
         short_trait = str_replace(short_trait, "_\\[M\\+NH4\\]1\\+", ""),
         short_trait = str_replace(short_trait, "_\\[M-H\\]1-", "")) %>%
  mutate(short_trait = fct_reorder(short_trait, -adjP_trait)) # This trick update the factor levels

#Save dataframe - source data for this plot
fwrite(plot_data_3e_GRN, "Figure3/source_data/Figure3f_LDSC_results_GRN_regulons.tsv", sep = "\t")

#Plot
ggplot(plot_data_3e_GRN, aes(x = short_name, y = short_trait)) +
  geom_point(aes(color = adjP_trait), size = 3) +
  theme_classic() +
  scale_colour_gradient(
    limits = c(0, 0.05),
    low = "#a70000",
    high = "#fcf7f7",
    na.value = "white"
  ) +
  ylab(NULL) +
  xlab(NULL) +
  labs(colour = "adj. P-value\n") +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1),
        legend.title=element_text(size=10))
ggsave("Figure3/plots/Figure3f_LDSC_results_GRN_regulons.pdf", height = 3.5, width = 4.4, dpi = 300)


##### FIGURE 3G: DISEASE GENE AUC SCORES #####

#define disease modules
STAT1_CD <- STAT1_GRN %>%
  separate(disease, into = c("disease", "study_ID"), sep = "_", extra = "merge") %>% 
  filter(disease == "CD") %>%
  select(gene.name) %>%
  distinct() %>%
  filter(gene.name %in% rownames(seur@assays$RNA)) %>%
  pull(gene.name) %>% 
  list()
STAT1_IBD <- STAT1_GRN %>%
  separate(disease, into = c("disease", "study_ID"), sep = "_", extra = "merge") %>% 
  filter(disease == "IBD") %>%
  select(gene.name) %>%
  distinct() %>%
  filter(gene.name %in% rownames(seur@assays$RNA)) %>%
  pull(gene.name) %>% 
  list()
STAT1_eosinophil <- STAT1_GRN %>% 
  separate(disease, into = c("disease", "study_ID"), sep = "_", extra = "merge") %>% 
  filter(disease == "eosinophil") %>%
  select(gene.name) %>%
  distinct() %>%
  filter(gene.name %in% rownames(seur@assays$RNA)) %>%
  pull(gene.name)%>% 
  list()
STAT1_all <- grn_filt %>%
  filter(TF.name == "STAT1" | TF.name == "STAT2" | TF.name == "IRF9" ) %>%
  select(gene.name) %>%
  distinct() %>%
  filter(gene.name %in% rownames(seur@assays$RNA)) %>%
  pull(gene.name) %>% 
  list()

#Calculate scores per module
seur <- AddModuleScore(seur, features = STAT1_CD, name = "STAT1_CD", assay = "RNA")
seur <- AddModuleScore(seur, features = STAT1_IBD, name = "STAT1_IBD", assay = "RNA")
seur <- AddModuleScore(seur, features = STAT1_eosinophil, name = "STAT1_eosinophil", assay = "RNA")
seur <- AddModuleScore(seur, features = STAT1_all, name = "STAT1_regulon", assay = "RNA")

#combine UMAP and module score data for plotting
meta_data <- seur@meta.data %>% as.data.frame()
plot_data_ds_umap <- cbind(umap_data, meta_data) %>% 
  rownames_to_column(var = "cell") %>%
  filter(!str_detect(stateAndTimepoint, "M2")) %>%
  left_join(mofa$M1, by = c("cell" = "sample", "state", "timepoint", "stateAndTimepoint")) %>%
  pivot_longer(cols = starts_with("STAT1"),
               names_to = "TF_disease",
               values_to = "value_disease_module")

#Save dataframe - source data for this plot
fwrite(plot_data_ds_umap, "Figure3/source_data/Figure3g_Disease_module_line_plot.tsv", sep = "\t")

#plot along factor 1
plot_data_ds_umap %>%
  mutate(TF_disease = str_replace(TF_disease, "STAT1_", ""),
         TF_disease = str_replace(TF_disease, "1", ""),
         TF_disease = str_replace(TF_disease, "regulon", "ISGF3 complex\nregulon"),
         TF_disease = str_replace(TF_disease, "CD", "Crohn's disease"),
         TF_disease = str_replace(TF_disease, "IBD", "Infl. bowel disease"),
         TF_disease = str_replace(TF_disease, "eosinophil", "eosinophil count")) %>%
  ggplot(., aes(x = Factor1, y = value_disease_module)) +
  geom_smooth(aes(color = TF_disease, linetype = TF_disease), method = "gam", se = F, ) +
  scale_color_manual(values = c("grey40", "grey80", "grey60", "black")) +
  scale_linetype_manual(values = c("solid", "solid", "solid", "dashed")) +
  theme_classic() +
  xlab("Sustained response") +
  ylab("Disease module AUC score") +
  theme(legend.title = element_blank())
ggsave("Figure3/plots/Figure3g_Disease_module_line_plot.pdf", width = 6, height = 5, dpi = 300)


##### FIGURE 3H: LOCUS PLOT #####

##### TRACE PLOT CD40 #####
#Trace plot of the rs4810485 / CD40 region - all peak target genes
tmp <- STAT1_GRN %>% filter(SNP == "rs4810485") 
chr <- tmp %>% select(gene.chr) %>% distinct() %>% pull(gene.chr) %>% as.character()
start <- tmp %>% mutate(min = min(gene.start)) %>% select(min) %>% distinct() %>% pull(min) - 8000
end <- tmp %>% mutate(max = max(gene.end)) %>% select(max) %>% distinct() %>% pull(max) + 8000

#save SNP location
rs4810485_loc <- snpsById(SNPlocs.Hsapiens.dbSNP155.GRCh38, "rs4810485", ifnotfound="drop") 
seqlevelsStyle(rs4810485_loc) <- "UCSC"
rs4810485_loc <- rs4810485_loc %>% as.data.frame()

#make BEDPE file from connections
#col 1-3: chr, start, end for peak
#col 4-6: chr, start, end for target gene
#col 7: name (in this case: of gene)
#col 8: score
#col 9: strand of peak ("." = NA)
#col 10: strand of target gene

bedpe <- tmp %>%
  separate(peak, into = c("peak.chr", "peak.start", "peak.end"), remove = F) %>%
  mutate(score = 0,
         strand1 = ".",
         strand2 = ".",
         peak.start = as.numeric(peak.start),
         peak.end = as.numeric(peak.end),
         gene.end.fake = gene.start + 100, #to avoid getting a weird plot onto the whole CD40 gene
         mLog10Padj = -log10(peak_gene.p_adj)) %>%
  select(peak.chr, peak.start, peak.end, gene.chr, gene.start, gene.end.fake, gene.name, strand1, strand2, mLog10Padj, peak_gene.r, gene.end) %>%
  distinct()

#Start plot
pdf(file = "Figure3/plots/Figure3h_CD40_region_traceplot.pdf", width = 12, height = 4)

pageCreate(
  width = 12, height = 4, default.units = "inches",
  showGuides = F, xgrid = 0, ygrid = 0
)
#peaks to genes arches
p <- plotPairsArches(
  data = bedpe, chrom = chr, 
  chromstart = start, chromend = end, assembly = "hg38",
  x = 0.5, y = 0.5, width = 11, height = 1,
  just = c("left", "top"), default.units = "inches",
  style = "2D",
  archHeight = "mLog10Padj",
  fill = colorby("peak_gene.r", range = c(0, max(bedpe$peak_gene.r))),
  linecolor = colorby("peak_gene.r", range = c(0, max(bedpe$peak_gene.r))),
  alpha = 1,
  baseline = F)
#peak-gene p-value axis
annoYaxis(
  plot = p, 
  at = seq(0,
           bedpe$mLog10Padj %>% max() %>% ceiling(),
           1),
  axisLine = TRUE, 
  fontsize = 8
)
#peak-gene p-value axis title
plotText(
  label = "-log10(P-adjusted)", x = 0.15, y = 1, rot = 90,
  fontsize = 8, fontface = "bold", just = "center",
  default.units = "inches"
)
#peak-gene r2 legend
annoHeatmapLegend(
  plot = p, x = 11, y = 0.5, height = .8, width = .1,
  fontcolor = "black",
  # ticks = T,  # goes between 0-1l net between actual min and max
)
#peak-gene r2 legend title
plotText(
  label = "ρ", x = 11.2, y = .85, rot = 0,
  fontsize = 8, fontface = "bold", just = "center",
  default.units = "inches"
)
#target gene locations
plotRanges(
  bedpe %>% select(gene.chr, gene.start, gene.end),
  chrom = chr, chromstart = start,
  chromend = end, assembly = "hg38",
  #linecolor = "#a70000",
  fill = "#a70000",
  x = 0.5, y = 1.5, width = 11, height = .1,
  just = c("left", "top"), default.units = "inches", collapse = T
)
#genome scale
annoGenomeLabel(
  plot = p, 
  x = 0.25, y = 1.78, 
  scale = "Kb",
  fontcolor = "grey", 
  fontsize = 10,
  default.units = "inches",
  boxWidth = 0.5)
#plot SNP location
plotRanges(
  rs4810485_loc %>% mutate(pos2 = pos + 500) %>% select(seqnames, pos, pos2), #add to make line visible
  chrom = chr, chromstart = start,
  chromend = end, assembly = "hg38",
  x = 0.5, y = 2.0, width = 11, height = .2,
  just = c("left", "top"), default.units = "inches", collapse = T,
  fill = "darkgreen")
#plot SNP text
plotText(
  label = "rs4810485", x = 6.17, y = 2.1, rot = 0,
  fontsize = 8, fontcolor = "darkgreen", just = "center",
  default.units = "inches"
)
#add genes in the region and highlight
plotGenes(
  chrom = chr, chromstart = start, chromend = end,
  assembly = "hg38",
  x = 0.5, y = 2.3, width = 11, height = 0.7,
  just = c("left", "top"), default.units = "inches",
  geneHighlights = data.frame(gene = as.character(bedpe$gene.name), color = "#a70000")
)
dev.off()

#Trace plot of the rs4810485 / CD40 region - only CD40
tmp <- STAT1_GRN %>% filter(SNP == "rs4810485") %>% filter(gene.name == "CD40") %>% distinct()
chr <- tmp %>% select(gene.chr) %>% distinct() %>% pull(gene.chr) %>% as.character()
start <- tmp %>% mutate(min = min(gene.start)) %>% select(min) %>% distinct() %>% pull(min) - 1000
end <- tmp %>% mutate(max = max(gene.end)) %>% select(max) %>% distinct() %>% pull(max) + 1000

bedpe <- tmp %>%
  separate(peak, into = c("peak.chr", "peak.start", "peak.end"), remove = F) %>%
  mutate(score = 0,
         strand1 = ".",
         strand2 = ".",
         peak.start = as.numeric(peak.start),
         peak.end = as.numeric(peak.end),
         #peak.start.fake = peak.start + (peak.end - peak.start)/2,
         peak.end.fake = peak.start + 1,
         gene.end.fake = gene.start + 1, #to avoid getting a weird plot onto the whole CD40 gene
         mLog10Padj = -log10(peak_gene.p_adj)) %>%
  select(peak.chr, peak.start, peak.end.fake, gene.chr, gene.start, gene.end.fake, gene.name, strand1, strand2, mLog10Padj, peak_gene.r, gene.end, peak.start, peak.end) %>%
  distinct()

pdf(file = "Figure3/plots/Figure3h_CD40_zoomed_in_traceplot.pdf", width = 6, height = 4)
pageCreate(
  width = 6, height = 2.5, default.units = "inches",
  showGuides = F, xgrid = 0, ygrid = 0
)
#peaks to genes arches
p <- plotPairsArches(
  data = bedpe, chrom = chr, 
  chromstart = start, chromend = end, assembly = "hg38",
  x = 0.5, y = 0.5, width = 5.5, height = 1,
  just = c("left", "top"), default.units = "inches",
  style = "2D",
  archHeight = "mLog10Padj",
  fill = colorby("peak_gene.r", range = c(0, max(bedpe$peak_gene.r))),
  linecolor = colorby("peak_gene.r", range = c(0, max(bedpe$peak_gene.r))),
  alpha = 1,
  baseline = F)
#peak-gene p-value axis
annoYaxis(
  plot = p, 
  at = seq(0,
           bedpe$mLog10Padj %>% max() %>% ceiling(),
           1),
  axisLine = TRUE, 
  fontsize = 8
)
#peak-gene p-value axis title
plotText(
  label = "-log10(P-adjusted)", x = 0.15, y = 1, rot = 90,
  fontsize = 8, fontface = "bold", just = "center",
  default.units = "inches"
)
#peak location
plotRanges(
  bedpe %>% select(peak.chr, peak.start, peak.end),
  chrom = chr, chromstart = start,
  chromend = end, assembly = "hg38",
  linecolor = "navy",
  fill = "lightyellow",
  x = 0.5, y = 1.5, width = 5.5, height = .1,
  just = c("left", "top"), default.units = "inches", collapse = T
)
#plot the text "peak"
#plotText(
#  label = "peak", x = 1.36, y = 1.54, rot = 0,
#  fontsize = 5, fontcolor = "navy", just = "center",
#  default.units = "inches"
#)
#add genes in the region and highlight
plotGenes(
  chrom = chr, chromstart = start, chromend = end,
  assembly = "hg38",
  x = 0.5, y = 1.35, width = 5.5, height = 1,
  just = c("left", "top"), default.units = "inches",
  geneHighlights = tibble(gene = "CD40", color = "#a70000")
)
#plot SNP location
plotRanges(
  rs4810485_loc %>% mutate(pos2 = pos + 20) %>% select(seqnames, pos, pos2),
  chrom = chr, chromstart = start,
  chromend = end, assembly = "hg38",
  x = 0.5, y = 1.9, width = 5.5, height = .15,
  just = c("left", "top"), default.units = "inches", collapse = T,
  fill = "darkgreen"
)
#plot SNP text
plotText(
  label = "rs4810485", x = 1.68, y = 1.97, rot = 0,
  fontsize = 8, fontcolor = "darkgreen", just = "center",
  default.units = "inches"
)
dev.off()

