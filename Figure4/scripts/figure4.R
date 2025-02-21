#######################################
# Script to make panels from Figure 4 # 
#######################################

##### SET UP ##### 
library(data.table)
library(tidyverse)
library(Seurat)
library(viridis)
library(qs)
library(ggrastr)
library(Signac)
library(ComplexHeatmap)
library(colorRamp2)

filter <- dplyr::filter
select <- dplyr::select

##### READ DATA #####

#Seurat object
seur <- qread("Figure4/data/Tcells_seuratObj_normalised_integrated_chromVAR.qs")

#read AUC scores for literature markers
auc <- fread("Figure4/data/AUC_scores_literature_markers_per_cell_per_condition.tsv")

#read chromVAR markers per time point
markers_chromvar_time <- fread("Figure4/data/ATAC_chromVAR_markers_per_timepoint.tsv")

#read chromVAR markers per state
markers_chromvar_5d <- fread("Figure4/data/ATAC_chromVAR_markers_per_condition_5d.tsv")
markers_chromvar_5d4h <- fread("Figure4/data/ATAC_chromVAR_markers_per_condition_5d4h.tsv")

##### PREP #####

#save metadata and UMAP data
meta <- seur@meta.data
umap_data <- seur@reductions$wnn.umap@cell.embeddings %>% as.data.frame()

#colour palette
palette <- c("Th0_5d" = "#A6CEE3", "iTreg_5d" = "#B2DF8A", "Th1_5d" = "#FB9A99", "Th17_5d" = "#FDBF6F", "Th2_5d" = "#CAB2D6", "IFNb_5d" = "navajowhite2",
             "Th0_5d4h" = "#1F78B4", "iTreg_5d4h" = "#33A02C", "Th1_5d4h" = "#E31A1C", "Th17_5d4h" = "#FF7F00", "Th2_5d4h" = "#6A3D9A", "IFNb_5d4h" = "#B15928")

#levels of conditions
condition_lvls <- c("Th0_5d", "iTreg_5d", "Th2_5d", "Th1_5d", "Th17_5d", "IFNb_5d",
                    "Th0_5d4h", "iTreg_5d4h", "Th2_5d4h", "Th1_5d4h", "Th17_5d4h", "IFNb_5d4h")


##### FIGURE 4B: UMAP WITH CELL SUBSETS AND DONORS #####

#combine meta data and UMAP data
plot_data <- cbind(umap_data, meta)

#Save dataframe - source data for this plot
fwrite(plot_data, "Figure4/source_data/Figure4b_UMAP.tsv", sep = "\t")

# CONDITION #

#plot the umap coloured by condition
p1 <- ggplot(plot_data) +
  geom_point(aes(x = wnnUMAP_1, y = wnnUMAP_2, colour = fct_relevel(Condition_simple, condition_lvls)), size = 0.05, alpha = 0.5) +
  theme_classic() +
  theme(legend.title = element_blank()) +
  guides(colour = guide_legend(override.aes = list(size=3.5))) +
  scale_color_manual(values = palette) +
  xlab("WNN UMAP 1") +
  ylab("WNN UMAP 2") 
p1 <- rasterize(input=p1, layers='Point', dpi=300)

# DONOR #

#plot the umap coloured by donor
p2 <- ggplot(plot_data) +
  geom_point(aes(x = wnnUMAP_1, y = wnnUMAP_2, colour = Donor), size = 0.05, alpha = 0.5) +
  theme_classic() +
  theme(legend.title = element_blank()) +
  guides(colour = guide_legend(override.aes = list(size=3.5))) +
  scale_color_brewer(palette = "Set2") +
  xlab("WNN UMAP 1") +
  ylab("WNN UMAP 2") 
p2 <- rasterize(input=p2, layers='Point', dpi=300)

#Save plot
pdf("Figure4/plots/Figure4b_UMAP_condition_donor.pdf", height = 3.2, width = 4.5)
p1
p2
dev.off()


##### FIGURE 4C: UMAP WITH CELL SIGNATURES #####

#transform AUCell results to ranks
auc_ranked <- apply(auc, 2, function(x) rank(-x, ties.method = "average")) #rank so that higher expression leads to lower rank
auc_ranked <- as.data.frame(auc_ranked) #convert back to dataframe

#Save conditions from literature
conditions_Trynka <- c("iTreg", "Th2", "Th1", "Th17", "IFNB")

#combine AUCell results and UMAP data
plot_data_auc_ranked <- cbind(umap_data, auc_ranked) %>%
  rownames_to_column(var = "cell") %>%
  pivot_longer(cols = any_of(conditions_Trynka),
               names_to = "condition",
               values_to = "value_geneset") %>%
  mutate(condition = fct_relevel(condition, conditions_Trynka))

#Save dataframe - source data for this plot
fwrite(plot_data_auc_ranked, "Figure4/source_data/Figure4c_AUCell_scores.tsv", sep = "\t")

#Make a UMAP coloured by AUCell score for the conditions from the Trynka paper
p <- ggplot(plot_data_auc_ranked, aes(x = wnnUMAP_1, y = wnnUMAP_2)) +
  geom_point(aes(colour = value_geneset), alpha = 0.5, size = 0.01) +
  facet_wrap(~condition, scales = "free", ncol = 2) +
  #  facet_wrap(~condition, scales = "free", ncol = 3) +
  theme_classic() +
  scale_color_viridis(direction = -1) +
  xlab("WNN UMAP 1") +
  ylab("WNN UMAP 2") +
  labs(color = "AUCell\nrank")
p <- rasterize(input=p, layers='Point', dpi=300)

#Save plot
pdf("Figure4/plots/Figure4c_UMAP_AUCell_scores.pdf", height = 10, width = 7.5)
p
dev.off()


##### FIGURE 4D: HEATMAP WITH T CELL SUBSET TFS #####

#Keep the most significant markers for each time point (most general)
markers_chromvar_time_filtered <- markers_chromvar_time %>%
  filter(padj < 0.001 & auc > 0.9 & logFC > 0) %>%
  arrange(group, -avgExpr)

#Keep the most significant markers for each cell type per time point
markers_chromvar_condition_filtered <- rbind(markers_chromvar_5d, markers_chromvar_5d4h) %>%
  filter(padj < 0.001 & auc > 0.7 & logFC > 0) %>%
  filter(!feature %in% markers_chromvar_time_filtered$feature) %>%
  mutate(group = factor(group, levels = condition_lvls)) %>%
  arrange(group, -auc, -avgExpr) %>%
  distinct(feature, .keep_all = TRUE)  # Keep the highest auc per feature

#Combine the markers
markers_chromvar_filtered <- bind_rows(markers_chromvar_time_filtered, markers_chromvar_condition_filtered)
markers_chromvar_filtered_features <- markers_chromvar_filtered %>% select(feature) %>% distinct() %>% pull() #Keep only marker names

#Pseudobulk expression per condition 
exp <- AggregateExpression(seur,
                           assays = "RNA",
                           return.seurat = F, #if T the normalisation is performed and stored in seurat obj
                           group.by = "Condition_simple")

exp_df <- exp$RNA %>% 
  as.data.frame %>%
  rownames_to_column(var = "gene")

#Pseudobulk chromVAR deviations per condition 
chromvar_dev <- AverageExpression(seur, 
                                  assays = "chromVAR", 
                                  return.seurat = F, #if T the normalisation is performed and stored in seurat obj
                                  group.by = "Condition_simple")

#Check expression levels for TFs that are markers for restimulation
markers_time_exp <- markers_chromvar_time_filtered %>%
  mutate(gene = gsub("\\.H12INVIVO.*", "", feature)) %>%
  mutate(gene_to_match = case_when(str_detect(gene, "NF2L1") ~ str_replace(gene, "NF2L1", "NRF1"), #change gene names to match TF to gene expression
                                   str_detect(gene, "NF2L2") ~ str_replace(gene, "NF2L2", "ENC1"), 
                                   str_detect(gene, "NFAC") ~ str_replace(gene, "NFAC", "NFATC"),
                                   str_detect(gene, "ZSA") ~ str_replace(gene, "ZSA", "ZSCAN"),
                                   str_detect(gene, "ZSC21") ~ str_replace(gene, "ZSC21", "ZSCAN21"),
                                   str_detect(gene, "ERR1") ~ str_replace(gene, "ERR1", "ESRRA"),
                                   str_detect(gene, "ERR2") ~ str_replace(gene, "ERR2", "ESRRB"),
                                   str_detect(gene, "HXB7") ~ str_replace(gene, "HXB7", "HOXB7"),
                                   str_detect(gene, "ZN554") ~ str_replace(gene, "ZN554", "ZNF554"),
                                   str_detect(gene, "RORG") ~ str_replace(gene, "RORG", "PROX1"),
                                   str_detect(gene, "TF65") ~ "RELA",
                                   .default = gene
  )) %>%
  left_join(exp_df, by = c("gene_to_match" = "gene"))

# Define columns to filter
cols_to_check <- c("IFNb-5d", "IFNb-5d4h", "iTreg-5d", "iTreg-5d4h", 
                   "Th0-5d", "Th0-5d4h", "Th1-5d", "Th1-5d4h", 
                   "Th17-5d", "Th17-5d4h", "Th2-5d", "Th2-5d4h")

#List of time markers with (almost) no expression
remove_markers_time <- markers_time_exp %>%
  filter_at(cols_to_check, all_vars(. <= 10 | is.na(.))) %>%
  pull(unique(feature))

#Check expression levels for TFs that are markers for restimulation
markers_condition_exp <- markers_chromvar_condition_filtered %>%
  mutate(gene = gsub("\\.H12INVIVO.*", "", feature)) %>%
  mutate(gene_to_match = case_when(str_detect(gene, "NF2L1") ~ str_replace(gene, "NF2L1", "NRF1"), #change gene names to match TF to gene expression
                                   str_detect(gene, "NF2L2") ~ str_replace(gene, "NF2L2", "ENC1"), 
                                   str_detect(gene, "NFAC") ~ str_replace(gene, "NFAC", "NFATC"),
                                   str_detect(gene, "ZSA") ~ str_replace(gene, "ZSA", "ZSCAN"),
                                   str_detect(gene, "ZSC21") ~ str_replace(gene, "ZSC21", "ZSCAN21"),
                                   str_detect(gene, "ERR1") ~ str_replace(gene, "ERR1", "ESRRA"),
                                   str_detect(gene, "ERR2") ~ str_replace(gene, "ERR2", "ESRRB"),
                                   str_detect(gene, "HXB7") ~ str_replace(gene, "HXB7", "HOXB7"),
                                   str_detect(gene, "ZN554") ~ str_replace(gene, "ZN554", "ZNF554"),
                                   str_detect(gene, "RORG") ~ str_replace(gene, "RORG", "PROX1"),
                                   str_detect(gene, "TF65") ~ "RELA",
                                   .default = gene
  )) %>%
  left_join(exp_df, by = c("gene_to_match" = "gene"))

#List of time markers with (almost) no expression
remove_markers_condition <- markers_condition_exp %>%
  filter_at(cols_to_check, all_vars(. <= 10 | is.na(.))) %>%
  pull(unique(feature) )

#Make a list of final markers, removing TFs that are completely not expressed
markers_chromvar_filtered_features_expressed <- markers_chromvar_filtered_features[!(markers_chromvar_filtered_features %in% remove_markers_time) & !(markers_chromvar_filtered_features %in% remove_markers_condition)]

# Create a list of unique features per time point
markers_chromvar_time_filtered_expressed <- markers_chromvar_time_filtered %>%
  filter(! feature %in% remove_markers_time)

# Create a list of unique features per condition
markers_chromvar_condition_filtered_expressed <- markers_chromvar_condition_filtered %>%
  filter(! feature %in% remove_markers_condition)
features_per_condition <- split(markers_chromvar_condition_filtered_expressed$feature, markers_chromvar_condition_filtered_expressed$group)
features_per_condition <- lapply(features_per_condition, unique)

#Select deviations for the filtered markers
chromvar_dev_filt <- chromvar_dev$chromVAR[rownames(chromvar_dev$chromVAR) %in% markers_chromvar_filtered_features_expressed,]

#Change order of columns
chromvar_dev_filt <- chromvar_dev_filt[, gsub("_", "-", condition_lvls)]

#function to order the features
order_features <- function(data, feature_list, col_name) {
  ordered_data <- data[feature_list,]
  ordered_data <- ordered_data[order(ordered_data[, col_name], decreasing = TRUE), ]
  return(ordered_data)
}

#Change order of rows
# TIME
chromvar_dev_filt_time <- order_features(chromvar_dev_filt, markers_chromvar_time_filtered_expressed$feature, "Th17-5d4h")

# CELL TYPE AND STIMULATION (5d)
chromvar_dev_filt.th0.5d <- order_features(chromvar_dev_filt, features_per_condition$Th0_5d, "Th0-5d")
chromvar_dev_filt.itreg.5d <- order_features(chromvar_dev_filt, features_per_condition$iTreg_5d, "iTreg-5d")
chromvar_dev_filt.th2.5d <- order_features(chromvar_dev_filt, features_per_condition$Th2_5d, "Th2-5d")
chromvar_dev_filt.th1.5d <- order_features(chromvar_dev_filt, features_per_condition$Th1_5d, "Th1-5d")
chromvar_dev_filt.th17.5d <- order_features(chromvar_dev_filt, features_per_condition$Th17_5d, "Th17-5d")
chromvar_dev_filt.ifnb.5d <- order_features(chromvar_dev_filt, features_per_condition$IFNb_5d, "IFNb-5d")

# CELL TYPE AND STIMULATION (5d4h)
chromvar_dev_filt.th0.5d4h <- order_features(chromvar_dev_filt, features_per_condition$Th0_5d4h, "Th0-5d4h")
chromvar_dev_filt.itreg.5d4h <- order_features(chromvar_dev_filt, features_per_condition$iTreg_5d4h, "iTreg-5d4h")
chromvar_dev_filt.th2.5d4h <- order_features(chromvar_dev_filt, features_per_condition$Th2_5d4h, "Th2-5d4h")
chromvar_dev_filt.th1.5d4h <- order_features(chromvar_dev_filt, features_per_condition$Th1_5d4h, "Th1-5d4h")
chromvar_dev_filt.th17.5d4h <- order_features(chromvar_dev_filt, features_per_condition$Th17_5d4h, "Th17-5d4h")
chromvar_dev_filt.ifnb.5d4h <- order_features(chromvar_dev_filt, features_per_condition$IFNb_5d4h, "IFNb-5d4h")

chromvar_dev_filt_comb <- rbind(chromvar_dev_filt_time,
                                chromvar_dev_filt.th0.5d, chromvar_dev_filt.itreg.5d, chromvar_dev_filt.th2.5d, 
                                chromvar_dev_filt.th1.5d, chromvar_dev_filt.th17.5d, chromvar_dev_filt.ifnb.5d,
                                chromvar_dev_filt.th0.5d4h, chromvar_dev_filt.itreg.5d4h, chromvar_dev_filt.th2.5d4h, 
                                chromvar_dev_filt.th1.5d4h, chromvar_dev_filt.th17.5d4h, chromvar_dev_filt.ifnb.5d4h)

#Make into matrix
markers_mat <- as.matrix(chromvar_dev_filt_comb)

#Save matrix - source data for this plot
write.table(markers_mat, "Figure4/source_data/Figure4d_heatmap.tsv", sep = "\t", row.names = T)

# Define the rows (genes) to label
row_labels <- gsub("\\.H12INVIVO.*", "", rownames(markers_mat))  # Replace last part of TF names
selected_rows <- grepl("^(FOS|JUN|BACH|SMAD|RELB|TF65|NFKB|GATA|STAT|BATF|MAF|IRF|NR4A|NR2|FLI|ETV|ERF)", row_labels) 

#Plot the heatmap
hm <- Heatmap(markers_mat, 
              name = "chromVAR",  # Legend title
              col = colorRamp2(c(min(markers_mat), 0, max(markers_mat)), 
                               c("navy", "white", "red3")),  # Color gradient
              cluster_rows = FALSE,  # Cluster genes (rows)
              cluster_columns = FALSE,  # Cluster conditions (columns)
              show_row_names = TRUE,  # Show gene names
              row_labels = ifelse(selected_rows, row_labels, ""),  # Show only selected labels
              row_names_gp = gpar(fontsize = 5),
              show_column_names = TRUE,  # Show condition names
              use_raster = TRUE,
              row_split = factor(c(rep("time", dim(markers_chromvar_time_filtered_expressed)[1]), 
                                   rep("condition",dim(markers_chromvar_condition_filtered_expressed)[1])),
                                 levels = c("time", "condition")),
              cluster_row_slices = F)

#Save plot
pdf("Figure4/plots/Figure4d_heatmap.pdf", height = 8, width = 3)
hm
dev.off()

