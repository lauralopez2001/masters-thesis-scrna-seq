rm(list = ls(all.names = TRUE)) 
gc() 
################################################################################ Start library
library(Seurat)
library(SeuratObject)
library(ggplot2)
library(dplyr)
################################################################################ End library

################################################################################ Start Show UMAP by cluster

merged_obj = readRDS("/Users/damianzeller/Desktop/Master_Thesis/Data/All_together/all_done_All_together.rds")

setwd("/Users/damianzeller/Desktop/Master_Thesis/Data/Annotation/Annotation_Plots")

cluster_cols_distinct <- c(
  `0`  = "#E41A1C", # red
  `1`  = "#377EB8", # blue
  `2`  = "#FF7F00", # orange
  `3`  = "#984EA3", # purple
  `4`  = "#1F78B4", # dark blue
  `5`  = "#1B9E77", # teal
  `6`  = "#E7298A", # magenta
  `7`  = "#17BECF", # cyan
  `8`  = "#F781BF", # pink
  `9`  = "#6A3D9A", # deep violet
  `10` = "#FB8072", # coral
  `11` = "#6B7280", # slate grey
  `12` = "#9E9E9E", # grey
  `13` = "#B15928", # brown
  `14` = "#4DAF4A", # green
  `15` = "#33A02C", # strong green
  `16` = "#00BFC4", # turquoise
  `17` = "#E6AB02", # mustard
  `18` = "#A65628"  # dark ochre
)

png(filename = "UMAP_clusters.png", width = 8000,height = 6000, units ="px", res = 600 )
DimPlot(merged_obj, reduction = "umap.integrated.cca", group.by = "ident", cols = cluster_cols_distinct,label = TRUE,
        repel = TRUE,
        label.box = TRUE,
        label.size = 3.5,   
        shuffle = TRUE,
        pt.size = 0.35,     
        alpha = 1,
        raster = FALSE  
)
dev.off()
################################################################################ End Show UMAP by cluster


################################################################################ Start Getting markers and contructing first pass labels
setwd("/Users/damianzeller/Desktop/Master_Thesis/Data/Annotation/Markers")

all_markers <- FindAllMarkers(
  merged_obj,
  only.pos = TRUE,
  min.pct = 0.25,
  logfc.threshold = 0.25
)

write.csv(all_markers, "all_markers.csv")

#Get top20 genes per cluster by FC
top20 = all_markers %>% 
  group_by(cluster) %>%
  slice_max(order_by = avg_log2FC, n = 20)

#Check highest p-value
highest_p_adj = max(top20$p_val_adj)


first_pass_lables <- c(
  `0`  = "Immediate-early activated IL7R+ helper T cells",
  `1`  = "CD8 TRM-like cytotoxic",
  `2`  = "GZMK+ EOMES+ effector-memory cytotoxic",
  `3`  = "CCR6+ IL23R+ type-17 helper-like",
  `4`  = "XCL1/XCL2+ IFNG+ activated cytotoxic TRM-like",
  `5`  = "CCR7+ TCF7+ LEF1+ naïve/central-memory-like",
  `6`  = "γδ cytotoxic/resident-like",
  `7`  = "Innate-like γδ / NK-like γδ",
  `8`  = "TCF7+ CCR7+ helper-memory / early-activated CD4-like",
  `9`  = "Canonical Treg",
  `10` = "Activated / effector Treg-like cells",
  `11` = "Cycling / proliferating T",
  `12` = "IgA plasma/B-cell contaminant or doublet-rich",
  `13` = "CXCL13+ PDCD1+ CXCR5+ Tfh-like / exhausted-helper-like",
  `14` = "TNFRSF9+ GZMB+ highly activated cytotoxic T",
  `15` = "NK-like cytotoxic contaminant / NK–γδ ambiguous",
  `16` = "MAIT cells, activated / inflammatory",
  `17` = "interferon-stimulated T",
  `18` = "IgA plasma/B-cell contaminant, possibly plasma–T doublet-enriched"
)

top20$first_pass_celltype <- first_pass_lables[as.character(top20$cluster)]


top20 <- top20 %>% mutate(confidence = case_when(
  cluster == 0 ~ "Medium",
  cluster == 1 ~ "Medium-High",
  cluster == 2 ~ "High",
  cluster == 3 ~ "Medium",
  cluster == 4 ~ "High",
  cluster == 5 ~ "High",
  cluster == 6 ~ "High",
  cluster == 7 ~ "Low-medium",
  cluster == 8 ~ "Medium",
  cluster == 9 ~ "High",
  cluster == 10 ~ "Medium",
  cluster == 11 ~ "Medium",
  cluster == 12 ~ "High",
  cluster == 13 ~ "Medium-High",
  cluster == 14 ~ "High",
  cluster == 15 ~ "Medium",
  cluster == 16 ~ "High",
  cluster == 17 ~ "High",
  cluster == 18 ~ "Medium"
))

write.csv(top20, "top20_makers_FC.csv")
################################################################################ End Getting markers and contructing first pass labels

################################################################################ Start Plot First Pass labels

setwd("/Users/damianzeller/Desktop/Master_Thesis/Data/Annotation/Annotation_Plots")

#Create first_pass_labels metadata column
merged_obj$first_pass_labels <- plyr::mapvalues(
  x = as.character(Idents(merged_obj)),
  from = names(first_pass_lables),
  to = unname(first_pass_lables)
)

#Map colours
cluster_cols_renamed <- setNames(
  cluster_cols_distinct[names(first_pass_lables)],
  first_pass_lables
)


png(filename = "UMAP_first_pass_labels.png", width = 8000,height = 6000, units ="px", res = 600 )
DimPlot(merged_obj, reduction = "umap.integrated.cca", group.by = "first_pass_labels", cols = cluster_cols_renamed,label = TRUE,
        repel = TRUE,
        label.box = TRUE,
        label.size = 3.5,   
        shuffle = TRUE,
        pt.size = 0.35,   
        alpha = 1,
        raster = FALSE  
)
dev.off()
################################################################################ End Plot First Pass labels



################################################################################ Start Initialize panels for Dotplots

panel_memory_helper <- c(
  "CCR7","SELL","S1PR1","KLF2","TCF7","LEF1","MAL","IL7R",
  "CD4","CD28","ICOS","CD40LG","GPR183"
)

panel_immediate_early <- c(
  "FOS","FOSB","JUN","EGR1","NR4A1","DUSP1","NFKBIA","TNF"
)

panel_gd_nk <- c(
  "TRDC","TRGC1","TRGC2","TRDV1","TRGV4",
  "FCGR3A","FGFBP2","KLRF1","TYROBP","FCER1G","GNLY","PRF1","GZMB","GZMH"
)

panel_cytotoxic_trm <- c(
  "CD8A","CD8B","CCL5","ITGAE","ITGA1","ZNF683","HOPX","CTSW",
  "IFNG","FASLG","XCL1","XCL2","TNFRSF9","CRTAM","MIR155HG","GZMB"
)

panel_mait_th17 <- c(
  "TRAV1-2","SLC4A10","ZBTB16","KLRB1","DPP4",
  "CCR6","IL23R","CCL20","RORA","IL7R"
)
################################################################################ End Initialize panels for Dotplots



################################################################################ Start First comparison block:CO, C5, C8
setwd("/Users/damianzeller/Desktop/Master_Thesis/Data/Annotation/Markers")

m_8_vs_5 <- FindMarkers(merged_obj, ident.1 = 8, ident.2 = 5, only.pos = TRUE)
write.csv(m_8_vs_5, "m_8_vs_5.csv")

m_5_vs_8 <- FindMarkers(merged_obj, ident.1 = 5, ident.2 = 8, only.pos = TRUE)
write.csv(m_5_vs_8, "m_5_vs_8.csv")

m_0_vs_8 <- FindMarkers(merged_obj, ident.1 = 0, ident.2 = 8, only.pos = TRUE)
write.csv(m_0_vs_8, "m_0_vs_8.csv")

m_8_vs_0 <- FindMarkers(merged_obj, ident.1 = 8, ident.2 = 0, only.pos = TRUE)
write.csv(m_8_vs_0, "m_8_vs_0.csv")

setwd("/Users/damianzeller/Desktop/Master_Thesis/Data/Annotation/Annotation_Plots/Dotplots")

png(filename = "Dotplot_C5_vs_C8_vs_C0.png", width = 8000,height = 6000, units ="px", res = 600 )
DotPlot(
  merged_obj,
  features = c(panel_memory_helper, panel_immediate_early),
  idents = c(5, 8, 0), scale = FALSE
) + RotatedAxis()
dev.off()

#To confirm C0
png(filename = "DotPlot_C0_vs_neighboring_clusters.png", width = 8000,height = 6000, units ="px", res = 600 )
DotPlot(
  merged_obj,
  features = c("CCL5", "HOPX", "CST7", "ID2", "CD8A", "CD8B", "CTSW", "ITGAE"),
  idents = c(5, 8, 0, 18, 3, 17, 12)
) + RotatedAxis()
dev.off()
################################################################################ End First comparison block:CO, C5, C8



################################################################################ Start Second comparison block:C8, C10, C13, C9, C2
setwd("/Users/damianzeller/Desktop/Master_Thesis/Data/Annotation/Markers")

m_8_vs_13 = FindMarkers(obj_anno, ident.1 = 8, ident.2 = 13, only.pos = TRUE)
write.csv(m_8_vs_13, "m_8_vs_13.csv")

m_13_vs_8 = FindMarkers(obj_anno, ident.1 = 13, ident.2 = 8, only.pos = TRUE)
write.csv(m_13_vs_8, "m_13_vs_8.csv")

m_8_vs_10 = FindMarkers(obj_anno, ident.1 = 8, ident.2 = 10, only.pos = TRUE)
write.csv(m_8_vs_10, "m_8_vs_10.csv")

m_10_vs_8 = FindMarkers(obj_anno, ident.1 = 10, ident.2 = 8, only.pos = TRUE)
write.csv(m_10_vs_8, "m_10_vs_8.csv")

m_10_vs_9 <- FindMarkers(obj_anno, ident.1 = 10, ident.2 = 9, only.pos = TRUE)
write.csv(m_10_vs_9 , "m_10_vs_9 .csv")

m_9_vs_10 <- FindMarkers(obj_anno, ident.1 = 9, ident.2 = 10, only.pos = TRUE)
write.csv(m_9_vs_10, "m_9_vs_10.csv")

m_10_vs_2 <- FindMarkers(obj_anno, ident.1 = 10, ident.2 = 2, only.pos = TRUE)
write.csv(m_10_vs_2 , "m_10_vs_2.csv")

m_2_vs_10 <- FindMarkers(obj_anno, ident.1 = 2, ident.2 = 10, only.pos = TRUE)
write.csv(m_2_vs_10 , "m_2_vs_10.csv")

################################################################################ End Second comparison block:C8, C10, C13, C9, C2


################################################################################ Start 3rd comparison block: C6, C7, C15


m_7_vs_6 <- FindMarkers(obj_anno, ident.1 = 7, ident.2 = 6, only.pos = TRUE)
write.csv(m_7_vs_6, "m_7_vs_6.csv")

m_6_vs_7 <- FindMarkers(obj_anno, ident.1 = 6, ident.2 = 7, only.pos = TRUE)
write.csv(m_6_vs_7, "m_6_vs_7 .csv")

m_15_vs_7 <- FindMarkers(obj_anno, ident.1 = 15, ident.2 = 7, only.pos = TRUE)
write.csv(m_15_vs_7, "m_15_vs_7.csv")

m_7_vs_15 <- FindMarkers(obj_anno, ident.1 = 7, ident.2 = 15, only.pos = TRUE)
write.csv(m_7_vs_15, "m_7_vs_15.csv")

setwd("/Users/damianzeller/Desktop/Master_Thesis/Data/Annotation/Annotation_Plots/Dotplots")

png(filename = "dotplot_c6_vs_c7_vs_c15.png", width = 8000,height = 6000, units ="px", res = 600 )
DotPlot(
  merged_obj,
  features = panel_gd_nk,
  idents = c(6, 7, 15)
) + RotatedAxis()
dev.off()

png(filename = "nFeature_RNA_nCount_RNA_percent_mt_C6_C7_C15.png", width = 8000,height = 6000, units ="px", res = 600 )
VlnPlot(
  merged_obj,
  features = c("nFeature_RNA", "nCount_RNA", "percent.mt"),
  idents = c(6, 7, 15),
  pt.size = 0
)
dev.off()
################################################################################ End 3rd comparison block: C6, C7, C15



################################################################################ Start 4th comparison block: C1, C4, C14
setwd("/Users/damianzeller/Desktop/Master_Thesis/Data/Annotation/Markers")

m_4_vs_1 <- FindMarkers(obj_anno, ident.1 = 4, ident.2 = 1, only.pos = TRUE)
write.csv(m_4_vs_1, "m_4_vs_1.csv")

m_1_vs_4 <- FindMarkers(obj_anno, ident.1 = 1, ident.2 = 4, only.pos = TRUE)
write.csv(m_1_vs_4, "m_1_vs_4.csv")

m_14_vs_4 <- FindMarkers(obj_anno, ident.1 = 14, ident.2 = 4, only.pos = TRUE)
write.csv(m_14_vs_4, "m_14_vs_4.csv")

m_4_vs_14 <- FindMarkers(obj_anno, ident.1 = 4, ident.2 = 14, only.pos = TRUE)
write.csv(m_4_vs_14, "m_4_vs_14.csv")

setwd("/Users/damianzeller/Desktop/Master_Thesis/Data/Annotation/Annotation_Plots/Dotplots")

png(filename = "C1_vs_C4_vs_C14.png", width = 8000,height = 6000, units ="px", res = 600 )
DotPlot(
  merged_obj,
  features = panel_cytotoxic_trm,
  idents = c(1, 4, 14)
) + RotatedAxis()
dev.off()

################################################################################ End 4th comparison block: C1, C4, C14


################################################################################ Start separation C16, C3
setwd("/Users/damianzeller/Desktop/Master_Thesis/Data/Annotation/Markers")

m_16_vs_3 <- FindMarkers(obj_anno, ident.1 = 16, ident.2 = 3, only.pos = TRUE)
write.csv(m_16_vs_3 , "m_16_vs_3 .csv")

m_3_vs_16 <- FindMarkers(obj_anno, ident.1 = 3, ident.2 = 16, only.pos = TRUE)
write.csv(m_3_vs_16, "m_3_vs_16.csv")

setwd("/Users/damianzeller/Desktop/Master_Thesis/Data/Annotation/Annotation_Plots/Dotplots")

png(filename = "C16_vs_C3_not_scaled.png", width = 8000,height = 6000, units ="px", res = 600 )
DotPlot(
  merged_obj,
  features = panel_mait_th17,
  idents = c(3, 16),
  scale = FALSE
) + RotatedAxis()
dev.off()
################################################################################ End separation C16, C3


################################################################################ Start refinement C11
setwd("/Users/damianzeller/Desktop/Master_Thesis/Data/Annotation/Markers")

m_11_vs_9 <- FindMarkers(obj_anno, ident.1 = 11, ident.2 = 9, only.pos = TRUE)
write.csv(m_11_vs_9, "m_11_vs_9 .csv")

m_9_vs_11 <- FindMarkers(obj_anno, ident.1 = 9, ident.2 = 11, only.pos = TRUE)
write.csv(m_9_vs_11, "m_9_vs_11 .csv")

m_11_vs_2 <- FindMarkers(obj_anno, ident.1 = 11, ident.2 = 2, only.pos = TRUE)
write.csv(m_11_vs_2, "m_11_vs_2.csv")

m_2_vs_11 <- FindMarkers(obj_anno, ident.1 = 2, ident.2 = 11, only.pos = TRUE)
write.csv(m_2_vs_11, "m_2_vs_11.csv")

m_5_vs_11 <- FindMarkers(obj_anno, ident.1 = 5, ident.2 = 11, only.pos = TRUE)
write.csv(m_5_vs_11, "m_5_vs_11.csv")

m_11_vs_5 <- FindMarkers(obj_anno, ident.1 = 11, ident.2 = 5, only.pos = TRUE)
write.csv(m_11_vs_5,"m_11_vs_5.csv")

setwd("/Users/damianzeller/Desktop/Master_Thesis/Data/Annotation/Annotation_Plots/Dotplots")

features_c11 <- c(
  "MKI67","TOP2A","BIRC5","TYMS","RRM2",
  "FOXP3","IL2RA","TIGIT",
  "CD8A","CD8B","CCL5","CTSW",
  "CCR7","TCF7","LEF1","IL7R",
  "TRDC","TRGC2",
  "TRAV1-2","ZBTB16"
)

png(filename = "C11.png", width = 8000,height = 6000, units ="px", res = 600 )
DotPlot(merged_obj, features = features_c11, idents = c(11)) + RotatedAxis()
dev.off()
################################################################################ End refinement C11


################################################################################ Start refinement C17

for_17 = c("IFIT1","IFIT3", "RSAD2", "IFI44L", "MX1", "ISG15",
           #lineage markers:
           "CD4", "CCR7", "TCF7",
           "CD8A", "CCL5",
           "FOXP3", "IL2RA",
           "TRDC","TRAV1-2")

png(filename = "C17.png", width = 8000,height = 6000, units ="px", res = 600 )
DotPlot(merged_obj, features = for_17, idents = c(17)) + RotatedAxis()
dev.off()

################################################################################ End refinement C17


################################################################################ Start Plot Final labels
setwd("/Users/damianzeller/Desktop/Master_Thesis/Data/Annotation/Annotation_Plots")

final_labels <- c(
  `0` = "Immediate-early activated T cells",              
  `1` = "Baseline CD8/cytotoxic T cells",                
  `2` = "GZMK+ EOMES+ effector-memory cytotoxic T cells.", 
  `3` = "Th17-like / mucosal type-17 CD4 T cells",            
  '4' = "Activated cytotoxic TRM-like T cells",               
  `5` = "Naive / central-memory-like T cells",                
  `6` = "gammadelta-like / unconventional T cells",           
  `7` = "Innate-like gammadelta T cells",                     
  `8` = "Activated IL7R+ TCF7+ memory/helper T cells",        
  `9` = "Treg",                                    
  `10`= "Activated CD4/helper effector T cells",         
  `11`= "Cycling CD8/cytotoxic T cells",               
  `12`= "Plasma/B-cell contaminant/doublet rich",                         
  `13`= "CXCL13+ PDCD1+ Tfh/Tph-like helper T cells",         
  `14`= "TNFRSF9+ GZMB+ highly activated cytotoxic T cells",  
  `15`= "NK-like cytotoxic lymphocytes",                      
  `16`= "Activated/cytotoxic MAIT cells",                    
  `17`= "IFN-stimulated cytotoxic/CD8-like T cells.",               
  `18`= "Plasma/B-cell contaminant / doublet-prone"     
)

#Create final_labels metadata column
merged_obj$final_labels <- plyr::mapvalues(
  x = as.character(Idents(merged_obj)),
  from = names(final_labels),
  to = unname(final_labels)
)

#Map colours
cluster_cols_renamed <- setNames(
  cluster_cols_distinct[names(final_labels)],
  final_labels
)


png(filename = "UMAP_final_labels.png", width = 10000,height = 6000, units ="px", res = 600 )
DimPlot(merged_obj, reduction = "umap.integrated.cca", group.by = "final_labels", cols = cluster_cols_renamed,label = TRUE,
        repel = TRUE,
        label.box = TRUE,
        label.size = 3.5,   
        shuffle = TRUE,
        pt.size = 0.35,     
        alpha = 1,
        raster = FALSE    
)
dev.off()
################################################################################ End Plot Final labels


################################################################################ Start Additional Plots


#Cluster distribution per disease
cluster_order <- c(
  "Naive / central-memory-like T cells",
  "Activated IL7R+ TCF7+ memory/helper T cells",
  "Activated CD4/helper effector T cells",
  "Th17-like / mucosal type-17 CD4 T cells",
  "CXCL13+ PDCD1+ Tfh/Tph-like helper T cells",
  "Treg",
  
  "Baseline CD8/cytotoxic T cells",
  "GZMK+ EOMES+ effector-memory cytotoxic T cells.",
  "Activated cytotoxic TRM-like T cells",
  "TNFRSF9+ GZMB+ highly activated cytotoxic T cells",
  "Cycling CD8/cytotoxic T cells",
  "IFN-stimulated cytotoxic/CD8-like T cells.",
  "Immediate-early activated T cells",
  
  "Activated/cytotoxic MAIT cells",
  "gammadelta-like / unconventional T cells",
  "Innate-like gammadelta T cells",
  "NK-like cytotoxic lymphocytes",
  
  "Plasma/B-cell contaminant / doublet-prone",
  "Plasma/B-cell contaminant/doublet rich"
)

df <- merged_obj@meta.data %>%
  select(disease, final_labels)

#Plot expects factor
df$disease <- factor(
  df$disease,
  levels = c("Healthy Control", "CPI Control", "CPI Colitis", "UC Non-Inflamed", "UC", "UC Inflamed")
)

df$final_labels <- factor(df$final_labels, levels = cluster_order)

#Get frequencies per cluster for each disease
comp_df <- df %>%
  count(disease, final_labels) %>%
  group_by(disease) %>%
  mutate(freq = n / sum(n)) %>%
  ungroup()


png(filename = "dist_clusters_per_disease.png", width = 8000,height = 6000, units ="px", res = 600 )
ggplot(comp_df, aes(x = disease, y = freq, fill = final_labels)) +
  geom_bar(stat = "identity", width = 0.8, color = NA) +
  scale_y_continuous(labels = scales::percent_format(accuracy = 1)) +
  scale_fill_manual(values = cluster_cols_renamed, drop = FALSE) +
  labs(x = NULL, y = "Percentage of cells", fill = NULL) +
  theme_classic() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    text = element_text(face = "bold"),
    legend.text = element_text(size = 9)
  )
dev.off()


#Feature Plot
overview_panel = c(
  "CD3D","TRAC",
  "CCR7","TCF7","IL7R",
  "FOXP3","IL2RA",
  "CXCL13","PDCD1",
  "CD8A","CCL5","ITGAE","IFNG","XCL1","TNFRSF9","GZMB",
  "TRDC","FCGR3A",
  "TRAV1-2","SLC4A10",
  "CCR6","IL17A",
  "MKI67","IFIT1",
  "JCHAIN","IGHA1","IGKC"
)


png(filename = "FeaturePlots.png", width = 16000,height = 12000, units ="px", res = 600 )
FeaturePlot(
  merged_obj,
  features = overview_panel,
  reduction = "umap.integrated.cca",
  ncol = 5)
dev.off()


#UMAP by disease
disease_cols_distinct <- c(
  "Healthy Control" = "#1B9E77", # green
  "CPI Control"     = "#377EB8", # blue
  "CPI Colitis"     = "#6A3D9A", # purple
  "UC Non-Inflamed" = "#E6AB02", # mustard
  "UC"              = "#FF7F00", # orange
  "UC Inflamed"     = "#E41A1C"  # red
)


png(filename = "UMAP_disease.png", width = 8000,height = 6000, units ="px", res = 600 )
DimPlot(merged_obj, reduction = "umap.integrated.cca", group.by ="disease", cols = disease_cols_distinct,
        repel = TRUE,
        label.box = TRUE,
        label.size = 3.5,   
        shuffle = TRUE,
        pt.size = 0.15,     
        alpha = 1,
        raster = FALSE
)
dev.off()
################################################################################ End Additional Plots
saveRDS(merged_obj, file = "/Users/damianzeller/Desktop/Master_Thesis/Data/Annotation/all_done_annotated.rds")
