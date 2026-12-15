rm(list = ls(all.names = TRUE)) 
gc() 
################################################################################ Start library
library(Seurat)
library(SeuratObject)
library(ggplot2)
library(dplyr)
################################################################################ End library
set.seed(444)



############################################################################### Start load files
folder_path = "/Users/damianzeller/Desktop/Master_Thesis/Data/All_together/Individual_objects"
files <- list.files(path = folder_path, pattern = "\\.rds$", full.names = TRUE)
all_objs = list()

for (file in files) {
  base_name <- tools::file_path_sans_ext(basename(file))
  seu_obj = readRDS(file)
  if (is.list(seu_obj) && length(seu_obj) == 1) seu_obj <- seu_obj[[1]]
  all_objs[[base_name]] <- seu_obj
}
################################################################################ End load files

################################################################################ Start Object merging
#Sanity check of cell barcodes before merging
all_cells <- unlist(lapply(all_objs, colnames), use.names = FALSE)
any(duplicated(all_cells))


merged_obj <- merge(
  x = all_objs[[1]],
  y = all_objs[-1]
)

#Name correction
merged_obj$disease[merged_obj$disease == "CPI colitis"] <- "CPI Colitis"
merged_obj$disease[merged_obj$disease == "CPI no colitis"] <- "CPI Control"
################################################################################ End Object merging



################################################################################ Start Find Variable Features and PCA
merged_obj=NormalizeData(merged_obj,normalization.method = "LogNormalize",scale.factor = 10000)
merged_obj=FindVariableFeatures(merged_obj,selection.method = "vst",nfeatures = 2000)

merged_obj = ScaleData(merged_obj)
merged_obj = RunPCA(merged_obj)
################################################################################ End Find Variable Features and PCA



################################################################################ Start integration
merged_obj <- IntegrateLayers(object = merged_obj,
                              method = CCAIntegration,
                              orig.reduction = "pca", 
                              new.reduction = "integrated.cca",
                              verbose = FALSE)

merged_obj[["RNA"]] <- JoinLayers(merged_obj[["RNA"]])
saveRDS(merged_obj, file = "/Users/damianzeller/Desktop/Master_Thesis/Data/All_together/after_integration_merged_layers.rds")
################################################################################ End integration



################################################################################ Start UMAP before integration
merged_obj <- FindNeighbors(merged_obj, reduction = "pca", dims = 1:30, graph.name = c("nn.unintegrated","snn.unintegrated"))

merged_obj <- FindClusters(merged_obj, graph.name = "snn.unintegrated",
                           resolution = 0.6, cluster.name = "clusters_unintegrated")


merged_obj <- RunUMAP(merged_obj, reduction = "pca", dims = 1:30, reduction.name = "umap.unintegrated")

setwd("/Users/damianzeller/Desktop/Master_Thesis/Data/All_together/Plots_Integration")

#To quickly switch between comparisons
Idents(merged_obj) <- "clusters_unintegrated"
levs <- levels(merged_obj)
levels(merged_obj) <- as.character(sort(as.numeric(levs)))


png(filename = "UMAP_before_integration_disease.png", width = 8000,height = 6000, units ="px", res = 600 )
DimPlot(merged_obj, reduction = "umap.unintegrated", group.by ="disease", shuffle = TRUE)
dev.off()

png(filename = "UMAP_before_integration_batch.png", width = 24000,height = 18000, units ="px", res = 600 )
DimPlot(merged_obj, reduction = "umap.unintegrated", group.by = "orig.ident", shuffle = TRUE)
dev.off()

png(filename = "UMAP_before_integration_clusters_res_0.6.png", width = 8000,height = 6000, units ="px", res = 600 )
DimPlot(merged_obj, reduction = "umap.unintegrated",group.by = "ident",shuffle = TRUE, label = TRUE)
dev.off()

png(filename = "UMAP_before_integration_Dataset.png", width = 8000,height = 6000, units ="px", res = 600 )
DimPlot(merged_obj, reduction = "umap.unintegrated",group.by = "Dataset",shuffle = TRUE)
dev.off()
################################################################################ End UMAP before integration


################################################################################ Start UMAP after integration
merged_obj <- FindNeighbors(merged_obj, reduction = "integrated.cca", dims = 1:30, graph.name = c("nn.integrated.cca","snn.integrated.cca"))
merged_obj <- FindClusters(merged_obj, graph.name = "snn.integrated.cca",
                           resolution = 0.6, cluster.name = "clusters_snn.integrated.cca")

merged_obj <- RunUMAP(merged_obj, reduction = "integrated.cca", dims = 1:30, reduction.name = "umap.integrated.cca")

#To quickly switch between comparisons
Idents(merged_obj) <- "clusters_snn.integrated.cca"
levs <- levels(merged_obj)
levels(merged_obj) <- as.character(sort(as.numeric(levs)))


png(filename = "UMAP_after_integration_disease.png", width = 8000,height = 6000, units ="px", res = 600 )
DimPlot(merged_obj, reduction = "umap.integrated.cca", group.by ="disease", shuffle = TRUE)
dev.off()


png(filename = "UMAP_after_integration_disease.png", width = 8000,height = 6000, units ="px", res = 600 )
DimPlot(merged_obj, reduction = "umap.integrated.cca", group.by ="disease", shuffle = TRUE)
dev.off()

png(filename = "UMAP_after_integration_batch.png", width = 24000,height = 18000, units ="px", res = 600)
DimPlot(merged_obj, reduction = "umap.integrated.cca", group.by = "orig.ident", shuffle = TRUE)
dev.off()

png(filename = "UMAP_after_integration_Dataset.png", width = 8000,height = 6000, units ="px", res = 600 )
DimPlot(merged_obj, reduction = "umap.integrated.cca",group.by = "Dataset", shuffle = TRUE)
dev.off()

png(filename = "UMAP_after_integration_clusters_res_0.6.png", width = 8000,height = 6000, units ="px", res = 600 )
DimPlot(merged_obj, reduction = "umap.integrated.cca",group.by = "ident", shuffle = TRUE, label = TRUE)
dev.off()
################################################################################ End UMAP after integration

saveRDS(merged_obj, file = "/Users/damianzeller/Desktop/Master_Thesis/Data/All_together/all_done_All_together.rds")






















