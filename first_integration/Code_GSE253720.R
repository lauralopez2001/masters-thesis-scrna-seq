rm(list = ls(all.names = TRUE)) 
gc() 
################################################################################ Start library
library(Seurat)
library(SeuratObject)
library(zellkonverter)
library(SingleCellExperiment)
library(ggplot2)
library(dplyr)
################################################################################ End library
set.seed(444)


################################################################################ Create Seurat object from .h5ad file
# Read the h5ad into a SingleCellExperiment object
sce <- readH5AD("/Users/damianzeller/Desktop/Master_Thesis/Data/Part4/GSE253720_Biopsy_RNA_Final.h5ad")

# Count Matrix
cts <- assay(sce, "counts") 

#Extract metadata
meta <- as.data.frame(colData(sce))

######## All metadata has type factor, we change it
#Integer columns
integer_cols <- c("nCount_ADT","nCount_RNA","nCount_SCT", 
                  "nFeature_ADT", "nFeature_RNA", "nFeature_SCT", 
                  "TCR_counts")
integer_cols <- intersect(integer_cols, names(meta))
meta[integer_cols] <- lapply(meta[integer_cols], function(x) as.integer(as.character(x)))

# Numeric columns
numeric_cols <- c("percent.mt","percent.ribo",
                  "G2M.Score","S.Score","TCR_log_counts")

numeric_cols <- intersect(numeric_cols, names(meta))
meta[numeric_cols] <- lapply(meta[numeric_cols], function(x) as.numeric(as.character(x)))

# Character columns
character_cols <- c("CoLabs_patient","cancer","disease",
                    "1X220414.JH.COARSE","X220414.JH.FINE", "cpi","cpi_sup", 
                    "LIBRARY", "Phase","SAMPLE.by.SNPs", "suppression",
                    "TCR.cdr3s_aa", "TCR.clonotype_id", "TCR_duplicates")
character_cols <- intersect(character_cols, names(meta))
meta[character_cols] <- lapply(meta[character_cols], function(x) as.character(x))

#Create Seurat Object
seurat_all <- CreateSeuratObject(counts = cts, meta.data = meta, assay = "RNA")
saveRDS(seurat_all, file = "/Users/damianzeller/Desktop/Master_Thesis/Data/Part4/seurat_obj_all_all_cells.rds")
################################################################################ End Create Seurat object from .h5ad file


################################################################################ Start create and save individual file for each donor
setwd("/Users/damianzeller/Desktop/Master_Thesis/Data/Part4")
dir.create("Donor_Counts_Matrices", showWarnings = FALSE)

# Get unique donor/disease combinations
donor_info <- unique(seurat_all@meta.data[, c("CoLabs_patient", "disease")])
donor_info <- donor_info[order(as.integer(sub("^HS", "", donor_info$CoLabs_patient))), ]

# Pull counts
counts_all = seurat_all[["RNA"]]$counts

#Loop over each unique donor/disease combination
for (i in 1:nrow(donor_info)) {
  donor_id   <- donor_info$CoLabs_patient[i]
  donor_type <- donor_info$disease[i]
  
  object_name <- paste0(donor_id, "_", donor_type)
  
  #Get cells per patient
  donor_cells <- rownames(
    seurat_all@meta.data[seurat_all@meta.data$CoLabs_patient == donor_id, , drop = FALSE]
  )
  
  donor_counts <- counts_all[, donor_cells, drop = FALSE]
  assign(object_name, donor_counts)
  
  saveRDS(donor_counts, file = file.path("Donor_Counts_Matrices", paste0(object_name, ".rds")))
}
################################################################################ End create and save individual file for each donor

setwd("/Users/damianzeller/Desktop/Master_Thesis/Data/Part4/QC_Plots")

################################################################################ Start Jun_HS1

CountMatrix <- readRDS("/Users/damianzeller/Desktop/Master_Thesis/Data/Part4/Donor_Counts_Matrices/HS1_HC.rds")


Jun_srobj_1 <- CreateSeuratObject(counts = CountMatrix, project = "Jun_HS1", min.cells = 3, min.features = 200)
Jun_srobj_1[["MTpercent"]] <- PercentageFeatureSet(Jun_srobj_1, pattern = "^MT-")


png(filename = "Jun_HS1_1.png", width = 10000, height = 4000, units = "px", res = 600)
ggplot(data = Jun_srobj_1@meta.data, aes(x = nCount_RNA, y = MTpercent)) +
  geom_point(size = 2, color = 'blue') +
  labs(x = 'nCount_RNA', y = 'Percent Mito') +
  scale_x_log10() +
  geom_hline(yintercept = 15, color = 'red') +
  geom_vline(xintercept = 1000, color = 'red') +
  geom_vline(xintercept = 30000, color = 'red')
dev.off()

png(filename = "Jun_HS1_2.png", width = 10000, height = 4000, units = "px", res = 600)
ggplot(data = Jun_srobj_1@meta.data, aes(x = nFeature_RNA, y = MTpercent)) +
  geom_point(size = 2, color = 'blue') +
  labs(x = 'nFeature_RNA', y = 'Percent Mito') +
  scale_x_log10() +
  geom_hline(yintercept = 15, color = 'red') +
  geom_vline(xintercept = 600, color = 'red') +
  geom_vline(xintercept = 3000, color = 'red')
dev.off()


Jun_srobj_1 <- subset(Jun_srobj_1, subset = nFeature_RNA > 600 & nFeature_RNA < 3000 & MTpercent < 15 & nCount_RNA > 1000 & nCount_RNA < 30000)
################################################################################ End Jun_HS1



################################################################################ Start Jun_HS2
CountMatrix <- readRDS("/Users/damianzeller/Desktop/Master_Thesis/Data/Part4/Donor_Counts_Matrices/HS2_HC.rds") 


Jun_srobj_2 <- CreateSeuratObject(counts = CountMatrix, project = "Jun_HS2", min.cells = 3, min.features = 200)
Jun_srobj_2[["MTpercent"]] <- PercentageFeatureSet(Jun_srobj_2, pattern = "^MT-")


png(filename = "Jun_HS2_1.png", width = 10000, height = 4000, units = "px", res = 600)
ggplot(data = Jun_srobj_2@meta.data, aes(x = nCount_RNA, y = MTpercent)) +
  geom_point(size = 2, color = 'blue') +
  labs(x = 'nCount_RNA', y = 'Percent Mito') +
  scale_x_log10() +
  geom_hline(yintercept = 18, color = 'red') +
  geom_vline(xintercept = 1000, color = 'red') +
  geom_vline(xintercept = 30000, color = 'red')
dev.off()

png(filename = "Jun_HS2_2.png", width = 10000, height = 4000, units = "px", res = 600)
ggplot(data = Jun_srobj_2@meta.data, aes(x = nFeature_RNA, y = MTpercent)) +
  geom_point(size = 2, color = 'blue') +
  labs(x = 'nFeature_RNA', y = 'Percent Mito') +
  scale_x_log10() +
  geom_hline(yintercept = 18, color = 'red') +
  geom_vline(xintercept = 600, color = 'red') +
  geom_vline(xintercept = 3000, color = 'red')
dev.off()


Jun_srobj_2 <- subset(Jun_srobj_2, subset = nFeature_RNA > 600 & nFeature_RNA < 3000 & MTpercent < 18 & nCount_RNA > 1000 & nCount_RNA < 30000)
################################################################################ End Jun_HS2



################################################################################ Start Jun_HS3
CountMatrix <- readRDS("/Users/damianzeller/Desktop/Master_Thesis/Data/Part4/Donor_Counts_Matrices/HS3_HC.rds")  


Jun_srobj_3 <- CreateSeuratObject(counts = CountMatrix, project = "Jun_HS3", min.cells = 3, min.features = 200)
Jun_srobj_3[["MTpercent"]] <- PercentageFeatureSet(Jun_srobj_3, pattern = "^MT-")

png(filename = "Jun_HS3_1.png", width = 10000, height = 4000, units = "px", res = 600)
ggplot(data = Jun_srobj_3@meta.data, aes(x = nCount_RNA, y = MTpercent)) +
  geom_point(size = 2, color = 'blue') +
  labs(x = 'nCount_RNA', y = 'Percent Mito') +
  scale_x_log10() +
  geom_hline(yintercept = 18, color = 'red') +
  geom_vline(xintercept = 1200, color = 'red') +
  geom_vline(xintercept = 30000, color = 'red')
dev.off()

png(filename = "Jun_HS3_2.png", width = 10000, height = 4000, units = "px", res = 600)
ggplot(data = Jun_srobj_3@meta.data, aes(x = nFeature_RNA, y = MTpercent)) +
  geom_point(size = 2, color = 'blue') +
  labs(x = 'nFeature_RNA', y = 'Percent Mito') +
  scale_x_log10() +
  geom_hline(yintercept = 18, color = 'red') +
  geom_vline(xintercept = 700, color = 'red') +
  geom_vline(xintercept = 3000, color = 'red')
dev.off()


Jun_srobj_3 <- subset(Jun_srobj_3, subset = nFeature_RNA > 700 & nFeature_RNA < 3000 & MTpercent < 18 & nCount_RNA > 1200 & nCount_RNA < 30000)
################################################################################ End Jun_HS3


################################################################################ Start Jun_HS4
CountMatrix <- readRDS("/Users/damianzeller/Desktop/Master_Thesis/Data/Part4/Donor_Counts_Matrices/HS4_UC.rds")  


Jun_srobj_4 <- CreateSeuratObject(counts = CountMatrix, project = "Jun_HS4", min.cells = 3, min.features = 200)
Jun_srobj_4[["MTpercent"]] <- PercentageFeatureSet(Jun_srobj_4, pattern = "^MT-")


png(filename = "Jun_HS4_1.png", width = 10000, height = 4000, units = "px", res = 600)
ggplot(data = Jun_srobj_4@meta.data, aes(x = nCount_RNA, y = MTpercent)) +
  geom_point(size = 2, color = 'blue') +
  labs(x = 'nCount_RNA', y = 'Percent Mito') +
  scale_x_log10() +
  geom_hline(yintercept = 15, color = 'red') +
  geom_vline(xintercept = 1200, color = 'red') +
  geom_vline(xintercept = 30000, color = 'red')
dev.off()

png(filename = "Jun_HS4_2.png", width = 10000, height = 4000, units = "px", res = 600)
ggplot(data = Jun_srobj_4@meta.data, aes(x = nFeature_RNA, y = MTpercent)) +
  geom_point(size = 2, color = 'blue') +
  labs(x = 'nFeature_RNA', y = 'Percent Mito') +
  scale_x_log10() +
  geom_hline(yintercept = 15, color = 'red') +
  geom_vline(xintercept = 700, color = 'red') +
  geom_vline(xintercept = 3000, color = 'red')
dev.off()


Jun_srobj_4 <- subset(Jun_srobj_4, subset = nFeature_RNA > 700 & nFeature_RNA < 3000 & MTpercent < 15 & nCount_RNA > 1200 & nCount_RNA < 30000)
################################################################################ End Jun_HS4


################################################################################ Start Jun_HS5
CountMatrix <- readRDS("/Users/damianzeller/Desktop/Master_Thesis/Data/Part4/Donor_Counts_Matrices/HS5_UC.rds")  


Jun_srobj_5 <- CreateSeuratObject(counts = CountMatrix, project = "Jun_HS5", min.cells = 3, min.features = 200)
Jun_srobj_5[["MTpercent"]] <- PercentageFeatureSet(Jun_srobj_5, pattern = "^MT-")

png(filename = "Jun_HS5_1.png", width = 10000, height = 4000, units = "px", res = 600)
ggplot(data = Jun_srobj_5@meta.data, aes(x = nCount_RNA, y = MTpercent)) +
  geom_point(size = 2, color = 'blue') +
  labs(x = 'nCount_RNA', y = 'Percent Mito') +
  scale_x_log10() +
  geom_hline(yintercept = 18, color = 'red') + 
  geom_vline(xintercept = 1000, color = 'red') +
  geom_vline(xintercept = 7900, color = 'red')
dev.off()

png(filename = "Jun_HS5_2.png", width = 10000, height = 4000, units = "px", res = 600)
ggplot(data = Jun_srobj_5@meta.data, aes(x = nFeature_RNA, y = MTpercent)) +
  geom_point(size = 2, color = 'blue') +
  labs(x = 'nFeature_RNA', y = 'Percent Mito') +
  scale_x_log10() +
  geom_hline(yintercept = 18, color = 'red') + 
  geom_vline(xintercept = 700, color = 'red') +
  geom_vline(xintercept = 2500, color = 'red')
dev.off()


Jun_srobj_5 <- subset(Jun_srobj_5, subset = nFeature_RNA > 700 & nFeature_RNA < 2500 & MTpercent < 18 & nCount_RNA > 1000 & nCount_RNA < 7900)
################################################################################ End Jun_HS5



################################################################################ Start Jun_HS7
CountMatrix <- readRDS("/Users/damianzeller/Desktop/Master_Thesis/Data/Part4/Donor_Counts_Matrices/HS7_CPI_colitis.rds") 


Jun_srobj_7 <- CreateSeuratObject(counts = CountMatrix, project = "Jun_HS7", min.cells = 3, min.features = 200)
Jun_srobj_7[["MTpercent"]] <- PercentageFeatureSet(Jun_srobj_7, pattern = "^MT-")


png(filename = "Jun_HS7_1.png", width = 10000, height = 4000, units = "px", res = 600)
ggplot(data = Jun_srobj_7@meta.data, aes(x = nCount_RNA, y = MTpercent)) +
  geom_point(size = 2, color = 'blue') +
  labs(x = 'nCount_RNA', y = 'Percent Mito') +
  scale_x_log10() +
  geom_hline(yintercept = 20, color = 'red') + 
  geom_vline(xintercept = 1000, color = 'red') +
  geom_vline(xintercept = 10000, color = 'red')
dev.off()

png(filename = "Jun_HS7_2.png", width = 10000, height = 4000, units = "px", res = 600)
ggplot(data = Jun_srobj_7@meta.data, aes(x = nFeature_RNA, y = MTpercent)) +
  geom_point(size = 2, color = 'blue') +
  labs(x = 'nFeature_RNA', y = 'Percent Mito') +
  scale_x_log10() +
  geom_hline(yintercept = 20, color = 'red') + 
  geom_vline(xintercept = 700, color = 'red') +
  geom_vline(xintercept = 3000, color = 'red')
dev.off()


Jun_srobj_7 <- subset(Jun_srobj_7, subset = nFeature_RNA > 700 & nFeature_RNA < 3000 & MTpercent < 20 & nCount_RNA > 1000 & nCount_RNA < 10000)
################################################################################ End Jun_HS7



################################################################################ Start Jun_HS8
CountMatrix <- readRDS("/Users/damianzeller/Desktop/Master_Thesis/Data/Part4/Donor_Counts_Matrices/HS8_CPI_colitis.rds")   


Jun_srobj_8 <- CreateSeuratObject(counts = CountMatrix, project = "Jun_HS8", min.cells = 3, min.features = 200)
Jun_srobj_8[["MTpercent"]] <- PercentageFeatureSet(Jun_srobj_8, pattern = "^MT-")


png(filename = "Jun_HS8_1.png", width = 10000, height = 4000, units = "px", res = 600)
ggplot(data = Jun_srobj_8@meta.data, aes(x = nCount_RNA, y = MTpercent)) +
  geom_point(size = 2, color = 'blue') +
  labs(x = 'nCount_RNA', y = 'Percent Mito') +
  scale_x_log10() +
  geom_hline(yintercept = 17, color = 'red') + 
  geom_vline(xintercept = 1200, color = 'red') +
  geom_vline(xintercept = 35000, color = 'red')
dev.off()

png(filename = "Jun_HS8_2.png", width = 10000, height = 4000, units = "px", res = 600)
ggplot(data = Jun_srobj_8@meta.data, aes(x = nFeature_RNA, y = MTpercent)) +
  geom_point(size = 2, color = 'blue') +
  labs(x = 'nFeature_RNA', y = 'Percent Mito') +
  scale_x_log10() +
  geom_hline(yintercept = 17, color = 'red') + 
  geom_vline(xintercept = 700, color = 'red') +
  geom_vline(xintercept = 3300, color = 'red')
dev.off()


Jun_srobj_8 <- subset(Jun_srobj_8, subset = nFeature_RNA > 700 & nFeature_RNA < 3300 & MTpercent < 17 & nCount_RNA > 1200 & nCount_RNA < 35000)
################################################################################ End Jun_HS8



################################################################################ Start Jun_HS9
CountMatrix <- readRDS("/Users/damianzeller/Desktop/Master_Thesis/Data/Part4/Donor_Counts_Matrices/HS9_CPI_colitis.rds")   


Jun_srobj_9 <- CreateSeuratObject(counts = CountMatrix, project = "Jun_HS9", min.cells = 3, min.features = 200)
Jun_srobj_9[["MTpercent"]] <- PercentageFeatureSet(Jun_srobj_9, pattern = "^MT-")


png(filename = "Jun_HS9_1.png", width = 10000, height = 4000, units = "px", res = 600)
ggplot(data = Jun_srobj_9@meta.data, aes(x = nCount_RNA, y = MTpercent)) +
  geom_point(size = 2, color = 'blue') +
  labs(x = 'nCount_RNA', y = 'Percent Mito') +
  scale_x_log10() +
  geom_hline(yintercept = 18, color = 'red') + 
  geom_vline(xintercept = 1200, color = 'red') +
  geom_vline(xintercept = 14000, color = 'red')
dev.off()

png(filename = "Jun_HS9_2.png", width = 10000, height = 4000, units = "px", res = 600)
ggplot(data = Jun_srobj_9@meta.data, aes(x = nFeature_RNA, y = MTpercent)) +
  geom_point(size = 2, color = 'blue') +
  labs(x = 'nFeature_RNA', y = 'Percent Mito') +
  scale_x_log10() +
  geom_hline(yintercept = 18, color = 'red') + 
  geom_vline(xintercept = 650, color = 'red') +
  geom_vline(xintercept = 3700, color = 'red')
dev.off()


Jun_srobj_9 <- subset(Jun_srobj_9, subset = nFeature_RNA > 650 & nFeature_RNA < 3700 & MTpercent < 18 & nCount_RNA > 1200 & nCount_RNA < 14000)
################################################################################ Jun_HS9


################################################################################ Start Jun_HS10
CountMatrix <- readRDS("/Users/damianzeller/Desktop/Master_Thesis/Data/Part4/Donor_Counts_Matrices/HS10_CPI_colitis.rds")   


Jun_srobj_10 <- CreateSeuratObject(counts = CountMatrix, project = "Jun_HS10", min.cells = 3, min.features = 200)
Jun_srobj_10[["MTpercent"]] <- PercentageFeatureSet(Jun_srobj_10, pattern = "^MT-")


png(filename = "Jun_HS10_1.png", width = 10000, height = 4000, units = "px", res = 600)
ggplot(data = Jun_srobj_10@meta.data, aes(x = nCount_RNA, y = MTpercent)) +
  geom_point(size = 2, color = 'blue') +
  labs(x = 'nCount_RNA', y = 'Percent Mito') +
  scale_x_log10() +
  geom_hline(yintercept = 18, color = 'red') + 
  geom_vline(xintercept = 1400, color = 'red') +
  geom_vline(xintercept = 15000, color = 'red')
dev.off()

png(filename = "Jun_HS10_2.png", width = 10000, height = 4000, units = "px", res = 600)
ggplot(data = Jun_srobj_10@meta.data, aes(x = nFeature_RNA, y = MTpercent)) +
  geom_point(size = 2, color = 'blue') +
  labs(x = 'nFeature_RNA', y = 'Percent Mito') +
  scale_x_log10() +
  geom_hline(yintercept = 18, color = 'red') + 
  geom_vline(xintercept = 600, color = 'red') +
  geom_vline(xintercept = 3000, color = 'red')
dev.off()


Jun_srobj_10 <- subset(Jun_srobj_10, subset = nFeature_RNA > 600 & nFeature_RNA < 3000 & MTpercent < 18 & nCount_RNA > 1400 & nCount_RNA < 15000)
################################################################################ End Jun_HS10



################################################################################ Start Jun_HS11
CountMatrix <- readRDS("/Users/damianzeller/Desktop/Master_Thesis/Data/Part4/Donor_Counts_Matrices/HS11_CPI_colitis.rds")   


Jun_srobj_11 <- CreateSeuratObject(counts = CountMatrix, project = "Jun_HS11", min.cells = 3, min.features = 200)
Jun_srobj_11[["MTpercent"]] <- PercentageFeatureSet(Jun_srobj_11, pattern = "^MT-")


png(filename = "Jun_HS11_1.png", width = 10000, height = 4000, units = "px", res = 600)
ggplot(data = Jun_srobj_11@meta.data, aes(x = nCount_RNA, y = MTpercent)) +
  geom_point(size = 2, color = 'blue') +
  labs(x = 'nCount_RNA', y = 'Percent Mito') +
  scale_x_log10() +
  geom_hline(yintercept = 20, color = 'red') + 
  geom_vline(xintercept = 1000, color = 'red') +
  geom_vline(xintercept = 18000, color = 'red')
dev.off()

png(filename = "Jun_HS11_2.png", width = 10000, height = 4000, units = "px", res = 600)
ggplot(data = Jun_srobj_11@meta.data, aes(x = nFeature_RNA, y = MTpercent)) +
  geom_point(size = 2, color = 'blue') +
  labs(x = 'nFeature_RNA', y = 'Percent Mito') +
  scale_x_log10() +
  geom_hline(yintercept = 20, color = 'red') + 
  geom_vline(xintercept = 600, color = 'red') +
  geom_vline(xintercept = 3200, color = 'red')
dev.off()


Jun_srobj_11 <- subset(Jun_srobj_11, subset = nFeature_RNA > 600 & nFeature_RNA < 3200 & MTpercent < 20 & nCount_RNA > 1000 & nCount_RNA < 18000)
################################################################################ End Jun_HS11



################################################################################ Start Jun_HS12
CountMatrix <- readRDS("/Users/damianzeller/Desktop/Master_Thesis/Data/Part4/Donor_Counts_Matrices/HS12_CPI_colitis.rds")   


Jun_srobj_12 <- CreateSeuratObject(counts = CountMatrix, project = "Jun_HS12", min.cells = 3, min.features = 200)
Jun_srobj_12[["MTpercent"]] <- PercentageFeatureSet(Jun_srobj_12, pattern = "^MT-")


png(filename = "Jun_HS12_1.png", width = 10000, height = 4000, units = "px", res = 600)
ggplot(data = Jun_srobj_12@meta.data, aes(x = nCount_RNA, y = MTpercent)) +
  geom_point(size = 2, color = 'blue') +
  labs(x = 'nCount_RNA', y = 'Percent Mito') +
  scale_x_log10() +
  geom_hline(yintercept = 18, color = 'red') + 
  geom_vline(xintercept = 1000, color = 'red') +
  geom_vline(xintercept = 10000, color = 'red')
dev.off()

png(filename = "Jun_HS12_2.png", width = 10000, height = 4000, units = "px", res = 600)
ggplot(data = Jun_srobj_12@meta.data, aes(x = nFeature_RNA, y = MTpercent)) +
  geom_point(size = 2, color = 'blue') +
  labs(x = 'nFeature_RNA', y = 'Percent Mito') +
  scale_x_log10() +
  geom_hline(yintercept = 18, color = 'red') + 
  geom_vline(xintercept = 700, color = 'red') +
  geom_vline(xintercept = 3000, color = 'red')
dev.off()


Jun_srobj_12 <- subset(Jun_srobj_12, subset = nFeature_RNA > 700 & nFeature_RNA < 3000 & MTpercent < 18 & nCount_RNA > 1000 & nCount_RNA < 10000)
################################################################################ End Jun_HS12



################################################################################ Start Jun_HS13
CountMatrix <- readRDS("/Users/damianzeller/Desktop/Master_Thesis/Data/Part4/Donor_Counts_Matrices/HS13_CPI_colitis.rds")  


Jun_srobj_13 <- CreateSeuratObject(counts = CountMatrix, project = "Jun_HS13", min.cells = 3, min.features = 200)
Jun_srobj_13[["MTpercent"]] <- PercentageFeatureSet(Jun_srobj_13, pattern = "^MT-")


png(filename = "Jun_HS13_1.png", width = 10000, height = 4000, units = "px", res = 600)
ggplot(data = Jun_srobj_13@meta.data, aes(x = nCount_RNA, y = MTpercent)) +
  geom_point(size = 2, color = 'blue') +
  labs(x = 'nCount_RNA', y = 'Percent Mito') +
  scale_x_log10() +
  geom_hline(yintercept = 20, color = 'red') + 
  geom_vline(xintercept = 1000, color = 'red') +
  geom_vline(xintercept = 17000, color = 'red')
dev.off()

png(filename = "Jun_HS13_2.png", width = 10000, height = 4000, units = "px", res = 600)
ggplot(data = Jun_srobj_13@meta.data, aes(x = nFeature_RNA, y = MTpercent)) +
  geom_point(size = 2, color = 'blue') +
  labs(x = 'nFeature_RNA', y = 'Percent Mito') +
  scale_x_log10() +
  geom_hline(yintercept = 20, color = 'red') + 
  geom_vline(xintercept = 600, color = 'red') +
  geom_vline(xintercept = 3200, color = 'red')
dev.off()


Jun_srobj_13 <- subset(Jun_srobj_13, subset = nFeature_RNA > 600 & nFeature_RNA < 3200 & MTpercent < 20 & nCount_RNA > 1000 & nCount_RNA < 17000)
################################################################################ End Jun_HS13



################################################################################ Start Jun_HS14
CountMatrix <- readRDS("/Users/damianzeller/Desktop/Master_Thesis/Data/Part4/Donor_Counts_Matrices/HS14_CPI_colitis.rds")  


Jun_srobj_14 <- CreateSeuratObject(counts = CountMatrix, project = "Jun_HS14", min.cells = 3, min.features = 200)
Jun_srobj_14[["MTpercent"]] <- PercentageFeatureSet(Jun_srobj_14, pattern = "^MT-")


png(filename = "Jun_HS14_1.png", width = 10000, height = 4000, units = "px", res = 600)
ggplot(data = Jun_srobj_14@meta.data, aes(x = nCount_RNA, y = MTpercent)) +
  geom_point(size = 2, color = 'blue') +
  labs(x = 'nCount_RNA', y = 'Percent Mito') +
  scale_x_log10() +
  geom_hline(yintercept = 17, color = 'red') + 
  geom_vline(xintercept = 1100, color = 'red') +
  geom_vline(xintercept = 42000, color = 'red')
dev.off()

png(filename = "Jun_HS14_2.png", width = 10000, height = 4000, units = "px", res = 600)
ggplot(data = Jun_srobj_14@meta.data, aes(x = nFeature_RNA, y = MTpercent)) +
  geom_point(size = 2, color = 'blue') +
  labs(x = 'nFeature_RNA', y = 'Percent Mito') +
  scale_x_log10() +
  geom_hline(yintercept = 17, color = 'red') + 
  geom_vline(xintercept = 700, color = 'red') +
  geom_vline(xintercept = 8000, color = 'red')
dev.off()


Jun_srobj_14 <- subset(Jun_srobj_14, subset = nFeature_RNA > 700 & nFeature_RNA < 8000 & MTpercent < 17 & nCount_RNA > 1100 & nCount_RNA < 42000)
################################################################################ End Jun_HS14



################################################################################ Start Jun_HS15
CountMatrix <- readRDS("/Users/damianzeller/Desktop/Master_Thesis/Data/Part4/Donor_Counts_Matrices/HS15_CPI_colitis.rds")   


Jun_srobj_15 <- CreateSeuratObject(counts = CountMatrix, project = "Jun_HS15", min.cells = 3, min.features = 200)
Jun_srobj_15[["MTpercent"]] <- PercentageFeatureSet(Jun_srobj_15, pattern = "^MT-")


png(filename = "Jun_HS15_1.png", width = 10000, height = 4000, units = "px", res = 600)
ggplot(data = Jun_srobj_15@meta.data, aes(x = nCount_RNA, y = MTpercent)) +
  geom_point(size = 2, color = 'blue') +
  labs(x = 'nCount_RNA', y = 'Percent Mito') +
  scale_x_log10() +
  geom_hline(yintercept = 16, color = 'red') + 
  geom_vline(xintercept = 1000, color = 'red') +
  geom_vline(xintercept = 40000, color = 'red')
dev.off()

png(filename = "Jun_HS15_2.png", width = 10000, height = 4000, units = "px", res = 600)
ggplot(data = Jun_srobj_15@meta.data, aes(x = nFeature_RNA, y = MTpercent)) +
  geom_point(size = 2, color = 'blue') +
  labs(x = 'nFeature_RNA', y = 'Percent Mito') +
  scale_x_log10() +
  geom_hline(yintercept = 16, color = 'red') + 
  geom_vline(xintercept = 700, color = 'red') +
  geom_vline(xintercept = 5400, color = 'red')
dev.off()


Jun_srobj_15 <- subset(Jun_srobj_15, subset = nFeature_RNA > 700 & nFeature_RNA < 5400 & MTpercent < 16 & nCount_RNA > 1000 & nCount_RNA < 40000)
################################################################################ End Jun_HS15



################################################################################ Start Object merging and Cleanup
objs <- mget(ls(pattern = "^Jun_srobj_\\d+$"))

# Enforce numeric order
objs <- objs[order(as.integer(sub("^Jun_srobj_(\\d+)$", "\\1", names(objs))))]

project_ids <- vapply(objs, Project, FUN.VALUE = character(1))

merged_obj <- merge(
  x = objs[[1]],
  y = objs[-1],
  add.cell.ids = project_ids
)
#### Sanity check
head(Cells(merged_obj))
table(sub("_[^_]+$", "", Cells(merged_obj)))[1:14]
####

######## Create disease metadata column
healthy_control = c("Jun_HS1", "Jun_HS2", "Jun_HS3")
UC = c("Jun_HS4", "Jun_HS5")

merged_obj$disease <- case_when(
  merged_obj$orig.ident %in% healthy_control ~ "Healthy Control",
  merged_obj$orig.ident %in% UC ~ "UC",
  TRUE ~ "CPI colitis"
)

####### Create Donor metadata column
merged_obj$Donor <- as.character(merged_obj$orig.ident)

######## Rename percentMT for consistency with other datasets
merged_obj@meta.data <- dplyr::rename(merged_obj@meta.data, percent.mt = MTpercent)
################################################################################ End Object merging and Cleanup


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


saveRDS(merged_obj, file = "/Users/damianzeller/Desktop/Master_Thesis/Data/Part4/after_integration.rds")
merged_obj[["RNA"]] <- JoinLayers(merged_obj[["RNA"]])
################################################################################ End integration



################################################################################ Start UMAP before integration
merged_obj <- FindNeighbors(merged_obj, reduction = "pca", dims = 1:30, graph.name = c("nn.unintegrated","snn.unintegrated"))

merged_obj <- FindClusters(merged_obj, graph.name = "snn.unintegrated",
                           resolution = 0.4, cluster.name = "clusters_unintegrated")


merged_obj <- RunUMAP(merged_obj, reduction = "pca", dims = 1:30, reduction.name = "umap.unintegrated")

setwd("/Users/damianzeller/Desktop/Master_Thesis/Data/Part4/Plots_Integration")

#To quickly switch between comparisons
Idents(merged_obj) <- "clusters_unintegrated"
levs <- levels(merged_obj)
levels(merged_obj) <- as.character(sort(as.numeric(levs)))


panel_2 <- c(
  # T cell
  "TRAC","TRBC1","CD3D","CD3E","CD3G",
  # NK
  "NCR1","KLRD1","FCGR3A",
  # B
  "MS4A1","CD79A","CD79B",
  # Myeloid
  "LYZ","LST1",
  # Epithelial
  "EPCAM","KRT19"
)

panel_2 = intersect(panel_2, rownames(merged_obj))

png(filename = "UMAP_before_integration_disease.png", width = 8000,height = 6000, units ="px", res = 600 )
DimPlot(merged_obj, reduction = "umap.unintegrated", group.by ="disease", shuffle = TRUE)
dev.off()

png(filename = "UMAP_before_integration_batch.png", width = 8000,height = 6000, units ="px", res = 600 )
DimPlot(merged_obj, reduction = "umap.unintegrated", group.by = "orig.ident", shuffle = TRUE)
dev.off()

png(filename = "UMAP_before_integration_clusters_res_0.4.png", width = 8000,height = 6000, units ="px", res = 600 )
DimPlot(merged_obj, reduction = "umap.unintegrated",group.by = "ident",shuffle = TRUE, label = TRUE)
dev.off()

png(filename = "DotPlot_before_integration_res_0.4.png", width = 8000,height = 6000, units ="px", res = 600 )
DotPlot(merged_obj, features = panel_2)
dev.off()

png(filename = "FeaturePlot_before_integration.png", width = 8000,height = 6000, units ="px", res = 600 )
FeaturePlot(merged_obj, features = panel_2, reduction = "umap.unintegrated", ncol = 3)
dev.off()
################################################################################ End UMAP before integration


################################################################################ Start UMAP after integration
merged_obj <- FindNeighbors(merged_obj, reduction = "integrated.cca", dims = 1:30, graph.name = c("nn.integrated.cca","snn.integrated.cca"))
merged_obj <- FindClusters(merged_obj, graph.name = "snn.integrated.cca",
                           resolution = 0.4, cluster.name = "clusters_snn.integrated.cca")

merged_obj <- RunUMAP(merged_obj, reduction = "integrated.cca", dims = 1:30, reduction.name = "umap.integrated.cca")

#To quickly switch between comparisons
Idents(merged_obj) <- "clusters_snn.integrated.cca"
levs <- levels(merged_obj)
levels(merged_obj) <- as.character(sort(as.numeric(levs)))

png(filename = "UMAP_after_integration_disease.png", width = 8000,height = 6000, units ="px", res = 600 )
DimPlot(merged_obj, reduction = "umap.integrated.cca", group.by ="disease", shuffle = TRUE)
dev.off()

png(filename = "UMAP_after_integration_batch.png", width = 8000,height = 6000, units ="px", res = 600 )
DimPlot(merged_obj, reduction = "umap.integrated.cca", group.by = "orig.ident", shuffle = TRUE)
dev.off()

png(filename = "UMAP_after_integration_clusters_res_0.4.png", width = 8000,height = 6000, units ="px", res = 600 )
DimPlot(merged_obj, reduction = "umap.integrated.cca",group.by = "ident", shuffle = TRUE, label = TRUE)
dev.off()

png(filename = "DotPlot_after_integration_res_0.4.png", width = 12000,height = 6000, units ="px", res = 600 )
DotPlot(merged_obj, features = panel_2, scale = FALSE)
dev.off()

png(filename = "FeaturePlot_after_integration.png", width = 8000,height = 6000, units ="px", res = 600 )
FeaturePlot(merged_obj, features = panel_2, reduction = "umap.integrated.cca", ncol = 3)
dev.off()
################################################################################ End UMAP after integration


################################################################################ Start T-cell subsetting
#For safety
Idents(merged_obj) <- "clusters_snn.integrated.cca"

saveRDS(merged_obj, file = "/Users/damianzeller/Desktop/Master_Thesis/Data/Part4/all_done_GSE253720.rds")

t_clusters <- c("0", "2", "3", "6", "8", "9", "10") 
obj_T <- subset(merged_obj, idents = t_clusters)

#Sanity check
table(Idents(obj_T))
################################################################################ End T-cell subsetting


################################################################################ Start aligning metadata and deleting unnecessary data
obj_T@meta.data$Dataset = "GSE253720"

meta_keep <- c("orig.ident", "nCount_RNA", "nFeature_RNA","percent.mt","disease", "Dataset", "Donor")

counts <- GetAssayData(obj_T, assay = "RNA", slot = "counts")
md <- obj_T@meta.data
keep <- intersect(meta_keep, colnames(md))
md2 <- md[, keep, drop = FALSE]

if (!"orig.ident" %in% colnames(md2)) {
  stop("orig.ident is missing")
}

out <- CreateSeuratObject(
  counts = counts,
  meta.data = md2,
  project = obj_T@project.name
)
################################################################################ End aligning metadata and deleting unnecessary data


################################################################################ Start saving patients in individual objects
out_dir <- "/Users/damianzeller/Desktop/Master_Thesis/Data/All_together/Individual_objects"

objs_by_patient <- SplitObject(out, split.by = "orig.ident")

#Order it for reproducibility
patient_ids <- sort(names(objs_by_patient))
objs_by_patient <- objs_by_patient[patient_ids]

for (name in names(objs_by_patient)){
  file_path = file.path(out_dir, paste0(name, ".rds"))
  saveRDS(objs_by_patient[name], file_path)
}


