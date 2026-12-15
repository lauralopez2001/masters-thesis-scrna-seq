rm(list = ls(all.names = TRUE)) 
gc()

################################################################################ Start libraries
library(Seurat)
library(SeuratObject)
library(ggplot2)
library(dplyr)

################################################################################ End libraries
set.seed(444)

################################################################################ Start Read in T cell file and create individual files by sample 
Sro_obj1 = LoadSeuratRds(file = "/Users/damianzeller/Desktop/Master_Thesis/Data/Part3/CD3.single.cell.RDS")

donor_info <- unique(Sro_obj1@meta.data[, c("Donor", "Type")])
meta <- Sro_obj1@meta.data
ind_objs_list <- list()

k <- 0

#Loop over each unique Donor/diesease(type) combination
for (i in seq_len(nrow(donor_info))) {
  donor_id <- donor_info$Donor[i]
  donor_type_raw <- donor_info$Type[i]
  
  #Get cells
  donor_cells <- rownames(meta)[meta$Donor == donor_id & meta$Type == donor_type_raw]
  
  #Only take patients with less than 400 cells
  if (length(donor_cells) < 400) next
  
  seurat_obj <- subset(Sro_obj1, cells = donor_cells)
  
  #Safety
  if (ncol(seurat_obj) < 400) next
  
  #Create Seurat object for each one
  k <- k + 1
  object_name <- paste0("seurat_object_", k)
  
  assign(object_name, seurat_obj)
  ind_objs_list[[object_name]] <- seurat_obj
}
################################################################################ End Read in T cell file and create individual files by sample 


################################################################################ Start Clean up objects and save them 
reset_seurat_keep_meta <- function(obj) {
  md <- obj@meta.data
  
  # Keep Donor and type
  md2 <- md[, c("Donor", "Type"), drop = FALSE]
  donor_name <- as.character(unique(md2$Donor))[1]
  type_value <- as.character(unique(md2$Type))[1]
  
  project_id <- if (grepl("UC Non-Inflamed", type_value, fixed = TRUE)) {
    paste0("Gupta_", donor_name, "_Non-Inflamed")
  } else {
    paste0("Gupta_", donor_name)
  }
  
  counts <- GetAssayData(obj, assay = "RNA", layer = "counts")
  
  # Create empty Seurat object
  new_obj <- CreateSeuratObject(counts = counts, meta.data = md2, project = project_id, min.cells = 3, min.features = 200)
  new_obj[["MTpercent"]]=PercentageFeatureSet(new_obj,pattern = "^MT-")
  new_obj$orig.ident <- project_id
  Idents(new_obj) <- "orig.ident"     # sets active.ident to match orig.ident
  new_obj@project.name <- project_id
  return(new_obj)
}

ind_objs_list <- lapply(ind_objs_list, reset_seurat_keep_meta)

out_dir = "/Users/damianzeller/Desktop/Master_Thesis/Data/Part3/Donor_Seurat_Objects"

for (nm in names(ind_objs_list)) {
  saveRDS(ind_objs_list[[nm]], file = file.path(out_dir, paste0(nm, ".rds")))
}
################################################################################ End Clean up objects and save them 

setwd("/Users/damianzeller/Desktop/Master_Thesis/Data/Part3/QC_Plots")

################################################################################ Start Sro_ob1
Sro_ob1 = readRDS("/Users/damianzeller/Desktop/Master_Thesis/Data/Part3/Donor_Seurat_Objects/seurat_object_1.rds")


png(filename = paste0(Sro_ob1@project.name, "_1.png"), width = 10000, height = 4000, units = "px", res = 600)
ggplot(data = Sro_ob1@meta.data, aes(x = nCount_RNA, y = MTpercent)) +
  geom_point(size = 2, color = 'blue') +
  labs(x = 'nCount_RNA', y = 'perc. mito') +
  scale_x_log10() +
  geom_hline(yintercept = 2.5, color = 'red') + 
  geom_vline(xintercept = 600, color = 'red') +
  geom_vline(xintercept = 2800, color = 'red')
dev.off()


png(filename = paste0(Sro_ob1@project.name, "_2.png"), width = 10000, height = 4000, units = "px", res = 600)
ggplot(data = Sro_ob1@meta.data, aes(x = nFeature_RNA, y = MTpercent)) +
  geom_point(size = 2, color = 'blue') +
  labs(x = 'nFeature_RNA', y = 'perc. mito') +
  scale_x_log10() +
  geom_hline(yintercept = 2.5, color = 'red') + 
  geom_vline(xintercept = 350, color = 'red') +
  geom_vline(xintercept = 1300, color = 'red')
dev.off()


Sro_ob1=subset(Sro_ob1,subset=nFeature_RNA>350 & nFeature_RNA<1300 & MTpercent<2.5 & nCount_RNA>600 & nCount_RNA<2800)
################################################################################ End Sro_ob1


################################################################################ Start Sro_ob2
Sro_ob2 = readRDS("/Users/damianzeller/Desktop/Master_Thesis/Data/Part3/Donor_Seurat_Objects/seurat_object_2.rds")


png(filename = paste0(Sro_ob2@project.name, "_1.png"), width = 10000, height = 4000, units = "px", res = 600)
ggplot(data = Sro_ob2@meta.data, aes(x = nCount_RNA, y = MTpercent)) +
  geom_point(size = 2, color = 'blue') +
  labs(x = 'nCount_RNA', y = 'perc. mito') +
  scale_x_log10() +
  geom_hline(yintercept = 2.5, color = 'red') + 
  geom_vline(xintercept = 700, color = 'red') +
  geom_vline(xintercept = 6000, color = 'red')
dev.off()


png(filename = paste0(Sro_ob2@project.name, "_2.png"), width = 10000, height = 4000, units = "px", res = 600)
ggplot(data = Sro_ob2@meta.data, aes(x = nFeature_RNA, y = MTpercent)) +
  geom_point(size = 2, color = 'blue') +
  labs(x = 'nFeature_RNA', y = 'perc. mito') +
  scale_x_log10() +
  geom_hline(yintercept = 2.5, color = 'red') + 
  geom_vline(xintercept = 400, color = 'red') +
  geom_vline(xintercept = 2100, color = 'red')
dev.off()


Sro_ob2=subset(Sro_ob2,subset=nFeature_RNA>400 & nFeature_RNA<2100 & MTpercent<2.5 & nCount_RNA>700 & nCount_RNA<6000)
################################################################################ End Sro_ob2

################################################################################ Start Sro_ob3
Sro_ob3 = readRDS("/Users/damianzeller/Desktop/Master_Thesis/Data/Part3/Donor_Seurat_Objects/seurat_object_3.rds")


png(filename = paste0(Sro_ob3@project.name, "_1.png"), width = 10000, height = 4000, units = "px", res = 600)
ggplot(data =Sro_ob3@meta.data, aes(x = nCount_RNA, y = MTpercent)) +
  geom_point(size = 2, color = 'blue') +
  labs(x = 'nCount_RNA', y = 'perc. mito') +
  scale_x_log10() +
  geom_hline(yintercept = 2.5, color = 'red') + 
  geom_vline(xintercept = 750, color = 'red') +
  geom_vline(xintercept = 4000, color = 'red')
dev.off()


png(filename = paste0(Sro_ob3@project.name, "_2.png"), width = 10000, height = 4000, units = "px", res = 600)
ggplot(data = Sro_ob3@meta.data, aes(x = nFeature_RNA, y = MTpercent)) +
  geom_point(size = 2, color = 'blue') +
  labs(x = 'nFeature_RNA', y = 'perc. mito') +
  scale_x_log10() +
  geom_hline(yintercept = 2.5, color = 'red') + 
  geom_vline(xintercept = 400, color = 'red') +
  geom_vline(xintercept = 1500, color = 'red')
dev.off()


Sro_ob3=subset(Sro_ob3,subset=nFeature_RNA>400 & nFeature_RNA<1500 & MTpercent<6 & nCount_RNA>750 & nCount_RNA<4000)
################################################################################ End Sro_ob3


################################################################################ Start Sro_ob4
Sro_ob4 = readRDS("/Users/damianzeller/Desktop/Master_Thesis/Data/Part3/Donor_Seurat_Objects/seurat_object_4.rds")


png(filename = paste0(Sro_ob4@project.name, "_1.png"), width = 10000, height = 4000, units = "px", res = 600)
ggplot(data = Sro_ob4@meta.data, aes(x = nCount_RNA, y = MTpercent)) +
  geom_point(size = 2, color = 'blue') +
  labs(x = 'nCount_RNA', y = 'perc. mito') +
  scale_x_log10() +
  geom_hline(yintercept = 3, color = 'red') + 
  geom_vline(xintercept = 700, color = 'red') +
  geom_vline(xintercept = 3000, color = 'red')
dev.off()


png(filename = paste0(Sro_ob4@project.name, "_2.png"), width = 10000, height = 4000, units = "px", res = 600)
ggplot(data = Sro_ob4@meta.data, aes(x = nFeature_RNA, y = MTpercent)) +
  geom_point(size = 2, color = 'blue') +
  labs(x = 'nFeature_RNA', y = 'perc. mito') +
  scale_x_log10() +
  geom_hline(yintercept = 3, color = 'red') + 
  geom_vline(xintercept = 400, color = 'red') +
  geom_vline(xintercept = 1200, color = 'red')
dev.off()


Sro_ob4=subset(Sro_ob4,subset=nFeature_RNA>400 & nFeature_RNA<1200 & MTpercent<3 & nCount_RNA>700 & nCount_RNA<3000)
################################################################################ End Sro_ob4



################################################################################ Start Sro_ob5
Sro_ob5 = readRDS("/Users/damianzeller/Desktop/Master_Thesis/Data/Part3/Donor_Seurat_Objects/seurat_object_5.rds")


png(filename = paste0(Sro_ob5@project.name, "_1.png"), width = 10000, height = 4000, units = "px", res = 600)
ggplot(data = Sro_ob5@meta.data, aes(x = nCount_RNA, y = MTpercent)) +
  geom_point(size = 2, color = 'blue') +
  labs(x = 'nCount_RNA', y = 'perc. mito') +
  scale_x_log10() +
  geom_hline(yintercept = 2.5, color = 'red') + 
  geom_vline(xintercept = 600, color = 'red') +
  geom_vline(xintercept = 5000, color = 'red')
dev.off()


png(filename = paste0(Sro_ob5@project.name, "_2.png"), width = 10000, height = 4000, units = "px", res = 600)
ggplot(data = Sro_ob5@meta.data, aes(x = nFeature_RNA, y = MTpercent)) +
  geom_point(size = 2, color = 'blue') +
  labs(x = 'nFeature_RNA', y = 'perc. mito') +
  scale_x_log10() +
  geom_hline(yintercept = 2.5, color = 'red') + 
  geom_vline(xintercept = 360, color = 'red') +
  geom_vline(xintercept = 1800, color = 'red')
dev.off()


Sro_ob5=subset(Sro_ob5,subset=nFeature_RNA>360 & nFeature_RNA<1800 & MTpercent<2.5 & nCount_RNA>600 & nCount_RNA<5000)
################################################################################ End Sro_ob5



################################################################################ Start Sro_ob6
Sro_ob6 = readRDS("/Users/damianzeller/Desktop/Master_Thesis/Data/Part3/Donor_Seurat_Objects/seurat_object_6.rds")


png(filename = paste0(Sro_ob6@project.name, "_1.png"), width = 10000, height = 4000, units = "px", res = 600)
ggplot(data = Sro_ob6@meta.data, aes(x = nCount_RNA, y = MTpercent)) +
  geom_point(size = 2, color = 'blue') +
  labs(x = 'nCount_RNA', y = 'perc. mito') +
  scale_x_log10() +
  geom_hline(yintercept = 3, color = 'red') + 
  geom_vline(xintercept = 600, color = 'red') +
  geom_vline(xintercept = 10000, color = 'red')
dev.off()


png(filename = paste0(Sro_ob6@project.name, "_2.png"), width = 10000, height = 4000, units = "px", res = 600)
ggplot(data =Sro_ob6@meta.data, aes(x = nFeature_RNA, y = MTpercent)) +
  geom_point(size = 2, color = 'blue') +
  labs(x = 'nFeature_RNA', y = 'perc. mito') +
  scale_x_log10() +
  geom_hline(yintercept = 3, color = 'red') + 
  geom_vline(xintercept = 360, color = 'red') +
  geom_vline(xintercept = 3000, color = 'red')
dev.off()


Sro_ob6=subset(Sro_ob6,subset=nFeature_RNA>360 & nFeature_RNA<3000 & MTpercent<3 & nCount_RNA>600 & nCount_RNA<10000)
################################################################################ End Sro_ob6


################################################################################ Start Sro_ob7
Sro_ob7 = readRDS("/Users/damianzeller/Desktop/Master_Thesis/Data/Part3/Donor_Seurat_Objects/seurat_object_7.rds")


png(filename = paste0(Sro_ob7@project.name, "_1.png"), width = 10000, height = 4000, units = "px", res = 600)
ggplot(data = Sro_ob7@meta.data, aes(x = nCount_RNA, y = MTpercent)) +
  geom_point(size = 2, color = 'blue') +
  labs(x = 'nCount_RNA', y = 'perc. mito') +
  scale_x_log10() +
  geom_hline(yintercept = 3, color = 'red') + 
  geom_vline(xintercept = 600, color = 'red') +
  geom_vline(xintercept = 3000, color = 'red')
dev.off()


png(filename = paste0(Sro_ob7@project.name, "_2.png"), width = 10000, height = 4000, units = "px", res = 600)
ggplot(data = Sro_ob7@meta.data, aes(x = nFeature_RNA, y = MTpercent)) +
  geom_point(size = 2, color = 'blue') +
  labs(x = 'nFeature_RNA', y = 'perc. mito') +
  scale_x_log10() +
  geom_hline(yintercept = 3, color = 'red') + 
  geom_vline(xintercept = 350, color = 'red') +
  geom_vline(xintercept = 1200, color = 'red')
dev.off()


Sro_ob7=subset(Sro_ob7,subset=nFeature_RNA>350 & nFeature_RNA<1200 & MTpercent<3 & nCount_RNA>600 & nCount_RNA<3000)
################################################################################ End Sro_ob7


################################################################################ Start Sro_ob8
Sro_ob8 = readRDS("/Users/damianzeller/Desktop/Master_Thesis/Data/Part3/Donor_Seurat_Objects/seurat_object_8.rds")


png(filename = paste0(Sro_ob8@project.name, "_1.png"), width = 10000, height = 4000, units = "px", res = 600)
ggplot(data = Sro_ob8@meta.data, aes(x = nCount_RNA, y = MTpercent)) +
  geom_point(size = 2, color = 'blue') +
  labs(x = 'nCount_RNA', y = 'perc. mito') +
  scale_x_log10() +
  geom_hline(yintercept = 2.5, color = 'red') + 
  geom_vline(xintercept = 600, color = 'red') +
  geom_vline(xintercept = 3100, color = 'red')
dev.off()


png(filename = paste0(Sro_ob8@project.name, "_2.png"), width = 10000, height = 4000, units = "px", res = 600)
ggplot(data = Sro_ob8@meta.data, aes(x = nFeature_RNA, y = MTpercent)) +
  geom_point(size = 2, color = 'blue') +
  labs(x = 'nFeature_RNA', y = 'perc. mito') +
  scale_x_log10() +
  geom_hline(yintercept = 2.5, color = 'red') + 
  geom_vline(xintercept = 360, color = 'red') +
  geom_vline(xintercept = 1800, color = 'red')
dev.off()


Sro_ob8=subset(Sro_ob8,subset=nFeature_RNA>360 & nFeature_RNA<1800 & MTpercent<2.5 & nCount_RNA>600 & nCount_RNA<3100)
################################################################################ End Sro_ob8


################################################################################ Start Sro_ob9
Sro_ob9 = readRDS("/Users/damianzeller/Desktop/Master_Thesis/Data/Part3/Donor_Seurat_Objects/seurat_object_9.rds")


png(filename = paste0(Sro_ob9@project.name, "_1.png"), width = 10000, height = 4000, units = "px", res = 600)
ggplot(data = Sro_ob9@meta.data, aes(x = nCount_RNA, y = MTpercent)) +
  geom_point(size = 2, color = 'blue') +
  labs(x = 'nCount_RNA', y = 'perc. mito') +
  scale_x_log10() +
  geom_hline(yintercept = 3, color = 'red') + 
  geom_vline(xintercept = 600, color = 'red') +
  geom_vline(xintercept = 2800, color = 'red')
dev.off()


png(filename = paste0(Sro_ob9@project.name, "_2.png"), width = 10000, height = 4000, units = "px", res = 600)
ggplot(data = Sro_ob9@meta.data, aes(x = nFeature_RNA, y = MTpercent)) +
  geom_point(size = 2, color = 'blue') +
  labs(x = 'nFeature_RNA', y = 'perc. mito') +
  scale_x_log10() +
  geom_hline(yintercept = 3, color = 'red') + 
  geom_vline(xintercept = 350, color = 'red') +
  geom_vline(xintercept = 1000, color = 'red')
dev.off()


Sro_ob9=subset(Sro_ob9,subset=nFeature_RNA>350 & nFeature_RNA<1000 & MTpercent<3 & nCount_RNA>600 & nCount_RNA<2800)
################################################################################ End Sro_ob9 



################################################################################ Start Sro_ob10 
Sro_ob10 = readRDS("/Users/damianzeller/Desktop/Master_Thesis/Data/Part3/Donor_Seurat_Objects/seurat_object_10.rds")


png(filename = paste0(Sro_ob10 @project.name, "_1.png"), width = 10000, height = 4000, units = "px", res = 600)
ggplot(data = Sro_ob10 @meta.data, aes(x = nCount_RNA, y = MTpercent)) +
  geom_point(size = 2, color = 'blue') +
  labs(x = 'nCount_RNA', y = 'perc. mito') +
  scale_x_log10() +
  geom_hline(yintercept = 2.5, color = 'red') + 
  geom_vline(xintercept = 550, color = 'red') +
  geom_vline(xintercept = 2900, color = 'red')
dev.off()


png(filename = paste0(Sro_ob10 @project.name, "_2.png"), width = 10000, height = 4000, units = "px", res = 600)
ggplot(data = Sro_ob10@meta.data, aes(x = nFeature_RNA, y = MTpercent)) +
  geom_point(size = 2, color = 'blue') +
  labs(x = 'nFeature_RNA', y = 'perc. mito') +
  scale_x_log10() +
  geom_hline(yintercept = 2.5, color = 'red') + 
  geom_vline(xintercept = 350, color = 'red') +
  geom_vline(xintercept = 1200, color = 'red')
dev.off()


Sro_ob10 =subset(Sro_ob10 ,subset=nFeature_RNA>350 & nFeature_RNA<1200 & MTpercent<2.5 & nCount_RNA>550 & nCount_RNA<2900)
################################################################################ End Sro_ob10 



################################################################################ Start Sro_ob11
Sro_ob11 = readRDS("/Users/damianzeller/Desktop/Master_Thesis/Data/Part3/Donor_Seurat_Objects/seurat_object_11.rds")


png(filename = paste0(Sro_ob11@project.name, "_1.png"), width = 10000, height = 4000, units = "px", res = 600)
ggplot(data = Sro_ob11@meta.data, aes(x = nCount_RNA, y = MTpercent)) +
  geom_point(size = 2, color = 'blue') +
  labs(x = 'nCount_RNA', y = 'perc. mito') +
  scale_x_log10() +
  geom_hline(yintercept = 2.5, color = 'red') + 
  geom_vline(xintercept = 700, color = 'red') +
  geom_vline(xintercept = 2800, color = 'red')
dev.off()


png(filename = paste0(Sro_ob11@project.name, "_2.png"), width = 10000, height = 4000, units = "px", res = 600)
ggplot(data = Sro_ob11@meta.data, aes(x = nFeature_RNA, y = MTpercent)) +
  geom_point(size = 2, color = 'blue') +
  labs(x = 'nFeature_RNA', y = 'perc. mito') +
  scale_x_log10() +
  geom_hline(yintercept = 2.5, color = 'red') + 
  geom_vline(xintercept = 360, color = 'red') +
  geom_vline(xintercept = 1100, color = 'red')
dev.off()


Sro_ob11=subset(Sro_ob11,subset=nFeature_RNA>360 & nFeature_RNA<1100 & MTpercent<2.5 & nCount_RNA>700 & nCount_RNA<2800)
################################################################################ End Sro_ob11


################################################################################ Start Sro_ob12
Sro_ob12 = readRDS("/Users/damianzeller/Desktop/Master_Thesis/Data/Part3/Donor_Seurat_Objects/seurat_object_12.rds")


png(filename = paste0(Sro_ob12@project.name, "_1.png"), width = 10000, height = 4000, units = "px", res = 600)
ggplot(data = Sro_ob12@meta.data, aes(x = nCount_RNA, y = MTpercent)) +
  geom_point(size = 2, color = 'blue') +
  labs(x = 'nCount_RNA', y = 'perc. mito') +
  scale_x_log10() +
  geom_hline(yintercept = 2.5, color = 'red') + 
  geom_vline(xintercept = 750, color = 'red') +
  geom_vline(xintercept = 4000, color = 'red')
dev.off()


png(filename = paste0(Sro_ob12@project.name, "_2.png"), width = 10000, height = 4000, units = "px", res = 600)
ggplot(data = Sro_ob12@meta.data, aes(x = nFeature_RNA, y = MTpercent)) +
  geom_point(size = 2, color = 'blue') +
  labs(x = 'nFeature_RNA', y = 'perc. mito') +
  scale_x_log10() +
  geom_hline(yintercept = 2.5, color = 'red') + 
  geom_vline(xintercept = 400, color = 'red') +
  geom_vline(xintercept = 1500, color = 'red')
dev.off()


Sro_ob12=subset(Sro_ob12,subset=nFeature_RNA>400 & nFeature_RNA<1500 & MTpercent<6 & nCount_RNA>750 & nCount_RNA<4000)
################################################################################ End Sro_ob12



################################################################################ Start Sro_ob13
Sro_ob13 = readRDS("/Users/damianzeller/Desktop/Master_Thesis/Data/Part3/Donor_Seurat_Objects/seurat_object_13.rds")


png(filename = paste0(Sro_ob13@project.name, "_1.png"), width = 10000, height = 4000, units = "px", res = 600)
ggplot(data = Sro_ob13@meta.data, aes(x = nCount_RNA, y = MTpercent)) +
  geom_point(size = 2, color = 'blue') +
  labs(x = 'nCount_RNA', y = 'perc. mito') +
  scale_x_log10() +
  geom_hline(yintercept = 6, color = 'red') + 
  geom_vline(xintercept = 850, color = 'red') +
  geom_vline(xintercept = 4000, color = 'red')
dev.off()


png(filename = paste0(Sro_ob13@project.name, "_2.png"), width = 10000, height = 4000, units = "px", res = 600)
ggplot(data = Sro_ob13@meta.data, aes(x = nFeature_RNA, y = MTpercent)) +
  geom_point(size = 2, color = 'blue') +
  labs(x = 'nFeature_RNA', y = 'perc. mito') +
  scale_x_log10() +
  geom_hline(yintercept = 6, color = 'red') + 
  geom_vline(xintercept = 400, color = 'red') +
  geom_vline(xintercept = 1450, color = 'red')
dev.off()

Sro_ob13=subset(Sro_ob13,subset=nFeature_RNA>400 & nFeature_RNA<1450 & MTpercent<6 & nCount_RNA>850 & nCount_RNA<4000)
################################################################################ End Sro_ob13



################################################################################ Start Sro_ob14
Sro_ob14 = readRDS("/Users/damianzeller/Desktop/Master_Thesis/Data/Part3/Donor_Seurat_Objects/seurat_object_14.rds")


png(filename = paste0(Sro_ob14@project.name, "_1.png"), width = 10000, height = 4000, units = "px", res = 600)
ggplot(data = Sro_ob14@meta.data, aes(x = nCount_RNA, y = MTpercent)) +
  geom_point(size = 2, color = 'blue') +
  labs(x = 'nCount_RNA', y = 'perc. mito') +
  scale_x_log10() +
  geom_hline(yintercept = 6, color = 'red') + 
  geom_vline(xintercept = 1400, color = 'red') +
  geom_vline(xintercept = 4500, color = 'red')
dev.off()


png(filename = paste0(Sro_ob14@project.name, "_2.png"), width = 10000, height = 4000, units = "px", res = 600)
ggplot(data = Sro_ob14@meta.data, aes(x = nFeature_RNA, y = MTpercent)) +
  geom_point(size = 2, color = 'blue') +
  labs(x = 'nFeature_RNA', y = 'perc. mito') +
  scale_x_log10() +
  geom_hline(yintercept = 6, color = 'red') + 
  geom_vline(xintercept = 600, color = 'red') +
  geom_vline(xintercept = 1500, color = 'red')
dev.off()


Sro_ob14=subset(Sro_ob14,subset=nFeature_RNA>600 & nFeature_RNA<1500 & MTpercent<6 & nCount_RNA>1400 & nCount_RNA<4500)
################################################################################ End Sro_ob14



################################################################################ Start Sro_ob15
Sro_ob15 = readRDS("/Users/damianzeller/Desktop/Master_Thesis/Data/Part3/Donor_Seurat_Objects/seurat_object_15.rds")


png(filename = paste0(Sro_ob15@project.name, "_1.png"), width = 10000, height = 4000, units = "px", res = 600)
ggplot(data = Sro_ob15@meta.data, aes(x = nCount_RNA, y = MTpercent)) +
  geom_point(size = 2, color = 'blue') +
  labs(x = 'nCount_RNA', y = 'perc. mito') +
  scale_x_log10() +
  geom_hline(yintercept = 6.5, color = 'red') + 
  geom_vline(xintercept = 1400, color = 'red') +
  geom_vline(xintercept = 5500, color = 'red')
dev.off()


png(filename = paste0(Sro_ob15@project.name, "_2.png"), width = 10000, height = 4000, units = "px", res = 600)
ggplot(data = Sro_ob15@meta.data, aes(x = nFeature_RNA, y = MTpercent)) +
  geom_point(size = 2, color = 'blue') +
  labs(x = 'nFeature_RNA', y = 'perc. mito') +
  scale_x_log10() +
  geom_hline(yintercept = 6.5, color = 'red') + 
  geom_vline(xintercept = 600, color = 'red') +
  geom_vline(xintercept = 1500, color = 'red')
dev.off()


Sro_ob15=subset(Sro_ob15,subset=nFeature_RNA>600 & nFeature_RNA<1500 & MTpercent<6.5 & nCount_RNA>1400 & nCount_RNA<5500)
################################################################################ End Sro_ob15



################################################################################ Start Sro_ob16
Sro_ob16 = readRDS("/Users/damianzeller/Desktop/Master_Thesis/Data/Part3/Donor_Seurat_Objects/seurat_object_16.rds")


png(filename = paste0(Sro_ob16@project.name, "_1.png"), width = 10000, height = 4000, units = "px", res = 600)
ggplot(data = Sro_ob16@meta.data, aes(x = nCount_RNA, y = MTpercent)) +
  geom_point(size = 2, color = 'blue') +
  labs(x = 'nCount_RNA', y = 'perc. mito') +
  scale_x_log10() +
  geom_hline(yintercept = 6.5, color = 'red') + 
  geom_vline(xintercept = 1600, color = 'red') +
  geom_vline(xintercept = 4500, color = 'red')
dev.off()


png(filename = paste0(Sro_ob16@project.name, "_2.png"), width = 10000, height = 4000, units = "px", res = 600)
ggplot(data = Sro_ob16@meta.data, aes(x = nFeature_RNA, y = MTpercent)) +
  geom_point(size = 2, color = 'blue') +
  labs(x = 'nFeature_RNA', y = 'perc. mito') +
  scale_x_log10() +
  geom_hline(yintercept = 6.5, color = 'red') + 
  geom_vline(xintercept = 750, color = 'red') +
  geom_vline(xintercept = 1500, color = 'red')
dev.off()


Sro_ob16=subset(Sro_ob16,subset=nFeature_RNA>750 & nFeature_RNA<1500 & MTpercent<6.5 & nCount_RNA>1600 & nCount_RNA<4500)
################################################################################ End Sro_ob16


################################################################################ Start Sro_ob17
Sro_ob17 = readRDS("/Users/damianzeller/Desktop/Master_Thesis/Data/Part3/Donor_Seurat_Objects/seurat_object_17.rds")


png(filename = paste0(Sro_ob17@project.name, "_1.png"), width = 10000, height = 4000, units = "px", res = 600)
ggplot(data = Sro_ob17@meta.data, aes(x = nCount_RNA, y = MTpercent)) +
  geom_point(size = 2, color = 'blue') +
  labs(x = 'nCount_RNA', y = 'perc. mito') +
  scale_x_log10() +
  geom_hline(yintercept = 6.5, color = 'red') + 
  geom_vline(xintercept = 1600, color = 'red') +
  geom_vline(xintercept = 5000, color = 'red')
dev.off()


png(filename = paste0(Sro_ob17@project.name, "_2.png"), width = 10000, height = 4000, units = "px", res = 600)
ggplot(data = Sro_ob17@meta.data, aes(x = nFeature_RNA, y = MTpercent)) +
  geom_point(size = 2, color = 'blue') +
  labs(x = 'nFeature_RNA', y = 'perc. mito') +
  scale_x_log10() +
  geom_hline(yintercept = 6.5, color = 'red') + 
  geom_vline(xintercept = 700, color = 'red') +
  geom_vline(xintercept = 1500, color = 'red')
dev.off()


Sro_ob17=subset(Sro_ob17,subset=nFeature_RNA>700 & nFeature_RNA<1500 & MTpercent<6.5 & nCount_RNA>1600 & nCount_RNA<5000)
################################################################################ End Sro_ob17


################################################################################ Start Sro_ob18
Sro_ob18 = readRDS("/Users/damianzeller/Desktop/Master_Thesis/Data/Part3/Donor_Seurat_Objects/seurat_object_18.rds")


png(filename = paste0(Sro_ob18@project.name, "_1.png"), width = 10000, height = 4000, units = "px", res = 600)
ggplot(data = Sro_ob18@meta.data, aes(x = nCount_RNA, y = MTpercent)) +
  geom_point(size = 2, color = 'blue') +
  labs(x = 'nCount_RNA', y = 'perc. mito') +
  scale_x_log10() +
  geom_hline(yintercept = 6.5, color = 'red') + 
  geom_vline(xintercept = 1600, color = 'red') +
  geom_vline(xintercept = 4500, color = 'red')
dev.off()


png(filename = paste0(Sro_ob18@project.name, "_2.png"), width = 10000, height = 4000, units = "px", res = 600)
ggplot(data = Sro_ob18@meta.data, aes(x = nFeature_RNA, y = MTpercent)) +
  geom_point(size = 2, color = 'blue') +
  labs(x = 'nFeature_RNA', y = 'perc. mito') +
  scale_x_log10() +
  geom_hline(yintercept = 6.5, color = 'red') + 
  geom_vline(xintercept = 600, color = 'red') +
  geom_vline(xintercept = 1500, color = 'red')
dev.off()


Sro_ob18=subset(Sro_ob18,subset=nFeature_RNA>600 & nFeature_RNA<1500 & MTpercent<6.5 & nCount_RNA>1600 & nCount_RNA<4500)
################################################################################ End Sro_ob18


################################################################################ Start Sro_ob19
Sro_ob19 = readRDS("/Users/damianzeller/Desktop/Master_Thesis/Data/Part3/Donor_Seurat_Objects/seurat_object_19.rds")


png(filename = paste0(Sro_ob19@project.name, "_1.png"), width = 10000, height = 4000, units = "px", res = 600)
ggplot(data =Sro_ob19@meta.data, aes(x = nCount_RNA, y = MTpercent)) +
  geom_point(size = 2, color = 'blue') +
  labs(x = 'nCount_RNA', y = 'perc. mito') +
  scale_x_log10() +
  geom_hline(yintercept = 6.5, color = 'red') + 
  geom_vline(xintercept = 1600, color = 'red') +
  geom_vline(xintercept = 4900, color = 'red')
dev.off()


png(filename = paste0(Sro_ob19@project.name, "_2.png"), width = 10000, height = 4000, units = "px", res = 600)
ggplot(data = Sro_ob19@meta.data, aes(x = nFeature_RNA, y = MTpercent)) +
  geom_point(size = 2, color = 'blue') +
  labs(x = 'nFeature_RNA', y = 'perc. mito') +
  scale_x_log10() +
  geom_hline(yintercept = 6.5, color = 'red') + 
  geom_vline(xintercept = 650, color = 'red') +
  geom_vline(xintercept = 1500, color = 'red')
dev.off()


Sro_ob19=subset(Sro_ob19,subset=nFeature_RNA>650 & nFeature_RNA<1500 & MTpercent<6.5 & nCount_RNA>1600 & nCount_RNA<4900)
################################################################################ End Sro_ob19



################################################################################ Start Sro_ob20
Sro_ob20 = readRDS("/Users/damianzeller/Desktop/Master_Thesis/Data/Part3/Donor_Seurat_Objects/seurat_object_20.rds")


png(filename = paste0(Sro_ob20@project.name, "_1.png"), width = 10000, height = 4000, units = "px", res = 600)
ggplot(data = Sro_ob20@meta.data, aes(x = nCount_RNA, y = MTpercent)) +
  geom_point(size = 2, color = 'blue') +
  labs(x = 'nCount_RNA', y = 'perc. mito') +
  scale_x_log10() +
  geom_hline(yintercept = 6, color = 'red') + 
  geom_vline(xintercept = 2000, color = 'red') +
  geom_vline(xintercept = 5000, color = 'red')
dev.off()


png(filename = paste0(Sro_ob20@project.name, "_2.png"), width = 10000, height = 4000, units = "px", res = 600)
ggplot(data = Sro_ob20@meta.data, aes(x = nFeature_RNA, y = MTpercent)) +
  geom_point(size = 2, color = 'blue') +
  labs(x = 'nFeature_RNA', y = 'perc. mito') +
  scale_x_log10() +
  geom_hline(yintercept = 6, color = 'red') + 
  geom_vline(xintercept = 800, color = 'red') +
  geom_vline(xintercept = 1600, color = 'red')
dev.off()


Sro_ob20=subset(Sro_ob20,subset=nFeature_RNA>800 & nFeature_RNA<1600 & MTpercent<6 & nCount_RNA>2000 & nCount_RNA<5000)
################################################################################ End Healthy_Control_1_New



################################################################################ Start Sro_ob21
Sro_ob21 = readRDS("/Users/damianzeller/Desktop/Master_Thesis/Data/Part3/Donor_Seurat_Objects/seurat_object_21.rds")


png(filename = paste0(Sro_ob21@project.name, "_1.png"), width = 10000, height = 4000, units = "px", res = 600)
ggplot(data = Sro_ob21@meta.data, aes(x = nCount_RNA, y = MTpercent)) +
  geom_point(size = 2, color = 'blue') +
  labs(x = 'nCount_RNA', y = 'perc. mito') +
  scale_x_log10() +
  geom_hline(yintercept = 6.5, color = 'red') + 
  geom_vline(xintercept = 1300, color = 'red') +
  geom_vline(xintercept = 3000, color = 'red')
dev.off()


png(filename = paste0(Sro_ob21@project.name, "_2.png"), width = 10000, height = 4000, units = "px", res = 600)
ggplot(data = Sro_ob21@meta.data, aes(x = nFeature_RNA, y = MTpercent)) +
  geom_point(size = 2, color = 'blue') +
  labs(x = 'nFeature_RNA', y = 'perc. mito') +
  scale_x_log10() +
  geom_hline(yintercept = 6.5, color = 'red') + 
  geom_vline(xintercept = 550, color = 'red') +
  geom_vline(xintercept = 1000, color = 'red')
dev.off()


Sro_ob21=subset(Sro_ob21,subset=nFeature_RNA>550 & nFeature_RNA<1000 & MTpercent<6.5 & nCount_RNA>1300 & nCount_RNA<3000)
################################################################################ End Sro_ob21


################################################################################ Start Sro_ob22
Sro_ob22 = readRDS("/Users/damianzeller/Desktop/Master_Thesis/Data/Part3/Donor_Seurat_Objects/seurat_object_22.rds")


png(filename = paste0(Sro_ob22@project.name, "_1.png"), width = 10000, height = 4000, units = "px", res = 600)
ggplot(data = Sro_ob22@meta.data, aes(x = nCount_RNA, y = MTpercent)) +
  geom_point(size = 2, color = 'blue') +
  labs(x = 'nCount_RNA', y = 'perc. mito') +
  scale_x_log10() +
  geom_hline(yintercept = 6.5, color = 'red') + 
  geom_vline(xintercept = 800, color = 'red') +
  geom_vline(xintercept = 4500, color = 'red')
dev.off()


png(filename = paste0(Sro_ob22@project.name, "_2.png"), width = 10000, height = 4000, units = "px", res = 600)
ggplot(data = Sro_ob22@meta.data, aes(x = nFeature_RNA, y = MTpercent)) +
  geom_point(size = 2, color = 'blue') +
  labs(x = 'nFeature_RNA', y = 'perc. mito') +
  scale_x_log10() +
  geom_hline(yintercept = 6.5, color = 'red') + 
  geom_vline(xintercept = 400, color = 'red') +
  geom_vline(xintercept = 1400, color = 'red')
dev.off()


Sro_ob22=subset(Sro_ob22,subset=nFeature_RNA>400 & nFeature_RNA<1400 & MTpercent<6.5 & nCount_RNA>800 & nCount_RNA<4500)
################################################################################ End Sro_ob22



################################################################################ Start Sro_ob23
Sro_ob23 = readRDS("/Users/damianzeller/Desktop/Master_Thesis/Data/Part3/Donor_Seurat_Objects/seurat_object_23.rds")


png(filename = paste0(Sro_ob23@project.name, "_1.png"), width = 10000, height = 4000, units = "px", res = 600)
ggplot(data = Sro_ob23@meta.data, aes(x = nCount_RNA, y = MTpercent)) +
  geom_point(size = 2, color = 'blue') +
  labs(x = 'nCount_RNA', y = 'perc. mito') +
  scale_x_log10() +
  geom_hline(yintercept = 5, color = 'red') + 
  geom_vline(xintercept = 1450, color = 'red') +
  geom_vline(xintercept = 6500, color = 'red')
dev.off()


png(filename = paste0(Sro_ob23@project.name, "_2.png"), width = 10000, height = 4000, units = "px", res = 600)
ggplot(data = Sro_ob23@meta.data, aes(x = nFeature_RNA, y = MTpercent)) +
  geom_point(size = 2, color = 'blue') +
  labs(x = 'nFeature_RNA', y = 'perc. mito') +
  scale_x_log10() +
  geom_hline(yintercept = 5, color = 'red') + 
  geom_vline(xintercept = 600, color = 'red') +
  geom_vline(xintercept = 2400, color = 'red')
dev.off()


Sro_ob23=subset(Sro_ob23,subset=nFeature_RNA>600 & nFeature_RNA<2400 & MTpercent<5 & nCount_RNA>1450 & nCount_RNA<6500)
################################################################################ End Sro_ob23



################################################################################ Start Sro_ob24
Sro_ob24 = readRDS("/Users/damianzeller/Desktop/Master_Thesis/Data/Part3/Donor_Seurat_Objects/seurat_object_24.rds")


png(filename = paste0(Sro_ob24@project.name, "_1.png"), width = 10000, height = 4000, units = "px", res = 600)
ggplot(data = Sro_ob24@meta.data, aes(x = nCount_RNA, y = MTpercent)) +
  geom_point(size = 2, color = 'blue') +
  labs(x = 'nCount_RNA', y = 'perc. mito') +
  scale_x_log10() +
  geom_hline(yintercept = 5, color = 'red') + 
  geom_vline(xintercept = 1100, color = 'red') +
  geom_vline(xintercept = 4500, color = 'red')
dev.off()


png(filename = paste0(Sro_ob24@project.name, "_2.png"), width = 10000, height = 4000, units = "px", res = 600)
ggplot(data = Sro_ob24@meta.data, aes(x = nFeature_RNA, y = MTpercent)) +
  geom_point(size = 2, color = 'blue') +
  labs(x = 'nFeature_RNA', y = 'perc. mito') +
  scale_x_log10() +
  geom_hline(yintercept = 5, color = 'red') + 
  geom_vline(xintercept = 500, color = 'red') +
  geom_vline(xintercept = 2000, color = 'red')
dev.off()


Sro_ob24=subset(Sro_ob24,subset=nFeature_RNA>500 & nFeature_RNA<2000 & MTpercent<5 & nCount_RNA>1100 & nCount_RNA<4500)
################################################################################ End Sro_ob24


################################################################################ Start Sro_ob25
Sro_ob25 = readRDS("/Users/damianzeller/Desktop/Master_Thesis/Data/Part3/Donor_Seurat_Objects/seurat_object_25.rds")


png(filename = paste0(Sro_ob25@project.name, "_1.png"), width = 10000, height = 4000, units = "px", res = 600)
ggplot(data = Sro_ob25@meta.data, aes(x = nCount_RNA, y = MTpercent)) +
  geom_point(size = 2, color = 'blue') +
  labs(x = 'nCount_RNA', y = 'perc. mito') +
  scale_x_log10() +
  geom_hline(yintercept = 5, color = 'red') + 
  geom_vline(xintercept = 1200, color = 'red') +
  geom_vline(xintercept = 3000, color = 'red')
dev.off()


png(filename = paste0(Sro_ob25@project.name, "_2.png"), width = 10000, height = 4000, units = "px", res = 600)
ggplot(data = Sro_ob25@meta.data, aes(x = nFeature_RNA, y = MTpercent)) +
  geom_point(size = 2, color = 'blue') +
  labs(x = 'nFeature_RNA', y = 'perc. mito') +
  scale_x_log10() +
  geom_hline(yintercept = 5, color = 'red') + 
  geom_vline(xintercept = 600, color = 'red') +
  geom_vline(xintercept = 1000, color = 'red')
dev.off()


Sro_ob25=subset(Sro_ob25,subset=nFeature_RNA>600 & nFeature_RNA<1000 & MTpercent<5 & nCount_RNA>1200 & nCount_RNA<3000)
################################################################################ End Sro_ob25



################################################################################ Start Sro_ob26
Sro_ob26 = readRDS("/Users/damianzeller/Desktop/Master_Thesis/Data/Part3/Donor_Seurat_Objects/seurat_object_26.rds")


png(filename = paste0(Sro_ob26@project.name, "_1.png"), width = 10000, height = 4000, units = "px", res = 600)
ggplot(data = Sro_ob26@meta.data, aes(x = nCount_RNA, y = MTpercent)) +
  geom_point(size = 2, color = 'blue') +
  labs(x = 'nCount_RNA', y = 'perc. mito') +
  scale_x_log10() +
  geom_hline(yintercept = 4, color = 'red') + 
  geom_vline(xintercept = 1200, color = 'red') +
  geom_vline(xintercept = 3000, color = 'red')
dev.off()


png(filename = paste0(Sro_ob26@project.name, "_2.png"), width = 10000, height = 4000, units = "px", res = 600)
ggplot(data = Sro_ob26@meta.data, aes(x = nFeature_RNA, y = MTpercent)) +
  geom_point(size = 2, color = 'blue') +
  labs(x = 'nFeature_RNA', y = 'perc. mito') +
  scale_x_log10() +
  geom_hline(yintercept = 4, color = 'red') + 
  geom_vline(xintercept = 600, color = 'red') +
  geom_vline(xintercept = 1400, color = 'red')
dev.off()


Sro_ob26 = subset(Sro_ob26,subset=nFeature_RNA>600 & nFeature_RNA<1400 & MTpercent<4 & nCount_RNA>1200 & nCount_RNA<3000)
################################################################################ End Sro_ob26


################################################################################ Start Sro_ob27
Sro_ob27 = readRDS("/Users/damianzeller/Desktop/Master_Thesis/Data/Part3/Donor_Seurat_Objects/seurat_object_27.rds")


png(filename = paste0(Sro_ob27@project.name, "_1.png"), width = 10000, height = 4000, units = "px", res = 600)
ggplot(data = Sro_ob27@meta.data, aes(x = nCount_RNA, y = MTpercent)) +
  geom_point(size = 2, color = 'blue') +
  labs(x = 'nCount_RNA', y = 'perc. mito') +
  scale_x_log10() +
  geom_hline(yintercept = 4, color = 'red') + 
  geom_vline(xintercept = 1500, color = 'red') +
  geom_vline(xintercept = 7000, color = 'red')
dev.off()


png(filename = paste0(Sro_ob27@project.name, "_2.png"), width = 10000, height = 4000, units = "px", res = 600)
ggplot(data = Sro_ob27@meta.data, aes(x = nFeature_RNA, y = MTpercent)) +
  geom_point(size = 2, color = 'blue') +
  labs(x = 'nFeature_RNA', y = 'perc. mito') +
  scale_x_log10() +
  geom_hline(yintercept = 4, color = 'red') + 
  geom_vline(xintercept = 800, color = 'red') +
  geom_vline(xintercept = 2000, color = 'red')
dev.off()


Sro_ob27=subset(Sro_ob27,subset=nFeature_RNA>800 & nFeature_RNA<2000 & MTpercent<4 & nCount_RNA>1500 & nCount_RNA<7000)
################################################################################ End Sro_ob27



################################################################################ Start Sro_ob28 
Sro_ob28 = readRDS("/Users/damianzeller/Desktop/Master_Thesis/Data/Part3/Donor_Seurat_Objects/seurat_object_28.rds")


png(filename = paste0(Sro_ob28 @project.name, "_1.png"), width = 10000, height = 4000, units = "px", res = 600)
ggplot(data = Sro_ob28 @meta.data, aes(x = nCount_RNA, y = MTpercent)) +
  geom_point(size = 2, color = 'blue') +
  labs(x = 'nCount_RNA', y = 'perc. mito') +
  scale_x_log10() +
  geom_hline(yintercept = 4.5, color = 'red') + 
  geom_vline(xintercept = 1800, color = 'red') +
  geom_vline(xintercept = 6000, color = 'red')
dev.off()


png(filename = paste0(Sro_ob28 @project.name, "_2.png"), width = 10000, height = 4000, units = "px", res = 600)
ggplot(data = Sro_ob28 @meta.data, aes(x = nFeature_RNA, y = MTpercent)) +
  geom_point(size = 2, color = 'blue') +
  labs(x = 'nFeature_RNA', y = 'perc. mito') +
  scale_x_log10() +
  geom_hline(yintercept = 4.5, color = 'red') + 
  geom_vline(xintercept = 1000, color = 'red') +
  geom_vline(xintercept = 1900, color = 'red')
dev.off()


Sro_ob28 =subset(Sro_ob28 ,subset=nFeature_RNA>1000 & nFeature_RNA<1900 & MTpercent<4.5 & nCount_RNA>1800 & nCount_RNA<6000)
################################################################################ End Sro_ob28 



################################################################################ Start Sro_ob29
Sro_ob29 = readRDS("/Users/damianzeller/Desktop/Master_Thesis/Data/Part3/Donor_Seurat_Objects/seurat_object_29.rds")


png(filename = paste0(Sro_ob29@project.name, "_1.png"), width = 10000, height = 4000, units = "px", res = 600)
ggplot(data = Sro_ob29@meta.data, aes(x = nCount_RNA, y = MTpercent)) +
  geom_point(size = 2, color = 'blue') +
  labs(x = 'nCount_RNA', y = 'perc. mito') +
  scale_x_log10() +
  geom_hline(yintercept = 6.5, color = 'red') + 
  geom_vline(xintercept = 1800, color = 'red') +
  geom_vline(xintercept = 5000, color = 'red')
dev.off()


png(filename = paste0(Sro_ob29@project.name, "_2.png"), width = 10000, height = 4000, units = "px", res = 600)
ggplot(data =Sro_ob29@meta.data, aes(x = nFeature_RNA, y = MTpercent)) +
  geom_point(size = 2, color = 'blue') +
  labs(x = 'nFeature_RNA', y = 'perc. mito') +
  scale_x_log10() +
  geom_hline(yintercept = 6.5, color = 'red') + 
  geom_vline(xintercept = 800, color = 'red') +
  geom_vline(xintercept = 1500, color = 'red')
dev.off()


Sro_ob29=subset(Sro_ob29,subset=nFeature_RNA>800 & nFeature_RNA<1500 & MTpercent<6.5 & nCount_RNA>1800 & nCount_RNA<5000)
################################################################################ End Sro_ob29



################################################################################ Start Sro_ob30
Sro_ob30 = readRDS("/Users/damianzeller/Desktop/Master_Thesis/Data/Part3/Donor_Seurat_Objects/seurat_object_30.rds")

png(filename = paste0(Sro_ob30@project.name, "_1.png"), width = 10000, height = 4000, units = "px", res = 600)
ggplot(data = Sro_ob30@meta.data, aes(x = nCount_RNA, y = MTpercent)) +
  geom_point(size = 2, color = 'blue') +
  labs(x = 'nCount_RNA', y = 'perc. mito') +
  scale_x_log10() +
  geom_hline(yintercept = 5, color = 'red') + 
  geom_vline(xintercept = 1900, color = 'red') +
  geom_vline(xintercept = 6000, color = 'red')
dev.off()


png(filename = paste0(Sro_ob30@project.name, "_2.png"), width = 10000, height = 4000, units = "px", res = 600)
ggplot(data = Sro_ob30@meta.data, aes(x = nFeature_RNA, y = MTpercent)) +
  geom_point(size = 2, color = 'blue') +
  labs(x = 'nFeature_RNA', y = 'perc. mito') +
  scale_x_log10() +
  geom_hline(yintercept = 5, color = 'red') + 
  geom_vline(xintercept = 800, color = 'red') +
  geom_vline(xintercept = 1900, color = 'red')
dev.off()


Sro_ob30=subset(Sro_ob30,subset=nFeature_RNA>800 & nFeature_RNA<1900 & MTpercent<5 & nCount_RNA>1900 & nCount_RNA<6000)
################################################################################ End Sro_ob30


################################################################################ Start Sro_ob31
Sro_ob31 = readRDS("/Users/damianzeller/Desktop/Master_Thesis/Data/Part3/Donor_Seurat_Objects/seurat_object_31.rds")


png(filename = paste0(Sro_ob31@project.name, "_1.png"), width = 10000, height = 4000, units = "px", res = 600)
ggplot(data = Sro_ob31@meta.data, aes(x = nCount_RNA, y = MTpercent)) +
  geom_point(size = 2, color = 'blue') +
  labs(x = 'nCount_RNA', y = 'perc. mito') +
  scale_x_log10() +
  geom_hline(yintercept = 6.5, color = 'red') + 
  geom_vline(xintercept = 1900, color = 'red') +
  geom_vline(xintercept = 5000, color = 'red')
dev.off()


png(filename = paste0(Sro_ob31@project.name, "_2.png"), width = 10000, height = 4000, units = "px", res = 600)
ggplot(data = Sro_ob31@meta.data, aes(x = nFeature_RNA, y = MTpercent)) +
  geom_point(size = 2, color = 'blue') +
  labs(x = 'nFeature_RNA', y = 'perc. mito') +
  scale_x_log10() +
  geom_hline(yintercept = 6.5, color = 'red') + 
  geom_vline(xintercept = 900, color = 'red') +
  geom_vline(xintercept = 1600, color = 'red')
dev.off()


Sro_ob31=subset(Sro_ob31,subset=nFeature_RNA>900 & nFeature_RNA<1600 & MTpercent<6.5 & nCount_RNA>1900 & nCount_RNA<5000)
################################################################################ End Sro_ob31



################################################################################ Start Sro_ob32
Sro_ob32 = readRDS("/Users/damianzeller/Desktop/Master_Thesis/Data/Part3/Donor_Seurat_Objects/seurat_object_32.rds")


png(filename = paste0(Sro_ob32@project.name, "_1.png"), width = 10000, height = 4000, units = "px", res = 600)
ggplot(data = Sro_ob32@meta.data, aes(x = nCount_RNA, y = MTpercent)) +
  geom_point(size = 2, color = 'blue') +
  labs(x = 'nCount_RNA', y = 'perc. mito') +
  scale_x_log10() +
  geom_hline(yintercept = 6, color = 'red') + 
  geom_vline(xintercept = 1850, color = 'red') +
  geom_vline(xintercept = 6000, color = 'red')
dev.off()


png(filename = paste0(Sro_ob32@project.name, "_2.png"), width = 10000, height = 4000, units = "px", res = 600)
ggplot(data = Sro_ob32@meta.data, aes(x = nFeature_RNA, y = MTpercent)) +
  geom_point(size = 2, color = 'blue') +
  labs(x = 'nFeature_RNA', y = 'perc. mito') +
  scale_x_log10() +
  geom_hline(yintercept = 6, color = 'red') + 
  geom_vline(xintercept = 800, color = 'red') +
  geom_vline(xintercept = 1800, color = 'red')
dev.off()


Sro_ob32=subset(Sro_ob32,subset=nFeature_RNA>800 & nFeature_RNA<1800 & MTpercent<6 & nCount_RNA>1850 & nCount_RNA<6000)
################################################################################ End Sro_ob32



################################################################################ Start Object merging and Cleanup
objs <- mget(ls(pattern = "^Sro_ob\\d+$"))


# Enforce numeric order
objs <- objs[order(as.integer(sub("^Sro_ob(\\d+)$", "\\1", names(objs))))]

project_ids <- vapply(objs, Project, FUN.VALUE = character(1))

merged_obj <- merge(
  x = objs[[1]],
  y = objs[-1],
  add.cell.ids = project_ids
)
#Sanity check
head(Cells(merged_obj))
table(sub("_[^_]+$", "", Cells(merged_obj)))[1:30]

#Rename type for consistency with other datasets
merged_obj@meta.data <- dplyr::rename(merged_obj@meta.data, disease = Type)

#Rename percentMT for consistency with other datasets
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


saveRDS(merged_obj, file = "/Users/damianzeller/Desktop/Master_Thesis/Data/Part3/after_integration.rds")

merged_obj[["RNA"]] <- JoinLayers(merged_obj[["RNA"]])
################################################################################ End integration


################################################################################ Start UMAP before integration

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


merged_obj <- FindNeighbors(merged_obj, reduction = "pca", dims = 1:30, graph.name = c("nn.unintegrated","snn.unintegrated"))

merged_obj <- FindClusters(merged_obj, graph.name = "snn.unintegrated",
                           resolution = 0.8, cluster.name = "clusters_unintegrated")

merged_obj <- RunUMAP(merged_obj, reduction = "pca", dims = 1:30, reduction.name = "umap.unintegrated")

setwd("/Users/damianzeller/Desktop/Master_Thesis/Data/Part3/Plots_Integration")

#To quickly switch between comparisons
Idents(merged_obj) <- "clusters_unintegrated"
levs <- levels(merged_obj)
levels(merged_obj) <- as.character(sort(as.numeric(levs)))

png(filename = "UMAP_before_integration_disease.png", width = 8000,height = 6000, units ="px", res = 600 )
DimPlot(merged_obj, reduction = "umap.unintegrated", group.by ="disease", shuffle = TRUE)
dev.off()

png(filename = "UMAP_before_integration_batch.png", width = 8000,height = 6000, units ="px", res = 600 )
DimPlot(merged_obj, reduction = "umap.unintegrated", group.by = "orig.ident", shuffle = TRUE)
dev.off()

png(filename = "UMAP_before_integration_donor.png", width = 8000,height = 6000, units ="px", res = 600 )
DimPlot(merged_obj, reduction = "umap.unintegrated", group.by = "Donor", shuffle = TRUE)
dev.off()

png(filename = "UMAP_before_integration_clusters_res_0.8.png", width = 8000,height = 6000, units ="px", res = 600 )
DimPlot(merged_obj, reduction = "umap.unintegrated",group.by = "ident",shuffle = TRUE, label = TRUE)
dev.off()

png(filename = "DotPlot_before_integration_res_0.8.png", width = 8000,height = 6000, units ="px", res = 600 )
DotPlot(merged_obj, features = panel_2, scale = FALSE)
dev.off()

png(filename = "FeaturePlot_before_integration.png", width = 8000,height = 6000, units ="px", res = 600 )
FeaturePlot(merged_obj, features = panel_2, reduction = "umap.unintegrated", ncol = 3)
dev.off()
################################################################################ End UMAP before integration



################################################################################ Start UMAP after integration
merged_obj <- FindNeighbors(merged_obj, reduction = "integrated.cca", dims = 1:30, graph.name = c("nn.integrated.cca","snn.integrated.cca"))
merged_obj <- FindClusters(merged_obj, graph.name = "snn.integrated.cca",
                           resolution = 0.8, cluster.name = "clusters_snn.integrated.cca")

merged_obj <- RunUMAP(merged_obj, reduction = "integrated.cca", dims = 1:30, reduction.name = "umap.integrated.cca")

#To quickly switch between comparisons
Idents(merged_obj) <- "clusters_snn.integrated.cca"
levs <- levels(merged_obj)
levels(merged_obj) <- as.character(sort(as.numeric(levs)))


png(filename = "UMAP_after_integration_disease.png", width = 8000,height = 6000, units ="px", res = 600 )
DimPlot(merged_obj, reduction = "umap.integrated.cca", group.by ="disease", shuffle = TRUE)
dev.off()

png(filename = "UMAP_after_integration_donor.png", width = 8000,height = 6000, units ="px", res = 600 )
DimPlot(merged_obj, reduction = "umap.integrated.cca", group.by ="Donor", shuffle = TRUE)
dev.off()

png(filename = "UMAP_after_integration_batch.png", width = 8000,height = 6000, units ="px", res = 600 )
DimPlot(merged_obj, reduction = "umap.integrated.cca", group.by = "orig.ident", shuffle = TRUE)
dev.off()

png(filename = "UMAP_after_integration_clusters_res_0.8.png", width = 8000,height = 6000, units ="px", res = 600 )
DimPlot(merged_obj, reduction = "umap.integrated.cca",group.by = "ident", shuffle = TRUE, label = TRUE)
dev.off()


png(filename = "DotPlot_after_integration_res_0.8.png", width = 12000,height = 6000, units ="px", res = 600 )
DotPlot(merged_obj, features = panel_2, scale = FALSE)
dev.off()

png(filename = "FeaturePlot_after_integration.png", width = 8000,height = 6000, units ="px", res = 600 )
FeaturePlot(merged_obj, features = panel_2, reduction = "umap.integrated.cca", ncol = 3)
dev.off()
################################################################################ End UMAP after integration


################################################################################ Start aligning metadata and deleting unnecessary data

#For safety
Idents(merged_obj) <- "clusters_snn.integrated.cca"


saveRDS(merged_obj, file = "/Users/damianzeller/Desktop/Master_Thesis/Data/Part3/all_done_CellAtlas.rds")

merged_obj@meta.data$Dataset = "GSE189040"

meta_keep <- c("orig.ident", "nCount_RNA", "nFeature_RNA","percent.mt","disease", "Dataset", "Donor")

counts <- GetAssayData(merged_obj, assay = "RNA", slot = "counts")
md <- merged_obj@meta.data
keep <- intersect(meta_keep, colnames(md))
md2 <- md[, keep, drop = FALSE]

if (!"orig.ident" %in% colnames(md2)) {
  stop("orig.ident is missing")
}

out <- CreateSeuratObject(
  counts = counts,
  meta.data = md2,
  project = merged_obj@project.name
)
################################################################################ End aligning metadata and deleting unnecessary data


################################################################################ Start saving patients in individual objects
out_dir <- "/Users/damianzeller/Desktop/Master_Thesis/Data/All_together/Individual_objects"

objs_by_patient <- SplitObject(out, split.by = "orig.ident")

# Order it for reproducibility
patient_ids <- sort(names(objs_by_patient))
objs_by_patient <- objs_by_patient[patient_ids]

for (name in names(objs_by_patient)){
  file_path = file.path(out_dir, paste0(name, ".rds"))
  saveRDS(objs_by_patient[name], file_path)
}




