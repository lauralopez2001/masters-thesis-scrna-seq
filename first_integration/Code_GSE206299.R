rm(list = ls(all.names = TRUE)) 
gc()

################################################################################ Start libraries
library(Seurat)
library(SeuratObject)
library(ggplot2)
library(dplyr)
set.seed(444)
################################################################################ End libraries


################################################################################ Start untar files, filter the matrices and save them in folders with the correct naming convention
in_dir  <- "/Users/damianzeller/Desktop/Master_Thesis/Data/Part2/GEX/GSE206299_RAW-3"
out_dir <- "/Users/damianzeller/Desktop/Master_Thesis/Data/Part2/GEX/GSE206299_unzipped"
dir.create(out_dir)

tar_files <- list.files(in_dir, pattern = "\\.(tar\\.gz|tgz)$", full.names = TRUE)

for (f in tar_files) {
  utils::untar(f, exdir = out_dir)
}
################################################################################ End untar files, filter the matrices and save them in folders with the correct naming convention

setwd("/Users/damianzeller/Desktop/Master_Thesis/Data/Part2/QC_Plots")

################################################################################ Start Thomas_MC_1 
data_dir <- "/Users/damianzeller/Desktop/Master_Thesis/Data/Part2/GEX/GSE206299_unzipped/channels/MC_1_Colon_555_CD45pos_5p_GEX/raw_feature_bc_matrix.h5"


raw_data <- Read10X_h5(data_dir)
seurat_obj_1 <- CreateSeuratObject(counts = raw_data, project = "Thomas_MC_1",min.cells=3,min.features=200)
seurat_obj_1[["MTpercent"]]=PercentageFeatureSet(seurat_obj_1,pattern = "^MT-")
seurat_obj_1$disease = "Healthy Control"
seurat_obj_1$donor = "Thomas_MC_1"

png(filename = "Thomas_MC_1_1.png",width = 10000,height=4000,units ="px",res = 600)
ggplot(data = seurat_obj_1@meta.data, aes(x = seurat_obj_1$nCount_RNA, y = seurat_obj_1$MTpercent)) +
  geom_point(size = 2, color = 'blue') +
  labs(x = 'nCount_RNA', y = 'perc. mito') +
  scale_x_log10() +
  geom_hline(yintercept = 60, color = 'red') + 
  geom_vline(xintercept = 400, color = 'red') +
  geom_vline(xintercept = 20000, color = 'red')
dev.off()


png(filename = "Thomas_MC_1_2.png",width = 10000,height=4000,units ="px",res = 600)
ggplot(data=seurat_obj_1@meta.data, aes(x=seurat_obj_1$nFeature_RNA, y=seurat_obj_1$MTpercent)) +
  geom_point(size=2, color = 'blue') +
  labs(x='nFeature_RNA', y='perc. mito') +
  scale_x_log10() +
  geom_hline(yintercept=60, color='red') + 
  geom_vline(xintercept=195, color='red') +
  geom_vline(xintercept=2000, color='red') 
dev.off()

seurat_obj_1=subset(seurat_obj_1,subset=nFeature_RNA>195 & nFeature_RNA<2000 & MTpercent<60 & nCount_RNA>400 & nCount_RNA<20000)
################################################################################ End Thomas_MC_1 



################################################################################ Start Thomas_MC_2_A 
data_dir <- "/Users/damianzeller/Desktop/Master_Thesis/Data/Part2/GEX/GSE206299_unzipped/channels/MC_2_Colon_576_CD45sort_5p_GEX_A/raw_feature_bc_matrix.h5"


raw_data <- Read10X_h5(data_dir)
seurat_obj_2 <- CreateSeuratObject(counts = raw_data, project = "Thomas_MC_2_A",min.cells=3,min.features=200)
seurat_obj_2[["MTpercent"]]=PercentageFeatureSet(seurat_obj_2,pattern = "^MT-")
seurat_obj_2$disease = "Healthy Control"
seurat_obj_2$donor = "Thomas_MC_2"

png(filename = "Thomas_MC_2_A_1.png",width = 10000,height=4000,units ="px",res = 600)
ggplot(data = seurat_obj_2@meta.data, aes(x = seurat_obj_2$nCount_RNA, y = seurat_obj_2$MTpercent)) +
  geom_point(size = 2, color = 'blue') +
  labs(x = 'nCount_RNA', y = 'perc. mito') +
  scale_x_log10() +
  geom_hline(yintercept = 30, color = 'red') + 
  geom_vline(xintercept = 600, color = 'red') +
  geom_vline(xintercept = 15000, color = 'red')
dev.off()


png(filename = "Thomas_MC_2_A_2.png",width = 10000,height=4000,units ="px",res = 600)
ggplot(data=seurat_obj_2@meta.data, aes(x=seurat_obj_2$nFeature_RNA, y=seurat_obj_2$MTpercent)) +
  geom_point(size=2, color = 'blue') +
  labs(x='nFeature_RNA', y='perc. mito') +
  scale_x_log10() +
  geom_hline(yintercept=30, color='red') + 
  geom_vline(xintercept=300, color='red') +
  geom_vline(xintercept=2700, color='red') 
dev.off()


seurat_obj_2=subset(seurat_obj_2,subset=nFeature_RNA>300 & nFeature_RNA<2700 & MTpercent<30 & nCount_RNA>600 & nCount_RNA<15000)
################################################################################ End Control Healthy MC_2_A 



################################################################################ Start Control Healthy MC_2_B
data_dir <- "/Users/damianzeller/Desktop/Master_Thesis/Data/Part2/GEX/GSE206299_unzipped/channels/MC_2_Colon_576_CD45sort_5p_GEX_B/raw_feature_bc_matrix.h5"


raw_data <- Read10X_h5(data_dir)
seurat_obj_3 <- CreateSeuratObject(counts = raw_data, project = "Thomas_MC_2_B",min.cells=3,min.features=200)
seurat_obj_3[["MTpercent"]]=PercentageFeatureSet(seurat_obj_3,pattern = "^MT-")
seurat_obj_3$disease = "Healthy Control"
seurat_obj_3$donor = "Thomas_MC_2"

png(filename = "Thomas_MC_2_B_1.png",width = 10000,height=4000,units ="px",res = 600)
ggplot(data = seurat_obj_3@meta.data, aes(x = seurat_obj_3$nCount_RNA, y = seurat_obj_3$MTpercent)) +
  geom_point(size = 2, color = 'blue') +
  labs(x = 'nCount_RNA', y = 'perc. mito') +
  scale_x_log10() +
  geom_hline(yintercept = 30, color = 'red') + 
  geom_vline(xintercept = 400, color = 'red') +
  geom_vline(xintercept = 15000, color = 'red')
dev.off()


png(filename = "Thomas_MC_2_B_2.png",width = 10000,height=4000,units ="px",res = 600)
ggplot(data=seurat_obj_3@meta.data, aes(x=seurat_obj_3$nFeature_RNA, y=seurat_obj_3$MTpercent)) +
  geom_point(size=2, color = 'blue') +
  labs(x='nFeature_RNA', y='perc. mito') +
  scale_x_log10() +
  geom_hline(yintercept=30, color='red') + 
  geom_vline(xintercept=300, color='red') +
  geom_vline(xintercept=2700, color='red') 
dev.off()


seurat_obj_3=subset(seurat_obj_3,subset=nFeature_RNA>300 & nFeature_RNA<2700 & MTpercent<30 & nCount_RNA>400 & nCount_RNA<15000)
################################################################################ End Control Healthy MC_2_B 



################################################################################ Start Control Healthy MC_9 
data_dir <- "/Users/damianzeller/Desktop/Master_Thesis/Data/Part2/GEX/GSE206299_unzipped/channels/MC_9_Colon_661_CD45sort_5p_GEX/raw_feature_bc_matrix.h5"


raw_data <- Read10X_h5(data_dir)
seurat_obj_4 <- CreateSeuratObject(counts = raw_data, project = "Thomas_MC_9",min.cells=3,min.features=200)
seurat_obj_4[["MTpercent"]]=PercentageFeatureSet(seurat_obj_4,pattern = "^MT-")
seurat_obj_4$disease = "Healthy Control"
seurat_obj_4$donor = "Thomas_MC_9"

png(filename = "Thomas_MC_9_1.png",width = 10000,height=4000,units ="px",res = 600)
ggplot(data = seurat_obj_4@meta.data, aes(x = seurat_obj_4$nCount_RNA, y = seurat_obj_4$MTpercent)) +
  geom_point(size = 2, color = 'blue') +
  labs(x = 'nCount_RNA', y = 'perc. mito') +
  scale_x_log10() +
  geom_hline(yintercept = 30, color = 'red') + 
  geom_vline(xintercept = 280, color = 'red') +
  geom_vline(xintercept = 8000, color = 'red')
dev.off()


png(filename = "Thomas_MC_9_2.png",width = 10000,height=4000,units ="px",res = 600)
ggplot(data=seurat_obj_4@meta.data, aes(x=seurat_obj_4$nFeature_RNA, y=seurat_obj_4$MTpercent)) +
  geom_point(size=2, color = 'blue') +
  labs(x='nFeature_RNA', y='perc. mito') +
  scale_x_log10() +
  geom_hline(yintercept=30, color='red') + 
  geom_vline(xintercept=190, color='red') +
  geom_vline(xintercept=2500, color='red') 
dev.off()


seurat_obj_4=subset(seurat_obj_4,subset=nFeature_RNA>190 & nFeature_RNA<2500 & MTpercent<30 & nCount_RNA>280 & nCount_RNA<8000)
################################################################################ End Control Healthy MC_9 



################################################################################ Start Control Healthy SIC_13
data_dir <- "/Users/damianzeller/Desktop/Master_Thesis/Data/Part2/GEX/GSE206299_unzipped/channels/SIC_13_Colon_78_CD45sort_5p_GEX/raw_feature_bc_matrix.h5"


raw_data <- Read10X_h5(data_dir)
seurat_obj_5 <- CreateSeuratObject(counts = raw_data, project = "Thomas_SIC_13",min.cells=3,min.features=200)
seurat_obj_5[["MTpercent"]]=PercentageFeatureSet(seurat_obj_5,pattern = "^MT-")
seurat_obj_5$disease = "Healthy Control"
seurat_obj_5$donor = "Thomas_SIC_13"

png(filename = "Thomas_SIC_13_1.png",width = 10000,height=4000,units ="px",res = 600)
ggplot(data = seurat_obj_5@meta.data, aes(x = seurat_obj_5$nCount_RNA, y = seurat_obj_5$MTpercent)) +
  geom_point(size = 2, color = 'blue') +
  labs(x = 'nCount_RNA', y = 'perc. mito') +
  scale_x_log10() +
  geom_hline(yintercept = 25, color = 'red') + 
  geom_vline(xintercept = 2000, color = 'red') +
  geom_vline(xintercept = 6000, color = 'red')
dev.off()


png(filename = "Thomas_SIC_13_2.png",width = 10000,height=4000,units ="px",res = 600)
ggplot(data=seurat_obj_5@meta.data, aes(x=seurat_obj_5$nFeature_RNA, y=seurat_obj_5$MTpercent)) +
  geom_point(size=2, color = 'blue') +
  labs(x='nFeature_RNA', y='perc. mito') +
  scale_x_log10() +
  geom_hline(yintercept=25, color='red') + 
  geom_vline(xintercept=1000, color='red') +
  geom_vline(xintercept=2300, color='red') 
dev.off()


seurat_obj_5=subset(seurat_obj_5,subset=nFeature_RNA>1000 & nFeature_RNA<2300 & MTpercent<25 & nCount_RNA>200 & nCount_RNA<6000)
################################################################################ End Control Healthy SIC_13 



################################################################################ Start Control Healthy SIC_186 
data_dir <- "/Users/damianzeller/Desktop/Master_Thesis/Data/Part2/GEX/GSE206299_unzipped/channels/SIC_186_Colon_584_CD45sort_5p_GEX/raw_feature_bc_matrix.h5"


raw_data <- Read10X_h5(data_dir)
seurat_obj_6 <- CreateSeuratObject(counts = raw_data, project = "Thomas_SIC_186",min.cells=3,min.features=200)
seurat_obj_6[["MTpercent"]]=PercentageFeatureSet(seurat_obj_6,pattern = "^MT-")
seurat_obj_6$disease = "Healthy Control"
seurat_obj_6$donor = "Thomas_SIC_186"

png(filename = "Thomas_SIC_186_1.png",width = 10000,height=4000,units ="px",res = 600)
ggplot(data = seurat_obj_6@meta.data, aes(x = seurat_obj_6$nCount_RNA, y = seurat_obj_6$MTpercent)) +
  geom_point(size = 2, color = 'blue') +
  labs(x = 'nCount_RNA', y = 'perc. mito') +
  scale_x_log10() +
  geom_hline(yintercept = 20, color = 'red') + 
  geom_vline(xintercept = 1000, color = 'red') +
  geom_vline(xintercept = 18000, color = 'red')
dev.off()


png(filename = "Thomas_SIC_186_2.png",width = 10000,height=4000,units ="px",res = 600)
ggplot(data=seurat_obj_6@meta.data, aes(x=seurat_obj_6$nFeature_RNA, y=seurat_obj_6$MTpercent)) +
  geom_point(size=2, color = 'blue') +
  labs(x='nFeature_RNA', y='perc. mito') +
  scale_x_log10() +
  geom_hline(yintercept=20, color='red') + 
  geom_vline(xintercept=400, color='red') +
  geom_vline(xintercept=2300, color='red') 
dev.off()


seurat_obj_6=subset(seurat_obj_6,subset=nFeature_RNA>400 & nFeature_RNA<2300 & MTpercent<20 & nCount_RNA>1000 & nCount_RNA<18000)
################################################################################ End Control Healthy SIC_186 



################################################################################ Start Control Healthy SIC_187
data_dir <- "/Users/damianzeller/Desktop/Master_Thesis/Data/Part2/GEX/GSE206299_unzipped/channels/SIC_187_Colon_584_CD45sort_5p_GEX/raw_feature_bc_matrix.h5"


raw_data <- Read10X_h5(data_dir)
seurat_obj_7 <- CreateSeuratObject(counts = raw_data, project = "Thomas_SIC_187",min.cells=3,min.features=200)
seurat_obj_7[["MTpercent"]]=PercentageFeatureSet(seurat_obj_7,pattern = "^MT-")
seurat_obj_7$disease = "Healthy Control"
seurat_obj_7$donor = "Thomas_SIC_187"

png(filename = "Thomas_SIC_187_1.png",width = 10000,height=4000,units ="px",res = 600)
ggplot(data = seurat_obj_7@meta.data, aes(x = seurat_obj_7$nCount_RNA, y = seurat_obj_7$MTpercent)) +
  geom_point(size = 2, color = 'blue') +
  labs(x = 'nCount_RNA', y = 'perc. mito') +
  scale_x_log10() +
  geom_hline(yintercept = 20, color = 'red') + 
  geom_vline(xintercept = 600, color = 'red') +
  geom_vline(xintercept = 15000, color = 'red')
dev.off()


png(filename = "Thomas_SIC_187_2.png",width = 10000,height=4000,units ="px",res = 600)
ggplot(data=seurat_obj_7@meta.data, aes(x=seurat_obj_7$nFeature_RNA, y=seurat_obj_7$MTpercent)) +
  geom_point(size=2, color = 'blue') +
  labs(x='nFeature_RNA', y='perc. mito') +
  scale_x_log10() +
  geom_hline(yintercept=20, color='red') + 
  geom_vline(xintercept=300, color='red') +
  geom_vline(xintercept=2000, color='red') 
dev.off()


seurat_obj_7=subset(seurat_obj_7,subset=nFeature_RNA>300 & nFeature_RNA<2000 & MTpercent<20 & nCount_RNA>600 & nCount_RNA<15000)
################################################################################ End Control Healthy SIC_187 



################################################################################ Start Control Healthy SIC_188_A 
data_dir <- "/Users/damianzeller/Desktop/Master_Thesis/Data/Part2/GEX/GSE206299_unzipped/channels/SIC_188_Colon_585_CD45sort_5p_GEX_A/raw_feature_bc_matrix.h5"


raw_data <- Read10X_h5(data_dir)
seurat_obj_8 <- CreateSeuratObject(counts = raw_data, project = "Thomas_SIC_188",min.cells=3,min.features=200)
seurat_obj_8[["MTpercent"]]=PercentageFeatureSet(seurat_obj_8,pattern = "^MT-")
seurat_obj_8$disease = "Healthy Control"
seurat_obj_8$donor = "Thomas_SIC_188"

png(filename = "Thomas_SIC_188_A_1.png",width = 10000,height=4000,units ="px",res = 600)
ggplot(data = seurat_obj_8@meta.data, aes(x = seurat_obj_8$nCount_RNA, y = seurat_obj_8$MTpercent)) +
  geom_point(size = 2, color = 'blue') +
  labs(x = 'nCount_RNA', y = 'perc. mito') +
  scale_x_log10() +
  geom_hline(yintercept = 20, color = 'red') + 
  geom_vline(xintercept = 800, color = 'red') +
  geom_vline(xintercept = 15000, color = 'red')
dev.off()


png(filename = "Thomas_SIC_188_A_2.png",width = 10000,height=4000,units ="px",res = 600)
ggplot(data=seurat_obj_8@meta.data, aes(x=seurat_obj_8$nFeature_RNA, y=seurat_obj_8$MTpercent)) +
  geom_point(size=2, color = 'blue') +
  labs(x='nFeature_RNA', y='perc. mito') +
  scale_x_log10() +
  geom_hline(yintercept=20, color='red') + 
  geom_vline(xintercept=400, color='red') +
  geom_vline(xintercept=2000, color='red') 
dev.off()


seurat_obj_8=subset(seurat_obj_8,subset=nFeature_RNA>400 & nFeature_RNA<2000 & MTpercent<20 & nCount_RNA>800 & nCount_RNA<15000)
################################################################################ End Control Healthy SIC_188_A 



################################################################################ Start Control Healthy SIC_188_B 
data_dir <- "/Users/damianzeller/Desktop/Master_Thesis/Data/Part2/GEX/GSE206299_unzipped/channels/SIC_188_Colon_585_CD45sort_5p_GEX_B/raw_feature_bc_matrix.h5"


raw_data <- Read10X_h5(data_dir)
seurat_obj_9 <- CreateSeuratObject(counts = raw_data, project = "Thomas_SIC_188_B",min.cells=3,min.features=200)
seurat_obj_9[["MTpercent"]]=PercentageFeatureSet(seurat_obj_9,pattern = "^MT-")
seurat_obj_9$disease = "Healthy Control"
seurat_obj_9$donor = "Thomas_SIC_188"

png(filename = "Thomas_SIC_188_B_1.png",width = 10000,height=4000,units ="px",res = 600)
ggplot(data = seurat_obj_9@meta.data, aes(x = seurat_obj_9$nCount_RNA, y = seurat_obj_9$MTpercent)) +
  geom_point(size = 2, color = 'blue') +
  labs(x = 'nCount_RNA', y = 'perc. mito') +
  scale_x_log10() +
  geom_hline(yintercept = 23, color = 'red') + 
  geom_vline(xintercept = 700, color = 'red') +
  geom_vline(xintercept = 15000, color = 'red')
dev.off()


png(filename = "Thomas_SIC_188_B_2.png",width = 10000,height=4000,units ="px",res = 600)
ggplot(data=seurat_obj_9@meta.data, aes(x=seurat_obj_9$nFeature_RNA, y=seurat_obj_9$MTpercent)) +
  geom_point(size=2, color = 'blue') +
  labs(x='nFeature_RNA', y='perc. mito') +
  scale_x_log10() +
  geom_hline(yintercept=23, color='red') + 
  geom_vline(xintercept=300, color='red') +
  geom_vline(xintercept=2000, color='red') 
dev.off()


seurat_obj_9=subset(seurat_obj_9,subset=nFeature_RNA>300 & nFeature_RNA<2000 & MTpercent<23 & nCount_RNA>700 & nCount_RNA<15000)
################################################################################ End Control Healthy SIC_188_B 



################################################################################ Start Control Healthy SIC_612_A 
data_dir <- "/Users/damianzeller/Desktop/Master_Thesis/Data/Part2/GEX/GSE206299_unzipped/channels/SIC_196_Colon_612_CD45sort_5p_GEX_A/raw_feature_bc_matrix.h5"


raw_data <- Read10X_h5(data_dir)
seurat_obj_10 <- CreateSeuratObject(counts = raw_data, project = "Thomas_SIC_196_A",min.cells=3,min.features=200)
seurat_obj_10[["MTpercent"]]=PercentageFeatureSet(seurat_obj_10,pattern = "^MT-")
seurat_obj_10$disease = "Healthy Control"
seurat_obj_10$donor = "Thomas_SIC_196"

png(filename = "Thomas_SIC_196_A_1.png",width = 10000,height=4000,units ="px",res = 600)
ggplot(data = seurat_obj_10@meta.data, aes(x = seurat_obj_10$nCount_RNA, y = seurat_obj_10$MTpercent)) +
  geom_point(size = 2, color = 'blue') +
  labs(x = 'nCount_RNA', y = 'perc. mito') +
  scale_x_log10() +
  geom_hline(yintercept = 25, color = 'red') + 
  geom_vline(xintercept = 500, color = 'red') +
  geom_vline(xintercept = 14000, color = 'red')
dev.off()


png(filename = "Thomas_SIC_196_A_2.png",width = 10000,height=4000,units ="px",res = 600)
ggplot(data=seurat_obj_10@meta.data, aes(x=seurat_obj_10$nFeature_RNA, y=seurat_obj_10$MTpercent)) +
  geom_point(size=2, color = 'blue') +
  labs(x='nFeature_RNA', y='perc. mito') +
  scale_x_log10() +
  geom_hline(yintercept=25, color='red') + 
  geom_vline(xintercept=300, color='red') +
  geom_vline(xintercept=1800, color='red') 
dev.off()


seurat_obj_10=subset(seurat_obj_10,subset=nFeature_RNA>300 & nFeature_RNA<1800 & MTpercent<25 & nCount_RNA>500 & nCount_RNA<14000)
################################################################################ End Control Healthy SIC_612_A 



################################################################################ Start Control Healthy SIC_612_B
data_dir <- "/Users/damianzeller/Desktop/Master_Thesis/Data/Part2/GEX/GSE206299_unzipped/channels/SIC_196_Colon_612_CD45sort_5p_GEX_B/raw_feature_bc_matrix.h5"


raw_data <- Read10X_h5(data_dir)
seurat_obj_11 <- CreateSeuratObject(counts = raw_data, project = "Thomas_SIC_196_B",min.cells=3,min.features=200)
seurat_obj_11[["MTpercent"]]=PercentageFeatureSet(seurat_obj_11,pattern = "^MT-")
seurat_obj_11$disease = "Healthy Control"
seurat_obj_11$donor = "Thomas_SIC_196"

png(filename = "Thomas_SIC_196_B_1.png",width = 10000,height=4000,units ="px",res = 600)
ggplot(data = seurat_obj_11@meta.data, aes(x = seurat_obj_11$nCount_RNA, y = seurat_obj_11$MTpercent)) +
  geom_point(size = 2, color = 'blue') +
  labs(x = 'nCount_RNA', y = 'perc. mito') +
  scale_x_log10() +
  geom_hline(yintercept = 25, color = 'red') + 
  geom_vline(xintercept = 400, color = 'red') +
  geom_vline(xintercept = 14000, color = 'red')
dev.off()


png(filename = "Thomas_SIC_196_B_2.png",width = 10000,height=4000,units ="px",res = 600)
ggplot(data=seurat_obj_11@meta.data, aes(x=seurat_obj_11$nFeature_RNA, y=seurat_obj_11$MTpercent)) +
  geom_point(size=2, color = 'blue') +
  labs(x='nFeature_RNA', y='perc. mito') +
  scale_x_log10() +
  geom_hline(yintercept=25, color='red') + 
  geom_vline(xintercept=250, color='red') +
  geom_vline(xintercept=1800, color='red') 
dev.off()


seurat_obj_11=subset(seurat_obj_11,subset=nFeature_RNA>150 & nFeature_RNA<1800 & MTpercent<25 & nCount_RNA>400 & nCount_RNA<14000)
################################################################################ End Control Healthy SIC_612_B 



################################################################################ Start Control - On ICI Therapy SIC_109 
data_dir <- "/Users/damianzeller/Desktop/Master_Thesis/Data/Part2/GEX/GSE206299_unzipped/channels/SIC_109_Colon_368_CD45pos_5p_GEX/raw_feature_bc_matrix.h5"


raw_data <- Read10X_h5(data_dir)
seurat_obj_12 <- CreateSeuratObject(counts = raw_data, project = "Thomas_SIC_109",min.cells=3,min.features=200)
seurat_obj_12[["MTpercent"]]=PercentageFeatureSet(seurat_obj_12,pattern = "^MT-")
seurat_obj_12$disease = "CPI no colitis"
seurat_obj_12$donor = "Thomas_SIC_109"

png(filename = "Thomas_SIC_109_1.png",width = 10000,height=4000,units ="px",res = 600)
ggplot(data = seurat_obj_12@meta.data, aes(x = seurat_obj_12$nCount_RNA, y = seurat_obj_12$MTpercent)) +
  geom_point(size = 2, color = 'blue') +
  labs(x = 'nCount_RNA', y = 'perc. mito') +
  scale_x_log10() +
  geom_hline(yintercept = 47, color = 'red') + 
  geom_vline(xintercept = 500, color = 'red') +
  geom_vline(xintercept = 6000, color = 'red')
dev.off()


png(filename = "Thomas_SIC_109_2.png",width = 10000,height=4000,units ="px",res = 600)
ggplot(data=seurat_obj_12@meta.data, aes(x=seurat_obj_12$nFeature_RNA, y=seurat_obj_12$MTpercent)) +
  geom_point(size=2, color = 'blue') +
  labs(x='nFeature_RNA', y='perc. mito') +
  scale_x_log10() +
  geom_hline(yintercept=47, color='red') + 
  geom_vline(xintercept=240, color='red') +
  geom_vline(xintercept=1600, color='red') 
dev.off()


seurat_obj_12=subset(seurat_obj_12,subset=nFeature_RNA>240 & nFeature_RNA<1600 & MTpercent<47 & nCount_RNA>500 & nCount_RNA<6000)
################################################################################ End Control - On ICI Therapy SIC_109 



################################################################################ Start Control - On ICI Therapy SIC_172 
data_dir <- "/Users/damianzeller/Desktop/Master_Thesis/Data/Part2/GEX/GSE206299_unzipped/channels/SIC_172_Colon_529_CD45sort_5p_GEX/raw_feature_bc_matrix.h5"


raw_data <- Read10X_h5(data_dir)
seurat_obj_13 <- CreateSeuratObject(counts = raw_data, project = "Thomas_SIC_172",min.cells=3,min.features=200)
seurat_obj_13[["MTpercent"]]=PercentageFeatureSet(seurat_obj_13,pattern = "^MT-")
seurat_obj_13$disease = "CPI no colitis"
seurat_obj_13$donor = "Thomas_SIC_172"

png(filename = "Thomas_SIC_172_1.png",width = 10000,height=4000,units ="px",res = 600)
ggplot(data = seurat_obj_13@meta.data, aes(x = seurat_obj_13$nCount_RNA, y = seurat_obj_13$MTpercent)) +
  geom_point(size = 2, color = 'blue') +
  labs(x = 'nCount_RNA', y = 'perc. mito') +
  scale_x_log10() +
  geom_hline(yintercept = 20, color = 'red') + 
  geom_vline(xintercept = 1000, color = 'red') +
  geom_vline(xintercept = 10000, color = 'red')
dev.off()


png(filename = "Thomas_SIC_172_2.png",width = 10000,height=4000,units ="px",res = 600)
ggplot(data=seurat_obj_13@meta.data, aes(x=seurat_obj_13$nFeature_RNA, y=seurat_obj_13$MTpercent)) +
  geom_point(size=2, color = 'blue') +
  labs(x='nFeature_RNA', y='perc. mito') +
  scale_x_log10() +
  geom_hline(yintercept=20, color='red') + 
  geom_vline(xintercept=600, color='red') +
  geom_vline(xintercept=2900, color='red') 
dev.off()


seurat_obj_13=subset(seurat_obj_13,subset=nFeature_RNA>600 & nFeature_RNA<2900 & MTpercent<20 & nCount_RNA>1000 & nCount_RNA<10000)
################################################################################ End Control - On ICI Therapy SIC_172 


################################################################################ Start Control - On ICI Therapy SIC_31 
data_dir <- "/Users/damianzeller/Desktop/Master_Thesis/Data/Part2/GEX/GSE206299_unzipped/channels/SIC_31_Colon_128_CD45sort_5p_GEX/raw_feature_bc_matrix.h5"


raw_data <- Read10X_h5(data_dir)
seurat_obj_15 <- CreateSeuratObject(counts = raw_data, project = "Thomas_SIC_31",min.cells=3,min.features=200)
seurat_obj_15[["MTpercent"]]=PercentageFeatureSet(seurat_obj_15,pattern = "^MT-")
seurat_obj_15$disease = "CPI no colitis"
seurat_obj_15$donor = "Thomas_SIC_31"

png(filename = "Thomas_SIC_31_1.png",width = 10000,height=4000,units ="px",res = 600)
ggplot(data = seurat_obj_15@meta.data, aes(x = seurat_obj_15$nCount_RNA, y = seurat_obj_15$MTpercent)) +
  geom_point(size = 2, color = 'blue') +
  labs(x = 'nCount_RNA', y = 'perc. mito') +
  scale_x_log10() +
  geom_hline(yintercept = 18, color = 'red') + 
  geom_vline(xintercept = 900, color = 'red') +
  geom_vline(xintercept = 7000, color = 'red')
dev.off()


png(filename = "Thomas_SIC_31_2.png",width = 10000,height=4000,units ="px",res = 600)
ggplot(data=seurat_obj_15@meta.data, aes(x=seurat_obj_15$nFeature_RNA, y=seurat_obj_15$MTpercent)) +
  geom_point(size=2, color = 'blue') +
  labs(x='nFeature_RNA', y='perc. mito') +
  scale_x_log10() +
  geom_hline(yintercept=18, color='red') + 
  geom_vline(xintercept=550, color='red') +
  geom_vline(xintercept=2400, color='red') 
dev.off()


seurat_obj_15=subset(seurat_obj_15,subset=nFeature_RNA>550 & nFeature_RNA<2400 & MTpercent<18 & nCount_RNA>900 & nCount_RNA<7000)
################################################################################ End Control - On ICI Therapy SIC_31




################################################################################ Start Control - On ICI Therapy SIC_94
data_dir <- "/Users/damianzeller/Desktop/Master_Thesis/Data/Part2/GEX/GSE206299_unzipped/channels/SIC_94_Colon_340_CD45pos_5p_GEX/raw_feature_bc_matrix.h5"


raw_data <- Read10X_h5(data_dir)
seurat_obj_16 <- CreateSeuratObject(counts = raw_data, project = "Thomas_SIC_94",min.cells=3,min.features=200)
seurat_obj_16[["MTpercent"]]=PercentageFeatureSet(seurat_obj_16,pattern = "^MT-")
seurat_obj_16$disease = "CPI no colitis"
seurat_obj_16$donor = "Thomas_SIC_94"

png(filename = "Thomas_SIC_94_1.png",width = 10000,height=4000,units ="px",res = 600)
ggplot(data = seurat_obj_16@meta.data, aes(x = seurat_obj_16$nCount_RNA, y = seurat_obj_16$MTpercent)) +
  geom_point(size = 2, color = 'blue') +
  labs(x = 'nCount_RNA', y = 'perc. mito') +
  scale_x_log10() +
  geom_hline(yintercept = 40, color = 'red') + 
  geom_vline(xintercept = 400, color = 'red') +
  geom_vline(xintercept = 3000, color = 'red')
dev.off()


png(filename = "Thomas_SIC_94_2.png",width = 10000,height=4000,units ="px",res = 600)
ggplot(data=seurat_obj_16@meta.data, aes(x=seurat_obj_16$nFeature_RNA, y=seurat_obj_16$MTpercent)) +
  geom_point(size=2, color = 'blue') +
  labs(x='nFeature_RNA', y='perc. mito') +
  scale_x_log10() +
  geom_hline(yintercept=40, color='red') + 
  geom_vline(xintercept=210, color='red') +
  geom_vline(xintercept=1000, color='red') 
dev.off()


seurat_obj_16=subset(seurat_obj_16,subset=nFeature_RNA>210 & nFeature_RNA<1000 & MTpercent<40 & nCount_RNA>400 & nCount_RNA<3000)
################################################################################ End Control - On ICI Therapy SIC_94



################################################################################ Start irColitis Case SIC_100
data_dir <- "/Users/damianzeller/Desktop/Master_Thesis/Data/Part2/GEX/GSE206299_unzipped/channels/SIC_100_Colon_332_CD45sort_5p_GEX/raw_feature_bc_matrix.h5"


raw_data <- Read10X_h5(data_dir)
seurat_obj_17 <- CreateSeuratObject(counts = raw_data, project = "Thomas_SIC_100",min.cells=3,min.features=200)
seurat_obj_17[["MTpercent"]]=PercentageFeatureSet(seurat_obj_17,pattern = "^MT-")
seurat_obj_17$disease = "CPI colitis"
seurat_obj_17$donor = "Thomas_SIC_100"

png(filename = "Thomas_SIC_100_1.png",width = 10000,height=4000,units ="px",res = 600)
ggplot(data = seurat_obj_17@meta.data, aes(x = seurat_obj_17$nCount_RNA, y = seurat_obj_17$MTpercent)) +
  geom_point(size = 2, color = 'blue') +
  labs(x = 'nCount_RNA', y = 'perc. mito') +
  scale_x_log10() +
  geom_hline(yintercept = 20, color = 'red') + 
  geom_vline(xintercept = 500, color = 'red') +
  geom_vline(xintercept = 10000, color = 'red')
dev.off()


png(filename = "Thomas_SIC_100_2.png",width = 10000,height=4000,units ="px",res = 600)
ggplot(data=seurat_obj_17@meta.data, aes(x=seurat_obj_17$nFeature_RNA, y=seurat_obj_17$MTpercent)) +
  geom_point(size=2, color = 'blue') +
  labs(x='nFeature_RNA', y='perc. mito') +
  scale_x_log10() +
  geom_hline(yintercept=20, color='red') + 
  geom_vline(xintercept=400, color='red') +
  geom_vline(xintercept=3000, color='red') 
dev.off()


seurat_obj_17=subset(seurat_obj_17,subset=nFeature_RNA>400 & nFeature_RNA<3000 & MTpercent<20 & nCount_RNA>500 & nCount_RNA<10000)
################################################################################ End irColitis Case SIC_100 




################################################################################ Start irColitis Case SIC_121 
data_dir <- "/Users/damianzeller/Desktop/Master_Thesis/Data/Part2/GEX/GSE206299_unzipped/channels/SIC_121_Colon_382_CD45pos_5p_GEX/raw_feature_bc_matrix.h5"


raw_data <- Read10X_h5(data_dir)
seurat_obj_18 <- CreateSeuratObject(counts = raw_data, project = "Thomas_SIC_121",min.cells=3,min.features=200)
seurat_obj_18[["MTpercent"]]=PercentageFeatureSet(seurat_obj_18,pattern = "^MT-")
seurat_obj_18$disease = "CPI colitis"
seurat_obj_18$donor = "Thomas_SIC_121"

png(filename = "Thomas_SIC_121_1.png",width = 10000,height=4000,units ="px",res = 600)
ggplot(data = seurat_obj_18@meta.data, aes(x = seurat_obj_18$nCount_RNA, y = seurat_obj_18$MTpercent)) +
  geom_point(size = 2, color = 'blue') +
  labs(x = 'nCount_RNA', y = 'perc. mito') +
  scale_x_log10() +
  geom_hline(yintercept = 25, color = 'red') + 
  geom_vline(xintercept = 300, color = 'red') +
  geom_vline(xintercept = 20000, color = 'red')
dev.off()


png(filename = "Thomas_SIC_121_2.png",width = 10000,height=4000,units ="px",res = 600)
ggplot(data=seurat_obj_18@meta.data, aes(x=seurat_obj_18$nFeature_RNA, y=seurat_obj_18$MTpercent)) +
  geom_point(size=2, color = 'blue') +
  labs(x='nFeature_RNA', y='perc. mito') +
  scale_x_log10() +
  geom_hline(yintercept=25, color='red') + 
  geom_vline(xintercept=205, color='red') +
  geom_vline(xintercept=4000, color='red') 
dev.off()


seurat_obj_18=subset(seurat_obj_18,subset=nFeature_RNA>205 & nFeature_RNA<4000 & MTpercent<25 & nCount_RNA>300 & nCount_RNA<20000)
################################################################################ End irColitis Case SIC_121 



################################################################################ Start irColitis Case SIC_126
data_dir <- "/Users/damianzeller/Desktop/Master_Thesis/Data/Part2/GEX/GSE206299_unzipped/channels/SIC_126_Colon_398_CD45pos_5p_GEX/raw_feature_bc_matrix.h5"


raw_data <- Read10X_h5(data_dir)
seurat_obj_19 <- CreateSeuratObject(counts = raw_data, project = "Thomas_SIC_126",min.cells=3,min.features=200)
seurat_obj_19[["MTpercent"]]=PercentageFeatureSet(seurat_obj_19,pattern = "^MT-")
seurat_obj_19$disease = "CPI colitis"
seurat_obj_19$donor = "Thomas_SIC_126"

png(filename = "Thomas_SIC_126_1.png",width = 10000,height=4000,units ="px",res = 600)
ggplot(data = seurat_obj_19@meta.data, aes(x = seurat_obj_19$nCount_RNA, y = seurat_obj_19$MTpercent)) +
  geom_point(size = 2, color = 'blue') +
  labs(x = 'nCount_RNA', y = 'perc. mito') +
  scale_x_log10() +
  geom_hline(yintercept = 20, color = 'red') + 
  geom_vline(xintercept = 350, color = 'red') +
  geom_vline(xintercept = 23000, color = 'red')
dev.off()


png(filename = "Thomas_SIC_126_2.png",width = 10000,height=4000,units ="px",res = 600)
ggplot(data=seurat_obj_19@meta.data, aes(x=seurat_obj_19$nFeature_RNA, y=seurat_obj_19$MTpercent)) +
  geom_point(size=2, color = 'blue') +
  labs(x='nFeature_RNA', y='perc. mito') +
  scale_x_log10() +
  geom_hline(yintercept=20, color='red') + 
  geom_vline(xintercept=205, color='red') +
  geom_vline(xintercept=3500, color='red') 
dev.off()


seurat_obj_19=subset(seurat_obj_19,subset=nFeature_RNA>205 & nFeature_RNA<3500 & MTpercent<20 & nCount_RNA>350 & nCount_RNA<23000)
################################################################################ End irColitis Case SIC_126 




################################################################################ Start irColitis Case SIC_134 
data_dir <- "/Users/damianzeller/Desktop/Master_Thesis/Data/Part2/GEX/GSE206299_unzipped/channels/SIC_134_Colon_417_CD45pos_5p_GEX/raw_feature_bc_matrix.h5"


raw_data <- Read10X_h5(data_dir)
seurat_obj_20 <- CreateSeuratObject(counts = raw_data, project = "Thomas_SIC_134",min.cells=3,min.features=200)
seurat_obj_20[["MTpercent"]]=PercentageFeatureSet(seurat_obj_20,pattern = "^MT-")
seurat_obj_20$disease = "CPI colitis"
seurat_obj_20$donor = "Thomas_SIC_134"

png(filename = "Thomas_SIC_134_1.png",width = 10000,height=4000,units ="px",res = 600)
ggplot(data = seurat_obj_20@meta.data, aes(x = seurat_obj_20$nCount_RNA, y = seurat_obj_20$MTpercent)) +
  geom_point(size = 2, color = 'blue') +
  labs(x = 'nCount_RNA', y = 'perc. mito') +
  scale_x_log10() +
  geom_hline(yintercept = 18, color = 'red') + 
  geom_vline(xintercept = 1000, color = 'red') +
  geom_vline(xintercept = 20000, color = 'red')
dev.off()


png(filename = "Thomas_SIC_134_2.png",width = 10000,height=4000,units ="px",res = 600)
ggplot(data=seurat_obj_20@meta.data, aes(x=seurat_obj_20$nFeature_RNA, y=seurat_obj_20$MTpercent)) +
  geom_point(size=2, color = 'blue') +
  labs(x='nFeature_RNA', y='perc. mito') +
  scale_x_log10() +
  geom_hline(yintercept=18, color='red') + 
  geom_vline(xintercept=205, color='red') +
  geom_vline(xintercept=2500, color='red') 
dev.off()


seurat_obj_20=subset(seurat_obj_20,subset=nFeature_RNA>205 & nFeature_RNA<2500 & MTpercent<18 & nCount_RNA>1000 & nCount_RNA<20000)
################################################################################ End irColitis Case SIC_134 




################################################################################ Start irColitis Case SIC_140 
data_dir <- "/Users/damianzeller/Desktop/Master_Thesis/Data/Part2/GEX/GSE206299_unzipped/channels/SIC_140_Colon_441_CD45sort_5p_GEX/raw_feature_bc_matrix.h5"


raw_data <- Read10X_h5(data_dir)
seurat_obj_21 <- CreateSeuratObject(counts = raw_data, project = "Thomas_SIC_140",min.cells=3,min.features=200)
seurat_obj_21[["MTpercent"]]=PercentageFeatureSet(seurat_obj_21,pattern = "^MT-")
seurat_obj_21$disease = "CPI colitis"
seurat_obj_21$donor = "Thomas_SIC_140"

png(filename = "Thomas_SIC_140_1.png",width = 10000,height=4000,units ="px",res = 600)
ggplot(data = seurat_obj_21@meta.data, aes(x = seurat_obj_21$nCount_RNA, y = seurat_obj_21$MTpercent)) +
  geom_point(size = 2, color = 'blue') +
  labs(x = 'nCount_RNA', y = 'perc. mito') +
  scale_x_log10() +
  geom_hline(yintercept = 18, color = 'red') + 
  geom_vline(xintercept = 1200, color = 'red') +
  geom_vline(xintercept = 23000, color = 'red')
dev.off()


png(filename = "Thomas_SIC_140_2.png",width = 10000,height=4000,units ="px",res = 600)
ggplot(data=seurat_obj_21@meta.data, aes(x=seurat_obj_21$nFeature_RNA, y=seurat_obj_21$MTpercent)) +
  geom_point(size=2, color = 'blue') +
  labs(x='nFeature_RNA', y='perc. mito') +
  scale_x_log10() +
  geom_hline(yintercept=18, color='red') + 
  geom_vline(xintercept=700, color='red') +
  geom_vline(xintercept=3200, color='red') 
dev.off()


seurat_obj_21=subset(seurat_obj_21,subset=nFeature_RNA>700 & nFeature_RNA<3200 & MTpercent<18 & nCount_RNA>1200 & nCount_RNA<23000)
################################################################################ End irColitis Case SIC_140 



################################################################################ Start irColitis Case SIC_141_A
data_dir <- "/Users/damianzeller/Desktop/Master_Thesis/Data/Part2/GEX/GSE206299_unzipped/channels/SIC_141_Colon_438_CD45pos_5p_GEX_A/raw_feature_bc_matrix.h5"


raw_data <- Read10X_h5(data_dir)
seurat_obj_22 <- CreateSeuratObject(counts = raw_data, project = "Thomas_SIC_141_A",min.cells=3,min.features=200)
seurat_obj_22[["MTpercent"]]=PercentageFeatureSet(seurat_obj_22,pattern = "^MT-")
seurat_obj_22$disease = "CPI colitis"
seurat_obj_22$donor = "Thomas_SIC_141"

png(filename = "Thomas_SIC_141_A_1.png",width = 10000,height=4000,units ="px",res = 600)
ggplot(data = seurat_obj_22@meta.data, aes(x = seurat_obj_22$nCount_RNA, y = seurat_obj_22$MTpercent)) +
  geom_point(size = 2, color = 'blue') +
  labs(x = 'nCount_RNA', y = 'perc. mito') +
  scale_x_log10() +
  geom_hline(yintercept = 29, color = 'red') + 
  geom_vline(xintercept = 400, color = 'red') +
  geom_vline(xintercept = 15000, color = 'red')
dev.off()


png(filename = "Thomas_SIC_141_A_2.png",width = 10000,height=4000,units ="px",res = 600)
ggplot(data=seurat_obj_22@meta.data, aes(x=seurat_obj_22$nFeature_RNA, y=seurat_obj_22$MTpercent)) +
  geom_point(size=2, color = 'blue') +
  labs(x='nFeature_RNA', y='perc. mito') +
  scale_x_log10() +
  geom_hline(yintercept=29, color='red') + 
  geom_vline(xintercept=200, color='red') +
  geom_vline(xintercept=2800, color='red') 
dev.off()


seurat_obj_22=subset(seurat_obj_22,subset=nFeature_RNA>200 & nFeature_RNA<2800 & MTpercent<29 & nCount_RNA>400 & nCount_RNA<15000)
################################################################################ End irColitis Case SIC_141_A



################################################################################ Start irColitis Case SIC_141_B
data_dir <- "/Users/damianzeller/Desktop/Master_Thesis/Data/Part2/GEX/GSE206299_unzipped/channels/SIC_141_Colon_438_CD45pos_5p_GEX_B/raw_feature_bc_matrix.h5"


raw_data <- Read10X_h5(data_dir)
seurat_obj_23 <- CreateSeuratObject(counts = raw_data, project = "Thomas_SIC_141_B",min.cells=3,min.features=200)
seurat_obj_23[["MTpercent"]]=PercentageFeatureSet(seurat_obj_23,pattern = "^MT-")
seurat_obj_23$disease = "CPI colitis"
seurat_obj_23$donor = "Thomas_SIC_141"

png(filename = "Thomas_SIC_141_B_1.png",width = 10000,height=4000,units ="px",res = 600)
ggplot(data = seurat_obj_23@meta.data, aes(x = seurat_obj_23$nCount_RNA, y = seurat_obj_23$MTpercent)) +
  geom_point(size = 2, color = 'blue') +
  labs(x = 'nCount_RNA', y = 'perc. mito') +
  scale_x_log10() +
  geom_hline(yintercept = 29, color = 'red') + 
  geom_vline(xintercept = 400, color = 'red') +
  geom_vline(xintercept = 17000, color = 'red')
dev.off()


png(filename = "Thomas_SIC_141_B_2.png",width = 10000,height=4000,units ="px",res = 600)
ggplot(data=seurat_obj_23@meta.data, aes(x=seurat_obj_23$nFeature_RNA, y=seurat_obj_23$MTpercent)) +
  geom_point(size=2, color = 'blue') +
  labs(x='nFeature_RNA', y='perc. mito') +
  scale_x_log10() +
  geom_hline(yintercept=29, color='red') + 
  geom_vline(xintercept=200, color='red') +
  geom_vline(xintercept=2600, color='red') 
dev.off()


seurat_obj_23=subset(seurat_obj_23,subset=nFeature_RNA>200 & nFeature_RNA<2600 & MTpercent<29 & nCount_RNA>400 & nCount_RNA<17000)
################################################################################ End irColitis Case SIC_141_B 



################################################################################ Start irColitis Case SIC_40 
data_dir <- "/Users/damianzeller/Desktop/Master_Thesis/Data/Part2/GEX/GSE206299_unzipped/channels/SIC_40_Colon_282_CD45pos_5p_GEX/raw_feature_bc_matrix.h5"


raw_data <- Read10X_h5(data_dir)
seurat_obj_26 <- CreateSeuratObject(counts = raw_data, project = "Thomas_SIC_40",min.cells=3,min.features=200)
seurat_obj_26[["MTpercent"]]=PercentageFeatureSet(seurat_obj_26,pattern = "^MT-")
seurat_obj_26$disease = "CPI colitis"
seurat_obj_26$donor = "Thomas_SIC_40"

png(filename = "Thomas_SIC_40_1.png",width = 10000,height=4000,units ="px",res = 600)
ggplot(data = seurat_obj_26@meta.data, aes(x = seurat_obj_26$nCount_RNA, y = seurat_obj_26$MTpercent)) +
  geom_point(size = 2, color = 'blue') +
  labs(x = 'nCount_RNA', y = 'perc. mito') +
  scale_x_log10() +
  geom_hline(yintercept = 30, color = 'red') + 
  geom_vline(xintercept = 300, color = 'red') +
  geom_vline(xintercept = 1800, color = 'red')
dev.off()


png(filename = "Thomas_SIC_40_2.png",width = 10000,height=4000,units ="px",res = 600)
ggplot(data=seurat_obj_26@meta.data, aes(x=seurat_obj_26$nFeature_RNA, y=seurat_obj_26$MTpercent)) +
  geom_point(size=2, color = 'blue') +
  labs(x='nFeature_RNA', y='perc. mito') +
  scale_x_log10() +
  geom_hline(yintercept=30, color='red') + 
  geom_vline(xintercept=200, color='red') +
  geom_vline(xintercept=550, color='red') 
dev.off()


seurat_obj_26=subset(seurat_obj_26,subset=nFeature_RNA>200 & nFeature_RNA<550 & MTpercent<30 & nCount_RNA>300 & nCount_RNA<1800)
################################################################################ End irColitis Case SIC_40 



################################################################################ Start irColitis Case SIC_71 
data_dir <- "/Users/damianzeller/Desktop/Master_Thesis/Data/Part2/GEX/GSE206299_unzipped/channels/SIC_71_Colon_241_CD45sort_5p_GEX/raw_feature_bc_matrix.h5"


raw_data <- Read10X_h5(data_dir)
seurat_obj_27 <- CreateSeuratObject(counts = raw_data, project = "Thomas_SIC_71",min.cells=3,min.features=200)
seurat_obj_27[["MTpercent"]]=PercentageFeatureSet(seurat_obj_27,pattern = "^MT-")
seurat_obj_27$disease = "CPI colitis"
seurat_obj_27$donor = "Thomas_SIC_71"

png(filename = "Thomas_SIC_71_1.png",width = 10000,height=4000,units ="px",res = 600)
ggplot(data = seurat_obj_27@meta.data, aes(x = seurat_obj_27$nCount_RNA, y = seurat_obj_27$MTpercent)) +
  geom_point(size = 2, color = 'blue') +
  labs(x = 'nCount_RNA', y = 'perc. mito') +
  scale_x_log10() +
  geom_hline(yintercept = 20, color = 'red') + 
  geom_vline(xintercept = 300, color = 'red') +
  geom_vline(xintercept = 17000, color = 'red')
dev.off()


png(filename = "Thomas_SIC_71_2.png",width = 10000,height=4000,units ="px",res = 600)
ggplot(data=seurat_obj_27@meta.data, aes(x=seurat_obj_27$nFeature_RNA, y=seurat_obj_27$MTpercent)) +
  geom_point(size=2, color = 'blue') +
  labs(x='nFeature_RNA', y='perc. mito') +
  scale_x_log10() +
  geom_hline(yintercept=20, color='red') + 
  geom_vline(xintercept=400, color='red') +
  geom_vline(xintercept=3000, color='red') 
dev.off()


seurat_obj_27=subset(seurat_obj_27,subset=nFeature_RNA>400 & nFeature_RNA<3000 & MTpercent<20 & nCount_RNA>300 & nCount_RNA<17000)
################################################################################ End irColitis Case SIC_71 



################################################################################ Start irColitis Case SIC_76 
data_dir <- "/Users/damianzeller/Desktop/Master_Thesis/Data/Part2/GEX/GSE206299_unzipped/channels/SIC_76_Colon_273_CD45pos_5p_GEX/raw_feature_bc_matrix.h5"


raw_data <- Read10X_h5(data_dir)
seurat_obj_28 <- CreateSeuratObject(counts = raw_data, project = "Thomas_SIC_76",min.cells=3,min.features=200)
seurat_obj_28[["MTpercent"]]=PercentageFeatureSet(seurat_obj_28,pattern = "^MT-")
seurat_obj_28$disease = "CPI colitis"
seurat_obj_28$donor = "Thomas_SIC_76"

png(filename = "Thomas_SIC_76_1.png",width = 10000,height=4000,units ="px",res = 600)
ggplot(data = seurat_obj_28@meta.data, aes(x = seurat_obj_28$nCount_RNA, y = seurat_obj_28$MTpercent)) +
  geom_point(size = 2, color = 'blue') +
  labs(x = 'nCount_RNA', y = 'perc. mito') +
  scale_x_log10() +
  geom_hline(yintercept = 25, color = 'red') + 
  geom_vline(xintercept = 300, color = 'red') +
  geom_vline(xintercept = 17000, color = 'red')
dev.off()


png(filename = "Thomas_SIC_76_2.png",width = 10000,height=4000,units ="px",res = 600)
ggplot(data=seurat_obj_28@meta.data, aes(x=seurat_obj_28$nFeature_RNA, y=seurat_obj_28$MTpercent)) +
  geom_point(size=2, color = 'blue') +
  labs(x='nFeature_RNA', y='perc. mito') +
  scale_x_log10() +
  geom_hline(yintercept=25, color='red') + 
  geom_vline(xintercept=200, color='red') +
  geom_vline(xintercept=4000, color='red') 
dev.off()


seurat_obj_28=subset(seurat_obj_28,subset=nFeature_RNA>200 & nFeature_RNA<4000 & MTpercent<25 & nCount_RNA>300 & nCount_RNA<17000)
################################################################################ End irColitis Case SIC_76



################################################################################ Start irColitis Case SIC_89
data_dir <- "/Users/damianzeller/Desktop/Master_Thesis/Data/Part2/GEX/GSE206299_unzipped/channels/SIC_89_Colon_310_CD45pos_5p_GEX/raw_feature_bc_matrix.h5"


raw_data <- Read10X_h5(data_dir)
seurat_obj_29 <- CreateSeuratObject(counts = raw_data, project = "Thomas_SIC_89",min.cells=3,min.features=200)
seurat_obj_29[["MTpercent"]]=PercentageFeatureSet(seurat_obj_29,pattern = "^MT-")
seurat_obj_29$disease = "CPI colitis"
seurat_obj_29$donor = "Thomas_SIC_89"

png(filename = "Thomas_SIC_89_1.png",width = 10000,height=4000,units ="px",res = 600)
ggplot(data = seurat_obj_29@meta.data, aes(x = seurat_obj_29$nCount_RNA, y = seurat_obj_29$MTpercent)) +
  geom_point(size = 2, color = 'blue') +
  labs(x = 'nCount_RNA', y = 'perc. mito') +
  scale_x_log10() +
  geom_hline(yintercept = 30, color = 'red') + 
  geom_vline(xintercept = 400, color = 'red') +
  geom_vline(xintercept = 8000, color = 'red')
dev.off()


png(filename = "Thomas_SIC_89_2.png",width = 10000,height=4000,units ="px",res = 600)
ggplot(data=seurat_obj_29@meta.data, aes(x=seurat_obj_29$nFeature_RNA, y=seurat_obj_29$MTpercent)) +
  geom_point(size=2, color = 'blue') +
  labs(x='nFeature_RNA', y='perc. mito') +
  scale_x_log10() +
  geom_hline(yintercept=30, color='red') + 
  geom_vline(xintercept=200, color='red') +
  geom_vline(xintercept=1700, color='red') 
dev.off()


seurat_obj_29=subset(seurat_obj_29,subset=nFeature_RNA>200 & nFeature_RNA<1700 & MTpercent<30 & nCount_RNA>400 & nCount_RNA<8000)
################################################################################ End irColitis Case SIC_89




################################################################################ Start irColitis Case SIC_97 
data_dir <- "/Users/damianzeller/Desktop/Master_Thesis/Data/Part2/GEX/GSE206299_unzipped/channels/SIC_97_Colon_318_CD45pos_5p_GEX/raw_feature_bc_matrix.h5"


raw_data <- Read10X_h5(data_dir)
seurat_obj_30 <- CreateSeuratObject(counts = raw_data, project = "Thomas_SIC_97",min.cells=3,min.features=200)
seurat_obj_30[["MTpercent"]]=PercentageFeatureSet(seurat_obj_30,pattern = "^MT-")
seurat_obj_30$disease = "CPI colitis"
seurat_obj_30$donor = "Thomas_SIC_97"

png(filename = "Thomas_SIC_97_1.png",width = 10000,height=4000,units ="px",res = 600)
ggplot(data = seurat_obj_30@meta.data, aes(x = seurat_obj_30$nCount_RNA, y = seurat_obj_30$MTpercent)) +
  geom_point(size = 2, color = 'blue') +
  labs(x = 'nCount_RNA', y = 'perc. mito') +
  scale_x_log10() +
  geom_hline(yintercept = 30, color = 'red') + 
  geom_vline(xintercept = 350, color = 'red') +
  geom_vline(xintercept = 13000, color = 'red')
dev.off()


png(filename = "Thomas_SIC_97_2.png",width = 10000,height=4000,units ="px",res = 600)
ggplot(data=seurat_obj_30@meta.data, aes(x=seurat_obj_30$nFeature_RNA, y=seurat_obj_30$MTpercent)) +
  geom_point(size=2, color = 'blue') +
  labs(x='nFeature_RNA', y='perc. mito') +
  scale_x_log10() +
  geom_hline(yintercept=30, color='red') + 
  geom_vline(xintercept=200, color='red') +
  geom_vline(xintercept=3500, color='red') 
dev.off()


seurat_obj_30=subset(seurat_obj_30,subset=nFeature_RNA>200 & nFeature_RNA<3500 & MTpercent<30 & nCount_RNA>350 & nCount_RNA<13000)
################################################################################ End irColitis Case SIC_97 



################################################################################ Start Object merging and Cleanup
objs <- mget(ls(pattern = "^seurat_obj_\\d+$"))

# Enforce numeric order
objs <- objs[order(as.integer(sub("^seurat_obj_(\\d+)$", "\\1", names(objs))))]

project_ids <- vapply(objs, Project, FUN.VALUE = character(1))

merged_obj <- merge(
  x = objs[[1]],
  y = objs[-1],
  add.cell.ids = project_ids
)

#Sanity check
head(Cells(merged_obj))
table(sub("_[^_]+$", "", Cells(merged_obj)))[1:27]


#Create Experiment metadata column
CD45pos_5p_ids <- c("Thomas_SIC_89", "Thomas_SIC_97","Thomas_SIC_76","Thomas_SIC_121","Thomas_SIC_126","Thomas_SIC_134",
                    "Thomas_SIC_141_A","Thomas_SIC_141_B","Thomas_SIC_40",
                    "Thomas_MC_1","Thomas_SIC_109","Thomas_SIC_94")

merged_obj$Experiment <- case_when(
  merged_obj$orig.ident %in% CD45pos_5p_ids ~ "CD45pos_5p",
  TRUE                         ~ "CD45sort_5p"
)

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

saveRDS(merged_obj, file = "/Users/damianzeller/Desktop/Master_Thesis/Data/Part2/after_integration_without_cap.rds")

merged_obj[["RNA"]] <- JoinLayers(merged_obj[["RNA"]])
################################################################################ End integration


################################################################################ Start UMAP before integration
merged_obj <- FindNeighbors(merged_obj, reduction = "pca", dims = 1:30, graph.name = c("nn.unintegrated","snn.unintegrated"))

merged_obj <- FindClusters(merged_obj, graph.name = "snn.unintegrated",
                           resolution = 0.6, cluster.name = "clusters_unintegrated")


merged_obj <- RunUMAP(merged_obj, reduction = "pca", dims = 1:30, reduction.name = "umap.unintegrated")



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

setwd("/Users/damianzeller/Desktop/Master_Thesis/Data/Part2/Plots_integration")

#To quickly switch between comparisons
Idents(merged_obj) <- "clusters_unintegrated"
levs <- levels(merged_obj)
levels(merged_obj) <- as.character(sort(as.numeric(levs)))

png(filename = "UMAP_before_integration_disease.png", width = 8000,height = 6000, units ="px", res = 600 )
DimPlot(merged_obj, reduction = "umap.unintegrated", group.by ="disease", shuffle = TRUE)
dev.off()

png(filename = "UMAP_before_integration_experiment.png", width = 8000,height = 6000, units ="px", res = 600 )
DimPlot(merged_obj, reduction = "umap.unintegrated", group.by ="Experiment", shuffle = TRUE)
dev.off()

png(filename = "UMAP_before_integration_batch.png", width = 8000,height = 6000, units ="px", res = 600 )
DimPlot(merged_obj, reduction = "umap.unintegrated", group.by = "orig.ident", shuffle = TRUE)
dev.off()

png(filename = "UMAP_before_integration_clusters_res_0.6.png", width = 8000,height = 6000, units ="px", res = 600 )
DimPlot(merged_obj, reduction = "umap.unintegrated",group.by = "ident",shuffle = TRUE, label = TRUE)
dev.off()

png(filename = "DotPlot_before_integration_res_0.6.png", width = 12000,height = 6000, units ="px", res = 600 )
DotPlot(merged_obj, features = panel_2, scale = FALSE)
dev.off()

png(filename = "FeaturePlot_before_integration.png", width = 8000,height = 6000, units ="px", res = 600 )
FeaturePlot(merged_obj, features = panel_2, reduction = "umap.unintegrated", ncol = 3)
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

png(filename = "UMAP_after_integration_experiment.png", width = 8000,height = 6000, units ="px", res = 600 )
DimPlot(merged_obj, reduction = "umap.integrated.cca", group.by ="Experiment", shuffle = TRUE)
dev.off()

png(filename = "UMAP_after_integration_disease.png", width = 8000,height = 6000, units ="px", res = 600 )
DimPlot(merged_obj, reduction = "umap.integrated.cca", group.by ="donor", shuffle = TRUE)
dev.off()

png(filename = "UMAP_after_integration_batch.png", width = 8000,height = 6000, units ="px", res = 600 )
DimPlot(merged_obj, reduction = "umap.integrated.cca", group.by = "orig.ident", shuffle = TRUE)
dev.off()

png(filename = "UMAP_after_integration_clusters_res_0.6.png", width = 8000,height = 6000, units ="px", res = 600 )
DimPlot(merged_obj, reduction = "umap.integrated.cca",group.by = "ident", shuffle = TRUE, label = TRUE)
dev.off()

png(filename = "DotPlot_after_integration_res_0.6.png", width = 12000,height = 6000, units ="px", res = 600 )
DotPlot(merged_obj, features = panel_2, scale = FALSE)
dev.off()

png(filename = "FeaturePlot_after_integration.png", width = 12000,height = 8000, units ="px", res = 600 )
FeaturePlot(merged_obj, features = panel_2, reduction = "umap.integrated.cca", ncol = 3)
dev.off()
################################################################################ End UMAP after integration



################################################################################ Start T-cell Subsetting
#For safety
Idents(merged_obj) <- "clusters_snn.integrated.cca"

#Save the object
saveRDS(merged_obj, file = "/Users/damianzeller/Desktop/Master_Thesis/Data/Part2/all_done_GSE206299.rds")

#Subset
t_clusters <- c("0", "1", "7", "8", "9", "11", "12", "13") 
obj_T <- subset(merged_obj, idents = t_clusters)

#Sanity check
table(Idents(obj_T))
################################################################################ End T-cell Subsetting


################################################################################ Start aligning metadata and deleting unnecessary data
obj_T@meta.data$Dataset = "GSE206299"
obj_T@meta.data <- dplyr::rename(obj_T@meta.data, Donor = donor)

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

# Order it for reproducibility
patient_ids <- sort(names(objs_by_patient))
objs_by_patient <- objs_by_patient[patient_ids]

for (name in names(objs_by_patient)){
  file_path = file.path(out_dir, paste0(name, ".rds"))
  saveRDS(objs_by_patient[name], file_path)
}
################################################################################ End saving patients in individual object

