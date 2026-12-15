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
in_dir  <- "/Users/damianzeller/Desktop/Master_Thesis/Data/Part1/GSE144469_RAW"
out_dir <- "/Users/damianzeller/Desktop/Master_Thesis/Data/Part1/GSE144469_unzipped"
dir.create(out_dir)

tar_files <- list.files(in_dir, pattern = "\\.(tar\\.gz|tgz)$", full.names = TRUE)

for (f in tar_files) {
  utils::untar(f, exdir = out_dir)
}
################################################################################ End untar files, filter the matrices and save them in folders with the correct naming convention

setwd("/Users/damianzeller/Desktop/Master_Thesis/Data/Part1/QC_Plots")

################################################################################ Start Normal Control CT1 #1
CountMatrix=Read10X("/Users/damianzeller/Desktop/Master_Thesis/Data/Part1/GSE144469_unzipped/CT1-CD3")


srobj_1=CreateSeuratObject(CountMatrix,project ="Adrienne_CT1", min.cells = 3, min.features = 200)
srobj_1[["MTpercent"]]=PercentageFeatureSet(srobj_1,pattern = "^MT-")


png(filename = "Adrienne_CT1_1.png",width = 10000,height=4000,units ="px",res = 600)
ggplot(data = srobj_1@meta.data, aes(x = srobj_1$nCount_RNA, y = srobj_1$MTpercent)) +
  geom_point(size = 2, color = 'blue') +
  labs(x = 'nCount_RNA', y = 'perc. mito') +
  scale_x_log10() +
  geom_hline(yintercept = 25, color = 'red') + 
  geom_vline(xintercept = 1000, color = 'red') +
  geom_vline(xintercept = 25000, color = 'red')
dev.off()


png(filename = "Adrienne_CT1_2.png",width = 10000,height=4000,units ="px",res = 600)
ggplot(data=srobj_1@meta.data, aes(x=srobj_1$nFeature_RNA, y=srobj_1$MTpercent)) +
  geom_point(size=2, color = 'blue') +
  labs(x='nFeature_RNA', y='perc. mito') +
  scale_x_log10() +
  geom_hline(yintercept=25, color='red') + 
  geom_vline(xintercept=600, color='red') +
  geom_vline(xintercept=5000, color='red') 
dev.off()


srobj_1=subset(srobj_1,subset=nFeature_RNA>600 & nFeature_RNA<5000 & MTpercent<20 & nCount_RNA>1000 & nCount_RNA<25000)
################################################################################ End Normal Control CT1 #1



################################################################################ Start Normal Control CT2 #2
CountMatrix=Read10X("/Users/damianzeller/Desktop/Master_Thesis/Data/Part1/GSE144469_unzipped/CT2-CD3")


srobj_2=CreateSeuratObject(CountMatrix,project ="Adrienne_CT2",min.cells=3,min.features=200)
srobj_2[["MTpercent"]]=PercentageFeatureSet(srobj_2,pattern = "^MT-")


png(filename = "Adrienne_CT2_1.png",width = 10000,height=4000,units ="px",res = 600)
ggplot(data = srobj_2@meta.data, aes(x = srobj_2$nCount_RNA, y = srobj_2$MTpercent)) +
  geom_point(size = 2, color = 'blue') +
  labs(x = 'nCount_RNA', y = 'perc. mito') +
  scale_x_log10() +
  geom_hline(yintercept = 20, color = 'red') + 
  geom_vline(xintercept = 1500, color = 'red') +
  geom_vline(xintercept = 21000, color = 'red')
dev.off()


png(filename = "Adrienne_CT2_2.png",width = 10000,height=4000,units ="px",res = 600)
ggplot(data=srobj_2@meta.data, aes(x=srobj_2$nFeature_RNA, y=srobj_2$MTpercent)) +
  geom_point(size=2, color = 'blue') +
  labs(x='nFeature_RNA', y='perc. mito') +
  scale_x_log10() +
  geom_hline(yintercept=20, color='red') + 
  geom_vline(xintercept=600, color='red') +
  geom_vline(xintercept=5000, color='red') 
dev.off()


srobj_2=subset(srobj_2,subset=nFeature_RNA>600 & nFeature_RNA<5000 & MTpercent<20 & nCount_RNA>1500 & nCount_RNA<21000)
################################################################################ End Normal Control CT2 #2



################################################################################ Start Normal Control CT3 #3
CountMatrix=Read10X("/Users/damianzeller/Desktop/Master_Thesis/Data/Part1/GSE144469_unzipped/CT3-CD3")


srobj_3=CreateSeuratObject(CountMatrix,project ="Adrienne_CT3",min.cells=3,min.features=200)
srobj_3[["MTpercent"]]=PercentageFeatureSet(srobj_3,pattern = "^MT-")



png(filename = "Adrienne_CT3_1.png",width = 10000,height=4000,units ="px",res = 600)
ggplot(data = srobj_3@meta.data, aes(x = srobj_3$nCount_RNA, y = srobj_3$MTpercent)) +
  geom_point(size = 2, color = 'blue') +
  labs(x = 'nCount_RNA', y = 'perc. mito') +
  scale_x_log10() +
  geom_hline(yintercept = 20, color = 'red') + 
  geom_vline(xintercept = 1800, color = 'red') +
  geom_vline(xintercept = 20000, color = 'red')
dev.off()


png(filename = "Adrienne_CT3_2.png",width = 10000,height=4000,units ="px",res = 600)
ggplot(data=srobj_3@meta.data, aes(x=srobj_3$nFeature_RNA, y=srobj_3$MTpercent)) +
  geom_point(size=2, color = 'blue') +
  labs(x='nFeature_RNA', y='perc. mito') +
  scale_x_log10() +
  geom_hline(yintercept=20, color='red') + 
  geom_vline(xintercept=800, color='red') +
  geom_vline(xintercept=5000, color='red') 
dev.off()


srobj_3=subset(srobj_3,subset=nFeature_RNA>800 & nFeature_RNA<5000 & MTpercent<20 & nCount_RNA>1800 & nCount_RNA<20000)
################################################################################ End Normal Control CT3 #3



################################################################################ Start Normal Control CT4 #4
CountMatrix=Read10X("/Users/damianzeller/Desktop/Master_Thesis/Data/Part1/GSE144469_unzipped/CT4-CD3")


srobj_4=CreateSeuratObject(CountMatrix,project ="Adrienne_CT4",min.cells=3,min.features=200)
srobj_4[["MTpercent"]]=PercentageFeatureSet(srobj_4,pattern = "^MT-")


png(filename = "Adrienne_CT4_1.png",width = 10000,height=4000,units ="px",res = 600)
ggplot(data = srobj_4@meta.data, aes(x = srobj_4$nCount_RNA, y = srobj_4$MTpercent)) +
  geom_point(size = 2, color = 'blue') +
  labs(x = 'nCount_RNA', y = 'perc. mito') +
  scale_x_log10() +
  geom_hline(yintercept = 18, color = 'red') + 
  geom_vline(xintercept = 1800, color = 'red') +
  geom_vline(xintercept = 18000, color = 'red')
dev.off()


png(filename = "Adrienne_CT4_2.png",width = 10000,height=4000,units ="px",res = 600)
ggplot(data=srobj_4@meta.data, aes(x=srobj_4$nFeature_RNA, y=srobj_4$MTpercent)) +
  geom_point(size=2, color = 'blue') +
  labs(x='nFeature_RNA', y='perc. mito') +
  scale_x_log10() +
  geom_hline(yintercept=18, color='red') + 
  geom_vline(xintercept=900, color='red') +
  geom_vline(xintercept=4500, color='red') 
dev.off()


srobj_4=subset(srobj_4,subset=nFeature_RNA>900 & nFeature_RNA<4500 & MTpercent<18 & nCount_RNA>1800 & nCount_RNA<18000)
################################################################################ End Normal Control CT4 #4



################################################################################ Start Normal Control CT5 #5
CountMatrix=Read10X("/Users/damianzeller/Desktop/Master_Thesis/Data/Part1/GSE144469_unzipped/CT5-CD3")


srobj_5=CreateSeuratObject(CountMatrix,project ="Adrienne_CT5",min.cells=3,min.features=200)
srobj_5[["MTpercent"]]=PercentageFeatureSet(srobj_5,pattern = "^MT-")

png(filename = "Adrienne_CT5_1.png",width = 10000,height=4000,units ="px",res = 600)
ggplot(data = srobj_5@meta.data, aes(x = srobj_5$nCount_RNA, y = srobj_5$MTpercent)) +
  geom_point(size = 2, color = 'blue') +
  labs(x = 'nCount_RNA', y = 'perc. mito') +
  scale_x_log10() +
  geom_hline(yintercept = 25, color = 'red') + 
  geom_vline(xintercept = 1800, color = 'red') +
  geom_vline(xintercept = 25000, color = 'red')
dev.off()


png(filename = "Adrienne_CT5_2.png",width = 10000,height=4000,units ="px",res = 600)
ggplot(data=srobj_5@meta.data, aes(x=srobj_5$nFeature_RNA, y=srobj_5$MTpercent)) +
  geom_point(size=2, color = 'blue') +
  labs(x='nFeature_RNA', y='perc. mito') +
  scale_x_log10() +
  geom_hline(yintercept=25, color='red') + 
  geom_vline(xintercept=900, color='red') +
  geom_vline(xintercept=4800, color='red') 
dev.off()


srobj_5=subset(srobj_5,subset=nFeature_RNA>900 & nFeature_RNA<4800 & MTpercent<25 & nCount_RNA>1800 & nCount_RNA<25000)
################################################################################ End Normal Control CT5 #5



################################################################################ Start Normal Control CT6 #6
CountMatrix=Read10X("/Users/damianzeller/Desktop/Master_Thesis/Data/Part1/GSE144469_unzipped/CT6-CD3")


srobj_6=CreateSeuratObject(CountMatrix,project ="Adrienne_CT6",min.cells=3,min.features=200)
srobj_6[["MTpercent"]]=PercentageFeatureSet(srobj_6,pattern = "^MT-")

png(filename = "Adrienne_CT6_1.png",width = 10000,height=4000,units ="px",res = 600)
ggplot(data = srobj_6@meta.data, aes(x = srobj_6$nCount_RNA, y = srobj_6$MTpercent)) +
  geom_point(size = 2, color = 'blue') +
  labs(x = 'nCount_RNA', y = 'perc. mito') +
  scale_x_log10() +
  geom_hline(yintercept = 23, color = 'red') + 
  geom_vline(xintercept = 1500, color = 'red') +
  geom_vline(xintercept = 18000, color = 'red')
dev.off()


png(filename = "Adrienne_CT6_2.png",width = 10000,height=4000,units ="px",res = 600)
ggplot(data=srobj_6@meta.data, aes(x=srobj_6$nFeature_RNA, y=srobj_6$MTpercent)) +
  geom_point(size=2, color = 'blue') +
  labs(x='nFeature_RNA', y='perc. mito') +
  scale_x_log10() +
  geom_hline(yintercept=23, color='red') + 
  geom_vline(xintercept=700, color='red') +
  geom_vline(xintercept=4000, color='red') 
dev.off()


srobj_6=subset(srobj_6,subset=nFeature_RNA>700 & nFeature_RNA<4000 & MTpercent<23 & nCount_RNA>1500 & nCount_RNA<18000)
################################################################################ End Normal Control CT6 #6



################################################################################ Start Normal Control CT7 #7
CountMatrix=Read10X("/Users/damianzeller/Desktop/Master_Thesis/Data/Part1/GSE144469_unzipped/CT7-CD3")


srobj_7=CreateSeuratObject(CountMatrix,project ="Adrienne_CT7",min.cells=3,min.features=200)
srobj_7[["MTpercent"]]=PercentageFeatureSet(srobj_7,pattern = "^MT-")


png(filename = "Adrienne_CT7_1.png",width = 10000,height=4000,units ="px",res = 600)
ggplot(data = srobj_7@meta.data, aes(x = srobj_7$nCount_RNA, y = srobj_7$MTpercent)) +
  geom_point(size = 2, color = 'blue') +
  labs(x = 'nCount_RNA', y = 'perc. mito') +
  scale_x_log10() +
  geom_hline(yintercept = 21, color = 'red') + 
  geom_vline(xintercept = 1400, color = 'red') +
  geom_vline(xintercept = 19000, color = 'red')
dev.off()


png(filename = "Adrienne_CT7_2.png",width = 10000,height=4000,units ="px",res = 600)
ggplot(data=srobj_7@meta.data, aes(x=srobj_7$nFeature_RNA, y=srobj_7$MTpercent)) +
  geom_point(size=2, color = 'blue') +
  labs(x='nFeature_RNA', y='perc. mito') +
  scale_x_log10() +
  geom_hline(yintercept=21, color='red') + 
  geom_vline(xintercept=800, color='red') +
  geom_vline(xintercept=4000, color='red') 
dev.off()


srobj_7=subset(srobj_7,subset=nFeature_RNA>800 & nFeature_RNA<4000 & MTpercent<21 & nCount_RNA>1400 & nCount_RNA<19000)
################################################################################ End Normal Control CT7 #7



################################################################################ Start Normal Control CT8 #8
CountMatrix=Read10X("/Users/damianzeller/Desktop/Master_Thesis/Data/Part1/GSE144469_unzipped/CT8-CD3")


srobj_8=CreateSeuratObject(CountMatrix,project ="Adrienne_CT8",min.cells=3,min.features=200)
srobj_8[["MTpercent"]]=PercentageFeatureSet(srobj_8,pattern = "^MT-")


png(filename = "Adrienne_CT8_1.png",width = 10000,height=4000,units ="px",res = 600)
ggplot(data = srobj_8@meta.data, aes(x = srobj_8$nCount_RNA, y = srobj_8$MTpercent)) +
  geom_point(size = 2, color = 'blue') +
  labs(x = 'nCount_RNA', y = 'perc. mito') +
  scale_x_log10() +
  geom_hline(yintercept = 20, color = 'red') + 
  geom_vline(xintercept = 1400, color = 'red') +
  geom_vline(xintercept = 17000, color = 'red')
dev.off()


png(filename = "Adrienne_CT8_2.png",width = 10000,height=4000,units ="px",res = 600)
ggplot(data=srobj_8@meta.data, aes(x=srobj_8$nFeature_RNA, y=srobj_8$MTpercent)) +
  geom_point(size=2, color = 'blue') +
  labs(x='nFeature_RNA', y='perc. mito') +
  scale_x_log10() +
  geom_hline(yintercept=20, color='red') + 
  geom_vline(xintercept=800, color='red') +
  geom_vline(xintercept=4000, color='red') 
dev.off()


srobj_8=subset(srobj_8,subset=nFeature_RNA>800 & nFeature_RNA<4000 & MTpercent<20 & nCount_RNA>1400 & nCount_RNA<17000)
################################################################################ End Normal Control CT8 #8



################################################################################ Start +CPI no colitis NC1 #9
CountMatrix=Read10X("/Users/damianzeller/Desktop/Master_Thesis/Data/Part1/GSE144469_unzipped/NC1-CD3")


srobj_9=CreateSeuratObject(CountMatrix,project ="Adrienne_NC1",min.cells=3,min.features=200)
srobj_9[["MTpercent"]]=PercentageFeatureSet(srobj_9,pattern = "^MT-")


png(filename = "Adrienne_NC1_1.png",width = 10000,height=4000,units ="px",res = 600)
ggplot(data = srobj_9@meta.data, aes(x = srobj_9$nCount_RNA, y = srobj_9$MTpercent)) +
  geom_point(size = 2, color = 'blue') +
  labs(x = 'nCount_RNA', y = 'perc. mito') +
  scale_x_log10() +
  geom_hline(yintercept = 15, color = 'red') + 
  geom_vline(xintercept = 2000, color = 'red') +
  geom_vline(xintercept = 21000, color = 'red')
dev.off()


png(filename = "Adrienne_NC1_2.png",width = 10000,height=4000,units ="px",res = 600)
ggplot(data=srobj_9@meta.data, aes(x=srobj_9$nFeature_RNA, y=srobj_9$MTpercent)) +
  geom_point(size=2, color = 'blue') +
  labs(x='nFeature_RNA', y='perc. mito') +
  scale_x_log10() +
  geom_hline(yintercept=15, color='red') + 
  geom_vline(xintercept=900, color='red') +
  geom_vline(xintercept=6000, color='red') 
dev.off()


srobj_9=subset(srobj_9,subset=nFeature_RNA>900 & nFeature_RNA<6000 & MTpercent<15 & nCount_RNA>2000 & nCount_RNA<21000)
################################################################################ End +CPI no colitis NC1 #9



################################################################################ Start +CPI no colitis NC2 #10
CountMatrix=Read10X("/Users/damianzeller/Desktop/Master_Thesis/Data/Part1/GSE144469_unzipped/NC2-CD3")


srobj_10=CreateSeuratObject(CountMatrix,project ="Adrienne_NC2",min.cells=3,min.features=200)
srobj_10[["MTpercent"]]=PercentageFeatureSet(srobj_10,pattern = "^MT-")


png(filename = "Adrienne_NC2_1.png",width = 10000,height=4000,units ="px",res = 600)
ggplot(data = srobj_10@meta.data, aes(x = srobj_10$nCount_RNA, y = srobj_10$MTpercent)) +
  geom_point(size = 2, color = 'blue') +
  labs(x = 'nCount_RNA', y = 'perc. mito') +
  scale_x_log10() +
  geom_hline(yintercept = 19, color = 'red') + 
  geom_vline(xintercept = 1600, color = 'red') +
  geom_vline(xintercept = 18000, color = 'red')
dev.off()


png(filename = "Adrienne_NC2_2.png",width = 10000,height=4000,units ="px",res = 600)
ggplot(data=srobj_10@meta.data, aes(x=srobj_10$nFeature_RNA, y=srobj_10$MTpercent)) +
  geom_point(size=2, color = 'blue') +
  labs(x='nFeature_RNA', y='perc. mito') +
  scale_x_log10() +
  geom_hline(yintercept=19, color='red') + 
  geom_vline(xintercept=800, color='red') +
  geom_vline(xintercept=4500, color='red') 
dev.off()


srobj_10=subset(srobj_10,subset=nFeature_RNA>800 & nFeature_RNA<4500 & MTpercent<19 & nCount_RNA>1600 & nCount_RNA<18000)
################################################################################ End +CPI no colitis NC2 #10



################################################################################ Start +CPI no colitis NC3 #11
CountMatrix=Read10X("/Users/damianzeller/Desktop/Master_Thesis/Data/Part1/GSE144469_unzipped/NC3-CD3")


srobj_11=CreateSeuratObject(CountMatrix,project ="Adrienne_NC3",min.cells=3,min.features=200)
srobj_11[["MTpercent"]]=PercentageFeatureSet(srobj_11,pattern = "^MT-")


png(filename = "Adrienne_NC3_1.png",width = 10000,height=4000,units ="px",res = 600)
ggplot(data = srobj_11@meta.data, aes(x = srobj_11$nCount_RNA, y = srobj_11$MTpercent)) +
  geom_point(size = 2, color = 'blue') +
  labs(x = 'nCount_RNA', y = 'perc. mito') +
  scale_x_log10() +
  geom_hline(yintercept = 20, color = 'red') + 
  geom_vline(xintercept = 1600, color = 'red') +
  geom_vline(xintercept = 18000, color = 'red')
dev.off()


png(filename = "Adrienne_NC3_2.png",width = 10000,height=4000,units ="px",res = 600)
ggplot(data=srobj_11@meta.data, aes(x=srobj_11$nFeature_RNA, y=srobj_11$MTpercent)) +
  geom_point(size=2, color = 'blue') +
  labs(x='nFeature_RNA', y='perc. mito') +
  scale_x_log10() +
  geom_hline(yintercept=20, color='red') + 
  geom_vline(xintercept=800, color='red') +
  geom_vline(xintercept=4200, color='red') 
dev.off()


srobj_11=subset(srobj_11,subset=nFeature_RNA>800 & nFeature_RNA<4200 & MTpercent<20 & nCount_RNA>1600 & nCount_RNA<18000)
################################################################################ End +CPI no colitis NC3 #11



################################################################################ Start +CPI no colitis NC4 #12
CountMatrix=Read10X("/Users/damianzeller/Desktop/Master_Thesis/Data/Part1/GSE144469_unzipped/NC4-CD3")


srobj_12=CreateSeuratObject(CountMatrix,project ="Adrienne_NC4",min.cells=3,min.features=200)
srobj_12[["MTpercent"]]=PercentageFeatureSet(srobj_12,pattern = "^MT-")


png(filename = "Adrienne_NC4_1.png",width = 10000,height=4000,units ="px",res = 600)
ggplot(data = srobj_12@meta.data, aes(x = srobj_12$nCount_RNA, y = srobj_12$MTpercent)) +
  geom_point(size = 2, color = 'blue') +
  labs(x = 'nCount_RNA', y = 'perc. mito') +
  scale_x_log10() +
  geom_hline(yintercept = 20, color = 'red') + 
  geom_vline(xintercept = 1600, color = 'red') +
  geom_vline(xintercept = 18000, color = 'red')
dev.off()


png(filename = "Adrienne_NC4_2.png",width = 10000,height=4000,units ="px",res = 600)
ggplot(data=srobj_12@meta.data, aes(x=srobj_12$nFeature_RNA, y=srobj_12$MTpercent)) +
  geom_point(size=2, color = 'blue') +
  labs(x='nFeature_RNA', y='perc. mito') +
  scale_x_log10() +
  geom_hline(yintercept=20, color='red') + 
  geom_vline(xintercept=800, color='red') +
  geom_vline(xintercept=4200, color='red') 
dev.off()


srobj_12=subset(srobj_12,subset=nFeature_RNA>800 & nFeature_RNA<4200 & MTpercent<20 & nCount_RNA>1600 & nCount_RNA<18000)
################################################################################ End +CPI no colitis NC4 #12



################################################################################ Start +CPI no colitis NC5 #13
CountMatrix=Read10X("/Users/damianzeller/Desktop/Master_Thesis/Data/Part1/GSE144469_unzipped/NC5-CD3")


srobj_13=CreateSeuratObject(CountMatrix,project ="Adrienne_NC55",min.cells=3,min.features=200)
srobj_13[["MTpercent"]]=PercentageFeatureSet(srobj_13,pattern = "^MT-")


png(filename = "Adrienne_NC5_1.png",width = 10000,height=4000,units ="px",res = 600)
ggplot(data = srobj_13@meta.data, aes(x = srobj_13$nCount_RNA, y = srobj_13$MTpercent)) +
  geom_point(size = 2, color = 'blue') +
  labs(x = 'nCount_RNA', y = 'perc. mito') +
  scale_x_log10() +
  geom_hline(yintercept = 23, color = 'red') + 
  geom_vline(xintercept = 1600, color = 'red') +
  geom_vline(xintercept = 22000, color = 'red')
dev.off()


png(filename = "Adrienne_NC5_2.png",width = 10000,height=4000,units ="px",res = 600)
ggplot(data=srobj_13@meta.data, aes(x=srobj_13$nFeature_RNA, y=srobj_13$MTpercent)) +
  geom_point(size=2, color = 'blue') +
  labs(x='nFeature_RNA', y='perc. mito') +
  scale_x_log10() +
  geom_hline(yintercept=23, color='red') + 
  geom_vline(xintercept=900, color='red') +
  geom_vline(xintercept=5000, color='red') 
dev.off()


srobj_13=subset(srobj_13,subset=nFeature_RNA>900 & nFeature_RNA<5000 & MTpercent<23 & nCount_RNA>1600 & nCount_RNA<22000)
################################################################################ End +CPI no colitis NC5 #13




################################################################################ Start +CPI no colitis NC6 #14
CountMatrix=Read10X("/Users/damianzeller/Desktop/Master_Thesis/Data/Part1/GSE144469_unzipped/NC6-CD3")


srobj_14=CreateSeuratObject(CountMatrix,project ="Adrienne_NC6",min.cells=3,min.features=200)
srobj_14[["MTpercent"]]=PercentageFeatureSet(srobj_14,pattern = "^MT-")


png(filename = "Adrienne_NC6_1.png",width = 10000,height=4000,units ="px",res = 600)
ggplot(data = srobj_14@meta.data, aes(x = srobj_14$nCount_RNA, y = srobj_14$MTpercent)) +
  geom_point(size = 2, color = 'blue') +
  labs(x = 'nCount_RNA', y = 'perc. mito') +
  scale_x_log10() +
  geom_hline(yintercept = 21, color = 'red') + 
  geom_vline(xintercept = 1400, color = 'red') +
  geom_vline(xintercept = 21000, color = 'red')
dev.off()


png(filename = "Adrienne_NC6_2.png",width = 10000,height=4000,units ="px",res = 600)
ggplot(data=srobj_14@meta.data, aes(x=srobj_14$nFeature_RNA, y=srobj_14$MTpercent)) +
  geom_point(size=2, color = 'blue') +
  labs(x='nFeature_RNA', y='perc. mito') +
  scale_x_log10() +
  geom_hline(yintercept=21, color='red') + 
  geom_vline(xintercept=600, color='red') +
  geom_vline(xintercept=5000, color='red') 
dev.off()


srobj_14=subset(srobj_14,subset=nFeature_RNA>600 & nFeature_RNA<5000 & MTpercent<21 & nCount_RNA>1400 & nCount_RNA<21000)
################################################################################ End +CPI no colitis NC6 #14




################################################################################ Start +CPI colitis C1 #15
CountMatrix=Read10X("/Users/damianzeller/Desktop/Master_Thesis/Data/Part1/GSE144469_unzipped/C1-CD3")


srobj_15=CreateSeuratObject(CountMatrix,project ="Adrienne_C1",min.cells=3,min.features=200)
srobj_15[["MTpercent"]]=PercentageFeatureSet(srobj_15,pattern = "^MT-")


png(filename = "Adrienne_C1_1.png",width = 10000,height=4000,units ="px",res = 600)
ggplot(data = srobj_15@meta.data, aes(x = srobj_15$nCount_RNA, y = srobj_15$MTpercent)) +
  geom_point(size = 2, color = 'blue') +
  labs(x = 'nCount_RNA', y = 'perc. mito') +
  scale_x_log10() +
  geom_hline(yintercept = 25, color = 'red') + 
  geom_vline(xintercept = 1600, color = 'red') +
  geom_vline(xintercept = 30000, color = 'red')
dev.off()


png(filename = "Adrienne_C1_2.png",width = 10000,height=4000,units ="px",res = 600)
ggplot(data=srobj_15@meta.data, aes(x=srobj_15$nFeature_RNA, y=srobj_15$MTpercent)) +
  geom_point(size=2, color = 'blue') +
  labs(x='nFeature_RNA', y='perc. mito') +
  scale_x_log10() +
  geom_hline(yintercept=25, color='red') + 
  geom_vline(xintercept=800, color='red') +
  geom_vline(xintercept=6200, color='red') 
dev.off()


srobj_15=subset(srobj_15,subset=nFeature_RNA>800 & nFeature_RNA<6200 & MTpercent<25 & nCount_RNA>1600 & nCount_RNA<30000)
################################################################################ End +CPI colitis C1 #15



################################################################################ Start +CPI colitis C2 #16
CountMatrix=Read10X("/Users/damianzeller/Desktop/Master_Thesis/Data/Part1/GSE144469_unzipped/C2-CD3")


srobj_16=CreateSeuratObject(CountMatrix,project ="Adrienne_C2",min.cells=3,min.features=200)
srobj_16[["MTpercent"]]=PercentageFeatureSet(srobj_16,pattern = "^MT-")



png(filename = "Adrienne_C2_1.png",width = 10000,height=4000,units ="px",res = 600)
ggplot(data = srobj_16@meta.data, aes(x = srobj_16$nCount_RNA, y = srobj_16$MTpercent)) +
  geom_point(size = 2, color = 'blue') +
  labs(x = 'nCount_RNA', y = 'perc. mito') +
  scale_x_log10() +
  geom_hline(yintercept = 20, color = 'red') + 
  geom_vline(xintercept = 1600, color = 'red') +
  geom_vline(xintercept = 37000, color = 'red')
dev.off()


png(filename = "Adrienne_C2_2.png",width = 10000,height=4000,units ="px",res = 600)
ggplot(data=srobj_16@meta.data, aes(x=srobj_16$nFeature_RNA, y=srobj_16$MTpercent)) +
  geom_point(size=2, color = 'blue') +
  labs(x='nFeature_RNA', y='perc. mito') +
  scale_x_log10() +
  geom_hline(yintercept=20, color='red') + 
  geom_vline(xintercept=900, color='red') +
  geom_vline(xintercept=6200, color='red') 
dev.off()


srobj_16=subset(srobj_16,subset=nFeature_RNA>900 & nFeature_RNA<6200 & MTpercent<20 & nCount_RNA>1600 & nCount_RNA<37000)
################################################################################ End +CPI colitis C2 #16



################################################################################ Start +CPI colitis C3 #17
CountMatrix=Read10X("/Users/damianzeller/Desktop/Master_Thesis/Data/Part1/GSE144469_unzipped/C3-CD3")


srobj_17=CreateSeuratObject(CountMatrix,project ="Adrienne_C3",min.cells=3,min.features=200)
srobj_17[["MTpercent"]]=PercentageFeatureSet(srobj_17,pattern = "^MT-")


png(filename = "Adrienne_C3_1.png",width = 10000,height=4000,units ="px",res = 600)
ggplot(data = srobj_17@meta.data, aes(x = srobj_17$nCount_RNA, y = srobj_17$MTpercent)) +
  geom_point(size = 2, color = 'blue') +
  labs(x = 'nCount_RNA', y = 'perc. mito') +
  scale_x_log10() +
  geom_hline(yintercept = 20, color = 'red') + 
  geom_vline(xintercept = 1400, color = 'red') +
  geom_vline(xintercept = 37000, color = 'red')
dev.off()


png(filename = "Adrienne_C3_2.png",width = 10000,height=4000,units ="px",res = 600)
ggplot(data=srobj_17@meta.data, aes(x=srobj_17$nFeature_RNA, y=srobj_17$MTpercent)) +
  geom_point(size=2, color = 'blue') +
  labs(x='nFeature_RNA', y='perc. mito') +
  scale_x_log10() +
  geom_hline(yintercept=20, color='red') + 
  geom_vline(xintercept=800, color='red') +
  geom_vline(xintercept=6200, color='red') 
dev.off()


srobj_17=subset(srobj_17,subset=nFeature_RNA>800 & nFeature_RNA<6200 & MTpercent<20 & nCount_RNA>1400 & nCount_RNA<37000)
################################################################################ End +CPI colitis C3 #17



################################################################################ Start +CPI colitis C4 #18
CountMatrix=Read10X("/Users/damianzeller/Desktop/Master_Thesis/Data/Part1/GSE144469_unzipped/C4-CD3")


srobj_18=CreateSeuratObject(CountMatrix,project ="Adrienne_C4",min.cells=3,min.features=200)
srobj_18[["MTpercent"]]=PercentageFeatureSet(srobj_18,pattern = "^MT-")


png(filename = "Adrienne_C4_1.png",width = 10000,height=4000,units ="px",res = 600)
ggplot(data = srobj_18@meta.data, aes(x = srobj_18$nCount_RNA, y = srobj_18$MTpercent)) +
  geom_point(size = 2, color = 'blue') +
  labs(x = 'nCount_RNA', y = 'perc. mito') +
  scale_x_log10() +
  geom_hline(yintercept = 20, color = 'red') + 
  geom_vline(xintercept = 1400, color = 'red') +
  geom_vline(xintercept = 37000, color = 'red')
dev.off()


png(filename = "Adrienne_C4_2.png",width = 10000,height=4000,units ="px",res = 600)
ggplot(data=srobj_18@meta.data, aes(x=srobj_18$nFeature_RNA, y=srobj_18$MTpercent)) +
  geom_point(size=2, color = 'blue') +
  labs(x='nFeature_RNA', y='perc. mito') +
  scale_x_log10() +
  geom_hline(yintercept=20, color='red') + 
  geom_vline(xintercept=800, color='red') +
  geom_vline(xintercept=6200, color='red') 
dev.off()


srobj_18=subset(srobj_18,subset=nFeature_RNA>800 & nFeature_RNA<6200 & MTpercent<20 & nCount_RNA>1400 & nCount_RNA<37000)
################################################################################ End +CPI colitis C4 #18



################################################################################ Start +CPI colitis C5 #19
CountMatrix=Read10X("/Users/damianzeller/Desktop/Master_Thesis/Data/Part1/GSE144469_unzipped/C5-CD3")


srobj_19=CreateSeuratObject(CountMatrix,project ="Adrienne_C5",min.cells=3,min.features=200)
srobj_19[["MTpercent"]]=PercentageFeatureSet(srobj_19,pattern = "^MT-")


png(filename = "Adrienne_C5_1.png",width = 10000,height=4000,units ="px",res = 600)
ggplot(data = srobj_19@meta.data, aes(x = srobj_19$nCount_RNA, y = srobj_19$MTpercent)) +
  geom_point(size = 2, color = 'blue') +
  labs(x = 'nCount_RNA', y = 'perc. mito') +
  scale_x_log10() +
  geom_hline(yintercept = 17, color = 'red') + 
  geom_vline(xintercept = 1400, color = 'red') +
  geom_vline(xintercept = 37000, color = 'red')
dev.off()


png(filename = "Adrienne_C5_2.png",width = 10000,height=4000,units ="px",res = 600)
ggplot(data=srobj_19@meta.data, aes(x=srobj_19$nFeature_RNA, y=srobj_19$MTpercent)) +
  geom_point(size=2, color = 'blue') +
  labs(x='nFeature_RNA', y='perc. mito') +
  scale_x_log10() +
  geom_hline(yintercept=17, color='red') + 
  geom_vline(xintercept=800, color='red') +
  geom_vline(xintercept=5600, color='red') 
dev.off()


srobj_19=subset(srobj_19,subset=nFeature_RNA>800 & nFeature_RNA<5600 & MTpercent<17 & nCount_RNA>1400 & nCount_RNA<37000)
################################################################################ End +CPI colitis C5 #19



################################################################################ Start +CPI colitis C6 #20
CountMatrix=Read10X("/Users/damianzeller/Desktop/Master_Thesis/Data/Part1/GSE144469_unzipped/C6-CD3")


srobj_20=CreateSeuratObject(CountMatrix,project ="Adrienne_C6",min.cells=3,min.features=200)
srobj_20[["MTpercent"]]=PercentageFeatureSet(srobj_20,pattern = "^MT-")


png(filename = "Adrienne_C6_1.png",width = 10000,height=4000,units ="px",res = 600)
ggplot(data = srobj_20@meta.data, aes(x = srobj_20$nCount_RNA, y = srobj_20$MTpercent)) +
  geom_point(size = 2, color = 'blue') +
  labs(x = 'nCount_RNA', y = 'perc. mito') +
  scale_x_log10() +
  geom_hline(yintercept = 20, color = 'red') + 
  geom_vline(xintercept = 1400, color = 'red') +
  geom_vline(xintercept = 37000, color = 'red')
dev.off()


png(filename = "Adrienne_C6_2.png",width = 10000,height=4000,units ="px",res = 600)
ggplot(data=srobj_20@meta.data, aes(x=srobj_20$nFeature_RNA, y=srobj_20$MTpercent)) +
  geom_point(size=2, color = 'blue') +
  labs(x='nFeature_RNA', y='perc. mito') +
  scale_x_log10() +
  geom_hline(yintercept=20, color='red') + 
  geom_vline(xintercept=800, color='red') +
  geom_vline(xintercept=5600, color='red') 
dev.off()


srobj_20=subset(srobj_20,subset=nFeature_RNA>800 & nFeature_RNA<5600 & MTpercent<20 & nCount_RNA>1400 & nCount_RNA<37000)
################################################################################ End +CPI colitis C6 #20



################################################################################ Start +CPI colitis C7 #21
CountMatrix=Read10X("/Users/damianzeller/Desktop/Master_Thesis/Data/Part1/GSE144469_unzipped/C7-CD3")


srobj_21=CreateSeuratObject(CountMatrix,project ="Adrienne_C7",min.cells=3,min.features=200)
srobj_21[["MTpercent"]]=PercentageFeatureSet(srobj_21,pattern = "^MT-")


png(filename = "Adrienne_C7_1.png",width = 10000,height=4000,units ="px",res = 600)
ggplot(data = srobj_21@meta.data, aes(x = srobj_21$nCount_RNA, y = srobj_21$MTpercent)) +
  geom_point(size = 2, color = 'blue') +
  labs(x = 'nCount_RNA', y = 'perc. mito') +
  scale_x_log10() +
  geom_hline(yintercept = 18, color = 'red') + 
  geom_vline(xintercept = 1600, color = 'red') +
  geom_vline(xintercept = 43000, color = 'red')
dev.off()


png(filename = "Adrienne_C7_2.png",width = 10000,height=4000,units ="px",res = 600)
ggplot(data=srobj_21@meta.data, aes(x=srobj_21$nFeature_RNA, y=srobj_21$MTpercent)) +
  geom_point(size=2, color = 'blue') +
  labs(x='nFeature_RNA', y='perc. mito') +
  scale_x_log10() +
  geom_hline(yintercept=18, color='red') + 
  geom_vline(xintercept=800, color='red') +
  geom_vline(xintercept=6500, color='red') 
dev.off()


srobj_21=subset(srobj_21,subset=nFeature_RNA>800 & nFeature_RNA<6500 & MTpercent<18 & nCount_RNA>1600 & nCount_RNA<43000)
################################################################################ End +CPI colitis C7 #21



################################################################################ Start +CPI colitis C8 #22
CountMatrix=Read10X("/Users/damianzeller/Desktop/Master_Thesis/Data/Part1/GSE144469_unzipped/C8-CD3")


srobj_22=CreateSeuratObject(CountMatrix,project ="Adrienne_C8",min.cells=3,min.features=200)
srobj_22[["MTpercent"]]=PercentageFeatureSet(srobj_22,pattern = "^MT-")


png(filename = "Adrienne_C8_1.png",width = 10000,height=4000,units ="px",res = 600)
ggplot(data = srobj_22@meta.data, aes(x = srobj_22$nCount_RNA, y = srobj_22$MTpercent)) +
  geom_point(size = 2, color = 'blue') +
  labs(x = 'nCount_RNA', y = 'perc. mito') +
  scale_x_log10() +
  geom_hline(yintercept = 25, color = 'red') + 
  geom_vline(xintercept = 1100, color = 'red') +
  geom_vline(xintercept = 47000, color = 'red')
dev.off()


png(filename = "Adrienne_C8_2.png",width = 10000,height=4000,units ="px",res = 600)
ggplot(data=srobj_22@meta.data, aes(x=srobj_22$nFeature_RNA, y=srobj_22$MTpercent)) +
  geom_point(size=2, color = 'blue') +
  labs(x='nFeature_RNA', y='perc. mito') +
  scale_x_log10() +
  geom_hline(yintercept=25, color='red') + 
  geom_vline(xintercept=800, color='red') +
  geom_vline(xintercept=6500, color='red') 
dev.off()


srobj_22=subset(srobj_22,subset=nFeature_RNA>800 & nFeature_RNA<6500 & MTpercent<25 & nCount_RNA>1100 & nCount_RNA<47000)
################################################################################ End +CPI colitis C8 #22


################################################################################ Start Object merging and Cleanup
objs <- mget(ls(pattern = "^srobj_\\d+$"))

# Enforce numeric order
objs <- objs[order(as.integer(sub("^srobj_(\\d+)$", "\\1", names(objs))))]

project_ids <- vapply(objs, Project, FUN.VALUE = character(1))

merged_obj <- merge(
  x = objs[[1]],
  y = objs[-1],
  add.cell.ids = project_ids
)

# Sanity check
head(Cells(merged_obj))
table(sub("_[^_]+$", "", Cells(merged_obj)))[1:22]

# Create disease metadata column
prefix <- sub("_[^_]+$", "", Cells(merged_obj))

merged_obj$disease <- dplyr::case_when(
  grepl("_CT\\d+$", prefix) ~ "Healthy Control",
  grepl("_NC\\d+$", prefix) ~ "CPI no colitis",
  grepl("_C\\d+$",  prefix) ~ "CPI colitis",
  TRUE ~ NA_character_
)
# Rename percentMT for consistency with other datasets
merged_obj@meta.data <- dplyr::rename(merged_obj@meta.data, percent.mt = MTpercent)
################################################################################ End Object merging and Cleanup


################################################################################ Start Find Variable Features and PCA
merged_obj=NormalizeData(merged_obj,normalization.method = "LogNormalize",scale.factor = 10000)
merged_obj=FindVariableFeatures(merged_obj,selection.method = "vst",nfeatures = 2000)

saveRDS(merged_obj, file = "/Users/damianzeller/Desktop/Master_Thesis/Data/Part1/after_fvf.rds")

merged_obj = ScaleData(merged_obj)
merged_obj = RunPCA(merged_obj)
################################################################################ End Find Variable Features and PCA


################################################################################ Start integration
merged_obj <- IntegrateLayers(object = merged_obj,
                              method = CCAIntegration,
                              orig.reduction = "pca", 
                              new.reduction = "integrated.cca",
                              verbose = FALSE)


saveRDS(merged_obj, file = "/Users/damianzeller/Desktop/Master_Thesis/Data/Part1/after_integration.rds")

merged_obj[["RNA"]] <- JoinLayers(merged_obj[["RNA"]])
################################################################################ End integration



################################################################################ Start UMAP before integration
merged_obj <- FindNeighbors(merged_obj, reduction = "pca", dims = 1:30, graph.name = c("nn.unintegrated","snn.unintegrated"))

merged_obj <- FindClusters(merged_obj, graph.name = "snn.unintegrated",
                           resolution = 0.2, cluster.name = "clusters_unintegrated")


merged_obj <- RunUMAP(merged_obj, reduction = "pca", dims = 1:30, reduction.name = "umap.unintegrated")

setwd("/Users/damianzeller/Desktop/Master_Thesis/Data/Part1/Plots_Integration")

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

png(filename = "UMAP_before_integration_clusters_res_0.2.png", width = 8000,height = 6000, units ="px", res = 600 )
DimPlot(merged_obj, reduction = "umap.unintegrated",group.by = "ident",shuffle = TRUE, label = TRUE)
dev.off()

png(filename = "DotPlot_before_integration_res_0.2.png", width = 8000,height = 6000, units ="px", res = 600 )
DotPlot(merged_obj, features = panel_2, scale = FALSE)
dev.off()

png(filename = "FeaturePlot_before_integration.png", width = 8000,height = 6000, units ="px", res = 600 )
FeaturePlot(merged_obj, features = panel_2, reduction = "umap.unintegrated", ncol = 3)
dev.off()
################################################################################ End UMAP before integration


################################################################################ Start UMAP after integration
merged_obj <- FindNeighbors(merged_obj, reduction = "integrated.cca", dims = 1:30, graph.name = c("nn.integrated.cca","snn.integrated.cca"))

merged_obj <- FindClusters(merged_obj, graph.name = "snn.integrated.cca",
                    resolution = 0.2, cluster.name = "clusters_snn.integrated.cca")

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

png(filename = "UMAP_after_integration_clusters_res_0.2.png", width = 8000,height = 6000, units ="px", res = 600 )
DimPlot(merged_obj, reduction = "umap.integrated.cca",group.by = "ident", shuffle = TRUE, label = TRUE)
dev.off()

png(filename = "DotPlot_after_integration_res_0.2.png", width = 12000,height = 6000, units ="px", res = 600 )
DotPlot(merged_obj, features = panel_2, scale = FALSE)
dev.off()

png(filename = "FeaturePlot_after_integration.png", width = 8000,height = 6000, units ="px", res = 600 )
FeaturePlot(merged_obj, features = panel_2, reduction = "umap.integrated.cca", ncol = 3)
dev.off()
################################################################################ End UMAP after integration


################################################################################ Start T-cell subsetting
#For safety
Idents(merged_obj) <- "clusters_snn.integrated.cca"

#Save the object
saveRDS(merged_obj, file = "/Users/damianzeller/Desktop/Master_Thesis/Data/Part1/all_done_GSE144469.rds")

#Subset
non_t_clusters <- "10" 
obj_T <- subset(merged_obj, idents = non_t_clusters, invert = TRUE)

#Sanity check
table(Idents(obj_T))
################################################################################ End T-cell subsetting


################################################################################ Start aligning metadata and deleting unnecessary data
obj_T@meta.data$Dataset = "GSE144469"
obj_T@meta.data$Donor = as.character(obj_T$orig.ident)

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
  
  #Correct error in naming
  obj$orig.ident <- sub("^NC55$", "NC5", obj$orig.ident)
################################################################################ End aligning metadata and deleting unnecessary data


################################################################################ Start saving patients in individual objects
out_dir <- "/Users/damianzeller/Desktop/Master_Thesis/Data/All_together/Individual_objects"

objs_by_patient <- SplitObject(out, split.by = "Donor")
  
#Order it for reproducibility
patient_ids <- sort(names(objs_by_patient))
objs_by_patient <- objs_by_patient[patient_ids]
  
for (name in names(objs_by_patient)){
file_path = file.path(out_dir, paste0(name, ".rds"))
saveRDS(objs_by_patient[name], file_path)
}
################################################################################ End saving patients in individual objects