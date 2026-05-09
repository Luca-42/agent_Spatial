#使用环境：r_spc
.libPaths()
.libPaths("/work/home/kywgroup01/tools/miniconda/envs/r_spc/lib/R/library")
library(Seurat)
library(ggplot2)
library(patchwork)
library(dplyr)
library(Matrix)
library(sctransform)
library(plyr)
library(gridExtra)
library(magrittr)
library(tidyr)
library(OpenImageR)
library(grid)
library(stringr)
library(future)
set.seed(123)
Sample.ls = c("Adult_1","Adult_2","APAP_24h_1","APAP_24h_3","APAP_72h_3","APAP_72h_5","APAP_72h_6")

liver.merge_CCA=readRDS(file = "/work/home/kywgroup01/user/spc/work/livermergeCCAljg抠图.RData")
GSE223558=readRDS(file = "/work/home/kywgroup01/user/spc/data/opendata/GSE223558/all_lineages.rds")
GSE223558sub=readRDS(file = "/work/home/kywgroup01/user/spc/data/opendata/GSE223558/sub.rds")
colnames(liver.merge_CCA@meta.data)
#liver.merge_CCA <- FindClusters(liver.merge_CCA, resolution = 0.4, verbose = FALSE)
markers <-  c(
  "Cyp3a25",
  "Cyp2c38",
  "Cyp26b1",
  "Cyp2c69",
  "Cyp2a4",
  "Cyp7a1",
  "Cyp3a11",
  "Cyp1a1",
  "Cyp2a5",
  "Cyp2c29",
  "Cyp2e1"
  )
markers <- rev(markers)
#气泡图自己
liver=liver.merge_CCA
liver <- subset(liver.merge_CCA,  sample== c("Adult_2","APAP_24h_3","APAP_72h_6"))
plot1=DotPlot(object = liver,features = rev(markers),group.by = "stage",assay = "RNA")+RotatedAxis()+
  guides(size = guide_legend("Fraction of cells in group"),color= guide_legend("Nomalized expression in group"))+
  scale_color_gradientn(colours = c("#F6F0EE","#E7CFD4","#CF9198","#AA3E53"))
print(plot1)

pdf(file=paste('/work/home/kywgroup01/user/spc/work/改数据之后的结果/cyp点亮/新-自己.pdf'),height = 8.8,width =12)
print(plot1)
dev.off()


#气泡图公开数据三个阶段
plot1=DotPlot(object = GSE223558sub,features = rev(markers),group.by = "timepoint",assay = "RNA")+RotatedAxis()+
  guides(size = guide_legend("Fraction of cells in group"),color= guide_legend("Nomalized expression in group"))+
  scale_color_gradientn(colours = c("#F6F0EE","#E7CFD4","#CF9198","#AA3E53"))
print(plot1)

pdf(file=paste('/work/home/kywgroup01/user/spc/work/改数据之后的结果/cyp点亮/新-公开3.pdf'),height = 8.8,width =12)
print(plot1)
dev.off()



#气泡图全部公开数据
plot1=DotPlot(object = GSE223558,features = rev(markers),group.by = "timepoint",assay = "RNA")+RotatedAxis()+
  guides(size = guide_legend("Fraction of cells in group"),color= guide_legend("Nomalized expression in group"))+
  scale_color_gradientn(colours = c("#F6F0EE","#E7CFD4","#CF9198","#AA3E53"))
print(plot1)

pdf(file=paste('/work/home/kywgroup01/user/spc/work/改数据之后的结果/cyp点亮/新-公开all.pdf'),height = 8.8,width =12)
print(plot1)
dev.off()

