#使用环境r_spc（v4）r_spc3（v5）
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

#读取与预处理函数
LoadPixelInTissue <- function(i){
  data1 = read.table(data_path.ls2[i], header = TRUE, sep = "\t", row.names = 1)
  data2 <- read.csv(paste("/work/home/kywgroup01/user/spc/work/",data_path.ls[i],"/new_stat.csv",sep = ''))
  bxa <- data2["bxa"]
  jiaoji <- merge(data1, bxa, by.x = "row.names", by.y = "bxa")
  rownames(jiaoji) <- jiaoji[,1]
  jiaoji <- jiaoji[,-1]
  data <- t(jiaoji)
  count.m <- Matrix(as.matrix(data), sparse = F)
  #
  liver = CreateSeuratObject(counts = count.m, project = Sample.ls[i], assay = "RNA")
  liver$channel = channel.ls[i]
  liver$stage = Stage.ls[i]
  liver$coord = paste0(Sample.ls[i],"x",row.names(liver@meta.data))
  liver$sample = Sample.ls[i]
  liver$nA = as.integer(str_split_fixed(liver$coord,"X|x",3)[,2])
  liver$nB = as.integer(str_split_fixed(liver$coord,"X|x",3)[,3])
  liver.subset = liver[,liver$nCount_RNA > Filter.m[i]]
  return(liver.subset)
}
#数据路径
data_path.ls=c('Adult-1-10um-23.9.2_merge',
               'Adult-8-10um-230609_merge',
               'APAP-24h-1-10um-230807_merge',
               'APAP-24h-3-20um-230807_merge',
               'APAP-72h-3-10um-230817_merge',
               'APAP-72h-5-20um-230817_merge',
               'APAP-72h-6-20um-230817_merge'
)
data_path.ls2=c()
n=0
for(i in data_path.ls){
  n=n+1
  j<-paste("/work/home/kywgroup01/user/spc/work/",i,"/",i,".symbol.tsv",sep = '')
  print(j)
  data_path.ls2[n]=j
}
channel.ls = c("10um","10um","10um","20um","10um","20um","20um")
Sample.ls = c("Adult_1","Adult_8","APAP_24h_1","APAP_24h_3","APAP_72h_3","APAP_72h_5","APAP_72h_6")
Stage.ls = c("Adult","Adult","APAP_24h","APAP_24h","APAP_72h","APAP_72h","APAP_72h")
Filter.m = c(350,350,350,350,350,350,350,350,350,350,350,350,350,350,350)#过滤

Adult_1 = LoadPixelInTissue(1)
Adult_8 = LoadPixelInTissue(2)
APAP_24h_1= LoadPixelInTissue(3)
APAP_24h_3= LoadPixelInTissue(4)
APAP_72h_3= LoadPixelInTissue(5)
APAP_72h_5= LoadPixelInTissue(6)
APAP_72h_6= LoadPixelInTissue(7)


#merge到一起，画图，保存
liver.merge <- merge(Adult_1, y = c(Adult_8,APAP_24h_1,APAP_24h_3,APAP_72h_3,APAP_72h_5,APAP_72h_6), add.cell.ids = Sample.ls[1:7], project = "liver", merge.data = T)
liver.merge$percent.mt <- PercentageFeatureSet(liver.merge, pattern = "^mt.")
liver.merge$percent.rRNA <- PercentageFeatureSet(liver.merge, pattern = "^n.R")
plot=VlnPlot(liver.merge,
             features = c("nFeature_RNA", "nCount_RNA", "percent.mt"), 
             pt.size=0.01,
             split.by = 'orig.ident',
             ncol = 3)
print(plot)


saveRDS(liver.merge,file = "/work/home/kywgroup01/user/spc/work/livermerge抠图202574.RData")
rm(list = ls()) 
gc()  # 强制垃圾回收，返回内存使用情况