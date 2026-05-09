#spc，使用环境r_spc(应该是这个)
library(Seurat)#v4版本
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

channel.ls = c("10um","10um","10um","20um","10um","20um","20um")
Sample.ls = c("Adult_1","Adult_2","APAP_24h_1","APAP_24h_3","APAP_72h_3","APAP_72h_5","APAP_72h_6")
Stage.ls = c("Adult","Adult","APAP_24h","APAP_24h","APAP_72h","APAP_72h","APAP_72h")
Filter.m = c(350,350,350,350,350,350,350,350,350,350,350,350,350,350,350)#过滤

liver.merge<-readRDS("/work/home/kywgroup01/user/spc/work/livermergeljg3.RData")
colnames(liver.merge@meta.data)

color.ls2 = c("#FF5733", "#33FF57", "#3357FF", "#FF33A1", "#33FFF5", "#FF8C33", "#8C33FF",
              "#FF338C", "#33FFA5", "#FFC433", "#33D4FF", "#FF3357", "#33FF8C", "#5733FF", "#FF5733",
              "#D433FF", "#FF33C4", "#57FF33", "#338CFF", "#C4FF33", "#FF33D4", "#33FFC4", "#FF8C57",
              "#5733FF", "#33FFB5", "#FF5733", "#5733FF", "#33FFDA", "#FF57B5", "#8CFF57", "#FFDA33",
              "#33B5FF")


#setwd
# 检查assay类型

# 按照样本进行分割
seurat_list <- SplitObject(liver.merge, split.by = "orig.ident")

# 独立对每个数据集的变量特征进行归一化和识别
seurat_list <- lapply(X = seurat_list, FUN = function(x) {
  x <- NormalizeData(x)
  x <- FindVariableFeatures(x, selection.method = "vst", 
                            nfeatures = 5000) # features可以自行设定
})

# 进行整合
features <- SelectIntegrationFeatures(object.list = seurat_list)
#找到整合的锚点anchors
seurat_anchors <- FindIntegrationAnchors(object.list = seurat_list, 
                                         anchor.features = features, 
                                         dims = 1:30)
# 利用anchors进行整合
seurat_int <- IntegrateData(anchorset = seurat_anchors, dims = 1:30)
saveRDS(seurat_int,file = "/work/home/kywgroup01/user/spc/work/livermergeCCAljgtmp.RData")
seurat_int=readRDS(file = "/work/home/kywgroup01/user/spc/work/livermergeCCAljgtmp.RData")
# 降维
#DefaultAssay(seurat_int) <- "integrated"
features = row.names(seurat_int)
seurat_int <- ScaleData(seurat_int, 
                        features = features,
                        verbose = FALSE
                        #vars.to.regress = c("percent.mt")
)
seurat_int <- RunPCA(seurat_int, npcs = 30, verbose = FALSE)
liver.merge_CCA <- RunUMAP(seurat_int, reduction = "pca", dims = 1:30)
liver.merge_CCA <- FindNeighbors(liver.merge_CCA, dims = 1:20)

saveRDS(liver.merge_CCA,file = "/work/home/kywgroup01/user/spc/work/livermerge抠图202574.RData")
liver.merge_CCA=readRDS(file = "/work/home/kywgroup01/user/spc/work/livermerge抠图202574.RData")
#降维聚类，多种分辨率或者确定的分辨率
set.seed(123)
liver.merge_CCA <- FindClusters(liver.merge_CCA, resolution = 0.4, verbose = FALSE)
saveRDS(liver.merge_CCA,file = "/work/home/kywgroup01/user/spc/work/livermerge抠图202574.RData")

#绘制cluster sample stage 三合一
#！！！如果用tsne就把'umap'换成'tsne'
#处理后
cluster_u <- DimPlot(liver.merge_CCA, group.by ='integrated_snn_res.0.4', reduction = "umap", label = T,shuffle = T,raster=FALSE) + 
  scale_color_manual(values = color.ls2)+ggtitle('CCA_cluster')+theme(plot.title = element_text(size=20,hjust=0.5))
sample_u <- DimPlot(liver.merge_CCA, reduction = "umap", label = F,shuffle = T,raster=FALSE,group.by='sample',order=rev(Sample.ls)) + 
  scale_color_manual(values = color.ls2)+ggtitle('CCA_sample')+theme(plot.title = element_text(size=20,hjust=0.5))
stage_u <- DimPlot(liver.merge_CCA, reduction = "umap", label = F,shuffle = T,raster=FALSE,group.by='stage',order=unique(Stage.ls)) + 
  scale_color_manual(values = color.ls2[2:length(color.ls2)])+ggtitle('CCA_stage')+theme(plot.title = element_text(size=20,hjust=0.5))

cluster_u
sample_u
stage_u

plotcombin_u=CombinePlots(list(cluster_u,sample_u,stage_u,tsne_u))
plotcombin_u
#处理前(运行不了)
# 首先识别高变基因
features = row.names(liver.merge)
liver.merge <- ScaleData(liver.merge,      #（不加这个跑不了哦）
                        features = features,
                        verbose = FALSE
                        #vars.to.regress = c("percent.mt")
)
liver.merge <- NormalizeData(liver.merge)
liver.merge <- FindVariableFeatures(liver.merge, selection.method = "vst", nfeatures = 2000)

# 然后运行PCA
liver.merge <- RunPCA(liver.merge, npcs = 30, verbose = FALSE)
liver.merge <- RunUMAP(liver.merge, reduction = "pca", dims = 1:30)
liver.merge <- FindNeighbors(liver.merge, dims = 1:20)

cluster_un <- DimPlot(liver.merge, reduction = "umap", label = T,shuffle = T,raster=FALSE) + 
  scale_color_manual(values = color.ls2)+ggtitle('merge_cluster')+theme(plot.title = element_text(size=20,hjust=0.5))
sample_un <- DimPlot(liver.merge, reduction = "umap", label = F,shuffle = T,raster=FALSE,group.by='sample',order=rev(Sample.ls)) + 
  scale_color_manual(values = color.ls2)+ggtitle('merge_sample')+theme(plot.title = element_text(size=20,hjust=0.5))
stage_un <- DimPlot(liver.merge, reduction = "umap", label = F,shuffle = T,raster=FALSE,group.by='stage',order=rev(unique(Stage.ls))) + 
  scale_color_manual(values = c("#FF5733", "#5733FF", "#33FFDA", "#FF57B5", "#8CFF57"))+ggtitle('merge_stage')+theme(plot.title = element_text(size=20,hjust=0.5))

cluster_un
sample_un
stage_un

pdf(file ="/work/home/kywgroup01/user/spc/work/改数据之后的结果/数据整合/sample_merge.pdf",width=8.8,height=8.8)
print(sample_un)
dev.off()

#整合
plotcombin_un=CombinePlots(list(cluster_un,sample_un,stage_un,tsne_un))
plotcombin_un

