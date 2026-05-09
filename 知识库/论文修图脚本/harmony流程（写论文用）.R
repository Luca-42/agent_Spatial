#环境：r_spc3
library(Matrix)
library(Seurat)
library(ggplot2)
library(patchwork)
library(dplyr)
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

#pca降维聚类
liver.merge <- SCTransform(liver.merge, verbose = FALSE)
VariableFeatures(liver.merge[["SCT"]]) <- rownames(liver.merge[["SCT"]]@scale.data) # 6480. In the merged object, the genes in the scale.data are the intersected genes
liver.merge <- RunPCA(liver.merge, assay = "SCT", verbose = T)
liver.merge <- RunUMAP(liver.merge, reduction = "pca",dims = 1:30, verbose = FALSE)
liver.merge <- FindNeighbors(liver.merge, dims = 1:30, verbose = FALSE)
liver.merge <- FindClusters(liver.merge, resolution = 1.2, verbose = FALSE)

setwd("/work/home/kywgroup01/user/spc/work")


#harmony去批次
library(harmony)
liver.merge_harmony <-liver.merge
liver.merge_harmony <- RunHarmony(liver.merge_harmony, group.by.vars = "orig.ident")
liver.merge_harmony <- FindNeighbors(liver.merge_harmony, reduction = "harmony", dims = 1:30) %>% FindClusters(resolution = 1.2)
liver.merge_harmony <- RunUMAP(liver.merge_harmony, reduction = "harmony", dims = 1:30)
DimPlot(liver.merge_harmony, reduction = "umap", label = T,shuffle = T,raster=FALSE,group.by='stage') + 
  scale_color_manual(values = color.ls2)
saveRDS(liver.merge_harmony,file = "/work/home/kywgroup01/user/spc/work/livermergeharmonyljg.RData")
#gc()
liver.merge_harmony=readRDS(file = "/work/home/kywgroup01/user/spc/work/livermergeharmonyljg.RData")
#绘制cluster sample stage 三合一
cluster_u <- DimPlot(liver.merge_harmony, reduction = "umap", label = F,shuffle = T,raster=FALSE) + 
  scale_color_manual(values = color.ls2)+ggtitle('Harmony')+theme(plot.title = element_text(size=20,hjust=0.5))
sample_u <- DimPlot(liver.merge_harmony, reduction = "umap", label = F,shuffle = T,raster=FALSE,group.by='sample',order=rev(Sample.ls)) + 
  scale_color_manual(values = color.ls2)+ggtitle('Harmony')+theme(plot.title = element_text(size=20,hjust=0.5))
stage_u <- DimPlot(liver.merge_harmony, reduction = "umap", label = F,shuffle = T,raster=FALSE,group.by='stage',order=unique(Stage.ls)) + 
  scale_color_manual(values = color.ls2[2:length(color.ls2)])+ggtitle('Harmony')+theme(plot.title = element_text(size=20,hjust=0.5))
cluster_u
sample_u
stage_u

pdf(file ="/work/home/kywgroup01/user/spc/work/改数据之后的结果/数据整合/sample_Harmony2.pdf",width=6,height=6)
print(sample_u)
dev.off()




cluster_un <- DimPlot(liver.merge, reduction = "umap", label = F,shuffle = T,raster=FALSE) + 
  scale_color_manual(values = color.ls2)+ggtitle('SCT+merge')+theme(plot.title = element_text(size=20,hjust=0.5))
sample_un <- DimPlot(liver.merge, reduction = "umap", label = F,shuffle = T,raster=FALSE,group.by='sample',order=rev(Sample.ls)) + 
  scale_color_manual(values = color.ls2)+ggtitle('SCT+merge')+theme(plot.title = element_text(size=20,hjust=0.5))
stage_un <- DimPlot(liver.merge, reduction = "umap", label = F,shuffle = T,raster=FALSE,group.by='stage',order=rev(unique(Stage.ls))) + 
  scale_color_manual(values = c("#FF5733", "#5733FF", "#33FFDA", "#FF57B5", "#8CFF57"))+ggtitle('SCT+merge')+theme(plot.title = element_text(size=20,hjust=0.5))
cluster_un
sample_un
stage_un


#找高变基因
markers <- FindAllMarkers(liver.merge_harmony, only.pos = TRUE, min.pct = 0.25, logfc.threshold = 0.5)
top30 <- markers %>% group_by(cluster) %>% top_n(n = 30, wt = avg_log2FC)
top30_1 <- markers %>%
  group_by(cluster) %>%                          # 按 cluster 分组
  slice_max(order_by = avg_log2FC, n = 30) %>%   # 选择每个集群中 avg_log2FC 最大的前30个基因
  arrange(cluster, desc(avg_log2FC))     
write.table(top30,file = "/work/home/kywgroup01/user/spc/work/top30.txt",sep = "\t",row.names = FALSE, col.names = TRUE, quote = FALSE)
write.table(top30_1,file = "/work/home/kywgroup01/user/spc/work/top30_1.txt",sep = "\t",row.names = FALSE, col.names = TRUE, quote = FALSE)
top10 <- markers %>% group_by(cluster) %>% top_n(n = 10, wt = avg_log2FC)
write.table(top10,file = "/work/home/kywgroup01/user/spc/work/top10.txt",sep = "\t",row.names = FALSE, col.names = TRUE, quote = FALSE)

#热图
top5 <- markers %>% group_by(cluster) %>% top_n(n = 5, wt = avg_log2FC)
markerdata=ScaleData(liver.merge_harmony,features = as.character(unique(top5$gene)),assay = "RNA")
pdf(file = paste("cluster_top10gene_heatmap.pdf",sep =""), width=8.8, height=8.8)
plot4<-DoHeatmap(markerdata,
          features = as.character(unique(top5$gene)),
          group.by = "seurat_clusters",
          assay = "RNA")
print(plot4)
dev.off()