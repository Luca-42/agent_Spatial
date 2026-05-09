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

# 所有分辨率值
resolution_values <- c(0.3, 0.4, 0.5, 0.6, 0.7, 0.8)
# 遍历每个分辨率
for (res in resolution_values) {
  # 读取数据
  liver.merge_CCA=readRDS(file = "/work/home/kywgroup01/user/spc/work/livermergeCCAljg2.RData")
  # 聚类
  liver.merge_CCA <- FindClusters(liver.merge_CCA, resolution = res, verbose = FALSE)
  colnames(liver.merge_CCA@meta.data)
  # 快速找marker
  sc.s=sample(colnames(liver.merge_CCA),)
  sc.s=subset(liver.merge_CCA,downsample=1000)
  table(sc.s@meta.data$seurat_clusters)
  markers <- FindAllMarkers(sc.s,group.by = paste('integrated_snn_res',res,sep ="."), only.pos = F, min.pct = 0.7, logfc.threshold = 0.25)#0.25一定要有
  top10 <- markers %>% group_by(cluster) %>% top_n(n = 10, wt = avg_log2FC)
  #缩放选项：对所有基因缩放，对top基因缩放，不缩放
  markerdata=ScaleData(sc.s,features = as.character(unique(top10$gene)),assay = "RNA")

  # 绘制热图
  heatmap <-DoHeatmap(markerdata, features = top10$gene, size = 5) + NoLegend() + theme(text = element_text(size = 5))
  # 显示与保存图形
  print(heatmap)
  ggsave(paste0("/work/home/kywgroup01/user/spc/work/改数据之后的结果/热图与高变基因/heatmap_res_", res, ".pdf"), plot = heatmap, width = 10, height = 8)
  
  #清除数据
  rm(liver.merge_CCA)
  rm(sc.s)
  rm(markers)
  rm(top10)
  rm(markerdata)
  rm(heatmap)
  }
