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

liver.merge_CCA=readRDS('/work/home/kywgroup01/user/spc/work/livermergeCCAljg.RData')

colnames(liver.merge_CCA@meta.data)
table(liver.merge_CCA@meta.data$integrated_snn_res.0.4)
# 统计不同分辨率的聚类数量
sapply(grep("^integrated_snn_res", colnames(liver.merge_CCA@meta.data), value = TRUE), function(x) {
  length(unique(liver.merge_CCA@meta.data[[x]]))
})
#提取counts，平均基因表达
liver_counts=LayerData(liver.merge_CCA,assay = "RNA",layer ='counts' )
liver_av = AverageExpression(liver.merge_CCA,assay="RNA")

#快速找marker
sc.s=sample(colnames(liver.merge_CCA),)
sc.s=subset(liver.merge_CCA,downsample=1000)
table(sc.s@meta.data$seurat_clusters)
markers <- FindAllMarkers(sc.s,group.by = 'integrated_snn_res.0.4', only.pos = F, min.pct = 0.7, logfc.threshold = 0.5)#0.25一定要有
top10 <- markers %>% group_by(cluster) %>% top_n(n = 10, wt = avg_log2FC)
#缩放选项：对所有基因缩放，对top基因缩放，不缩放
markerdata=ScaleData(sc.s,features = as.character(unique(top10$gene)),assay = "RNA")
#markerdata <-ScaleData(object=sc.s, features = rownames(sc.s))
#markerdata=sc.s
#画图
pdf(file = paste("/work/home/kywgroup01/user/spc/work/cca去批次/0.4Heatmap.pdf",sep =""),width=8.8,height=8.8)
plot4 <- DoHeatmap(markerdata, features = top10$gene, size = 5) + NoLegend() + theme(text = element_text(size = 5))
print(plot4)
dev.off()




#找高变基因
markers <- FindAllMarkers(liver.merge_CCA,group.by = 'integrated_snn_res.0.4', only.pos = TRUE, min.pct = 0.7, logfc.threshold = 0.5)#0.25一定要有
saveRDS(markers,file = "/work/home/kywgroup01/user/spc/work/markers.RData")

top30 <- markers %>% group_by(cluster) %>% top_n(n = 30, wt = avg_log2FC)
top30_1 <- markers %>%
  group_by(cluster) %>%                          # 按 cluster 分组
  slice_max(order_by = avg_log2FC, n = 30) %>%   # 选择每个集群中 avg_log2FC 最大的前30个基因
  arrange(cluster, desc(avg_log2FC))     
write.table(top30_1,file = "/work/home/kywgroup01/user/spc/work/cca去批次/integrated_snn_res.0.4top30.txt",sep = "\t",row.names = FALSE, col.names = TRUE, quote = FALSE)
#热图
top5 <- markers %>% group_by(cluster) %>% top_n(n = 5, wt = avg_log2FC)
markerdata=ScaleData(liver.merge_CCA,features = as.character(unique(top5$gene)),assay = "RNA")
pdf(file = paste("/work/home/kywgroup01/user/spc/work/cca去批次/0.4Heatmap.pdf",sep =""),width=8.8,height=8.8)
plot4 <- DoHeatmap(liver.merge_CCA, features = top5$gene, size = 5) + NoLegend() + theme(text = element_text(size = 5))
print(plot4)
dev.off()



