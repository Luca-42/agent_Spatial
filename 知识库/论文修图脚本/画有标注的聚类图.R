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
setwd("/work/home/kywgroup01/user/spc/work")

liver.merge_CCA<-readRDS("/work/home/kywgroup01/user/spc/work/livermergeCCAljgfinal.RData")
colnames(liver.merge_CCA@meta.data)

color.ls2 = c("#FF5733", "#33FF57", "#3357FF", "#FF33A1", "#33FFF5", "#FF8C33", "#8C33FF",
              "#FF338C", "#33FFA5", "#FFC433", "#33D4FF", "#FF3357", "#33FF8C", "#5733FF", "#FF5733",
              "#D433FF", "#FF33C4", "#57FF33", "#338CFF", "#C4FF33", "#FF33D4", "#33FFC4", "#FF8C57",
              "#5733FF", "#33FFB5", "#FF5733", "#5733FF", "#33FFDA", "#FF57B5", "#8CFF57", "#FFDA33",
              "#33B5FF")

set.seed(123)
#liver.merge_CCA <- FindClusters(liver.merge_CCA, resolution = 0.4, verbose = FALSE)
celltype <- c(
  "0" = "Necrotic tissue",
  "1" = "Hepatocyte 1",
  "2" = "Hepatocyte 2",
  "3" = "Hepatocyte 3",
  "4" = "Hepatocyte 4",
  "5" = "Hepatocyte 5",
  "6" = "Immune&Progenitor cell",
  "7" = "Stellate cell",
  "8" = "Endothelial cell",
  "9" = "Cholangiocyte"
)
liver.merge_CCA[['celltype']] = base::unname(celltype[liver.merge_CCA@meta.data$seurat_clusters])
colnames(liver.merge_CCA@meta.data)


cluster_u <- DimPlot(liver.merge_CCA, group.by ='celltype', reduction = "umap", label = T,shuffle = T,raster=FALSE) + 
  scale_color_manual(values = color.ls2)+ggtitle('CCA_cluster')+theme(plot.title = element_text(size=20,hjust=0.5))
cluster_u

pdf(file=paste('/work/home/kywgroup01/user/spc/work/改数据之后的结果/聚类图/有注释的umap.pdf'),height = 6,width =8)
print(cluster_u)
dev.off()

