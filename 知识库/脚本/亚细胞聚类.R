#spc，使用环境r_spc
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

#spc再聚类
#提取-------------------
liver.merge_CCA=readRDS("/work/home/kywgroup01/user/spc/work/livermergeCCAljgfinal.RData")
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
table(liver.merge_CCA$integrated_snn_res.0.4)
Cells.sub <- subset(liver.merge_CCA@meta.data, celltype=="Immune&Progenitor cell")
summary(Cells.sub$seurat_clusters)
scRNAsub <- subset(liver.merge_CCA, cells=row.names(Cells.sub))

#降维聚类-------------------
scRNAsub <- FindVariableFeatures(scRNAsub, selection.method = "vst", nfeatures = 2000)
scRNAsub <- RunPCA(scRNAsub, features = VariableFeatures(scRNAsub))
ElbowPlot(scRNAsub, ndims=20, reduction="pca")
scRNAsub <- FindNeighbors(scRNAsub, dims = 1:10) 
scRNAsub <- FindClusters(scRNAsub, resolution = 0.5)
scRNAsub <- RunUMAP(scRNAsub, reduction = "pca", dims = 1:30)
table(scRNAsub@meta.data$seurat_clusters)

#颜色----------------------
color.ls2 = c("#FF5733", "#33FF57", "#3357FF", "#FF33A1", "#33FFF5", "#FF8C33", "#8C33FF",
              "#FF338C", "#33FFA5", "#FFC433", "#33D4FF", "#FF3357", "#33FF8C", "#5733FF", "#FF5733",
              "#D433FF", "#FF33C4", "#57FF33", "#338CFF", "#C4FF33", "#FF33D4", "#33FFC4", "#FF8C57",
              "#5733FF", "#33FFB5", "#FF5733", "#5733FF", "#33FFDA", "#FF57B5", "#8CFF57", "#FFDA33",
              "#33B5FF")
cluster_u <- DimPlot(scRNAsub, group.by ='seurat_clusters', reduction = "umap", label = T,shuffle = T,raster=FALSE) + 
  scale_color_manual(values = color.ls2)+ggtitle('CCA_cluster')+theme(plot.title = element_text(size=20,hjust=0.5))
cluster_u

#细胞比例------------------
library(ggplot2)
library(ggprism)
library(reshape)
library(ggalluvial)
table(scRNAsub$seurat_clusters)#查看各组细胞数
prop.table(table(Idents(scRNAsub)))
#prop.table(table(scRNAsub$celltype))
table(Idents(scRNAsub), scRNAsub$sample)#可以选择stage/sample
#table(Idents(scRNAsub), scRNAsub$stage)#可以选择stage/sample
Cellratio <- prop.table(table(Idents(scRNAsub), scRNAsub$sample), margin = 2)#细胞比例
#Cellratio <- table(Idents(scRNAsub), scRNAsub$sample)#细胞数量
Cellratio <- as.data.frame(Cellratio)
allcolour=c("#DC143C","#0000FF","#20B2AA","#FFA500","#9370DB","#98FB98","#F08080","#1E90FF","#7CFC00","#FFFF00",
            "#808000","#FF00FF","#FA8072","#7B68EE","#9400D3","#800080","#A0522D","#D2B48C","#D2691E","#87CEEB","#40E0D0","#5F9EA0",
            "#FF1493","#0000CD","#008B8B","#FFE4B5","#8A2BE2","#228B22","#E9967A","#4682B4","#32CD32","#F0E68C","#FFFFE0","#EE82EE",
            "#FF6347","#6A5ACD","#9932CC","#8B008B","#8B4513","#DEB887")
library(ggplot2)
pdf(file=paste('/work/home/kywgroup01/user/spc/work/改数据之后的结果/亚聚类/细胞比例(按sample).pdf'),height = 8.8,width =12)
plot1=ggplot(Cellratio) + 
  geom_bar(aes(x =Var2, y= Freq, fill = Var1),stat = "identity",width = 0.7,size = 0.5,colour = '#222222')+ 
  theme_classic() +
  labs(x='Sample',y = 'Ratio')+
  scale_fill_manual(values = allcolour)+
  theme(panel.border = element_rect(fill=NA,color="black", size=0.5, linetype="solid"))
print(plot1)
dev.off()

#气泡图-----------------
pdf(file=paste('/work/home/kywgroup01/user/spc/work/改数据之后的结果/亚聚类/marker0.5_2.pdf'),height = 6,width =8.8)
markers <-  c(
  "Vsig4",
  "Adgre1",
  "Afp",
  "Krt19","Cd3e", "Cd4", "Cd8a", "Il2ra", "Cd44", "Ptprc", "Foxp3", "Sell","Itgax", "Cd80", "Cd83", "Ly6c1", "Ly6c2", "Ly6g", "Nt5e", "Acta2", "Des", "Itga1", "Cxcr6", "Klrb1c", "Cd22"
)
plot1=DotPlot(object = scRNAsub,features = rev(markers),group.by = "seurat_clusters",assay = "RNA")+RotatedAxis()+
  guides(size = guide_legend("Fraction of cells in group"),color= guide_legend("Nomalized expression in group"))+
  scale_color_gradientn(colours = c("#F6F0EE","#E7CFD4","#CF9198","#AA3E53"))
#colours = c("#E8F4F0","#C6E3D8","#99BDBD","#509579","#1A3B30") colours = c("#E8F4F0","#C6E3D8","#99BDBD","#509579","#1A3B30")

print(plot1)
dev.off()

