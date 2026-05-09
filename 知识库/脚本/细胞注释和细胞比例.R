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
# 数据读取与注释--------------------------------------------
liver.merge_CCA=readRDS(file = "/work/home/kywgroup01/user/spc/work/livermergeCCAljg2.RData")
colnames(liver.merge_CCA@meta.data)


liver.merge_CCA <- FindClusters(liver.merge_CCA, resolution = 0.4, verbose = FALSE)
DimPlot(liver.merge_CCA,label = T)

# 假设你的cluster数字与细胞类型对应如下（请务必根据实际数据修改！）
celltype <- c(
  "0" = "Necrotic tissue",
  "1" = "Hepatocyte 1",
  "2" = "Hepatocyte 2",
  "3" = "Hepatocyte 3",
  "4" = "Hepatocyte 4",
  "5" = "Hepatocyte 5",
  "6" = "Macrophages&Stellate cell",
  "7" = "Stellate cell",
  "8" = "Endothelial cell",
  "9" = "Cholangiocyte"
)
liver.merge_CCA[['celltype']] = base::unname(celltype[liver.merge_CCA@meta.data$seurat_clusters])
colnames(liver.merge_CCA@meta.data)
#气泡图--------------------------------
#某些情况下，下面两行可能需要注释掉
desired_order <- c("Necrotic tissue","Hepatocyte 1","Hepatocyte 2","Hepatocyte 3","Hepatocyte 4","Hepatocyte 5","Immune&Progenitor cell","Stellate cell","Endothelial cell","Cholangiocyte")
liver.merge_CCA[['celltype']] <- factor(liver.merge_CCA[['celltype']])   #报错可能不影响什么
#气泡图
pdf(file=paste('/work/home/kywgroup01/user/spc/work/改数据之后的结果/细胞比例与marker点亮/marker0.4.pdf'),height = 8.8,width =12)
markers <-  c(
  "Nr1h5",
  "Ntm",
  "Lcn2",
  "Cxcl1",
  "Vsig4",
  "Adgre1",
  "Lyz2",
  "Col1a1",
  "Etnppl",
  "Cyp2f2",
  "Cyp2c38",
  "Slc1a2",
  "Glul",
  "Cdk8",
  "Camk1d",
  "Scd1",
  "Mup3",
  "Shisa9",
  "Fbxl7",
  "Scara3",
  "Spp1"
)
plot1=DotPlot(object = liver.merge_CCA,features = rev(markers),group.by = "celltype",assay = "RNA")+RotatedAxis()+
  guides(size = guide_legend("Fraction of cells in group"),color= guide_legend("Nomalized expression in group"))+
  scale_color_gradientn(colours = c("#F6F0EE","#E7CFD4","#CF9198","#AA3E53"))
print(plot1)
dev.off()


#细胞比例柱状图--------------------------------------
library(ggplot2)
library(ggalluvial)
#没有也行的包
#library(ggprism)
#library(reshape)
table(liver.merge_CCA$celltype)#查看各组细胞数
prop.table(table(Idents(liver.merge_CCA)))
#prop.table(table(liver.merge_CCA$celltype))
table(Idents(liver.merge_CCA), liver.merge_CCA$sample)#可以选择stage/sample
#table(Idents(liver.merge_CCA), liver.merge_CCA$stage)#可以选择stage/sample
Cellratio <- prop.table(table(Idents(liver.merge_CCA), liver.merge_CCA$sample), margin = 2)#计算各组样本不同细胞群比例
#Cellratio <- prop.table(table(liver.merge_CCA$celltype, liver.merge_CCA$sample), margin = 2)#计算各组样本不同细胞群比例
Cellratio <- as.data.frame(Cellratio)
allcolour=c("#DC143C","#0000FF","#20B2AA","#FFA500","#9370DB","#98FB98","#F08080","#1E90FF","#7CFC00","#FFFF00",
            "#808000","#FF00FF","#FA8072","#7B68EE","#9400D3","#800080","#A0522D","#D2B48C","#D2691E","#87CEEB","#40E0D0","#5F9EA0",
            "#FF1493","#0000CD","#008B8B","#FFE4B5","#8A2BE2","#228B22","#E9967A","#4682B4","#32CD32","#F0E68C","#FFFFE0","#EE82EE",
            "#FF6347","#6A5ACD","#9932CC","#8B008B","#8B4513","#DEB887")
library(ggplot2)
pdf(file=paste('/work/home/kywgroup01/user/spc/work/改数据之后的结果/细胞比例与marker点亮/细胞比例(按sample).pdf'),height = 8.8,width =12)
plot1=ggplot(Cellratio) + 
  geom_bar(aes(x =Var2, y= Freq, fill = Var1),stat = "identity",width = 0.7,size = 0.5,colour = '#222222')+ 
  theme_classic() +
  labs(x='Sample',y = 'Ratio')+
  scale_fill_manual(values = allcolour)+
  theme(panel.border = element_rect(fill=NA,color="black", size=0.5, linetype="solid"))
print(plot1)
dev.off()


#个性化绘图------------------------------------------
liver.merge_CCA=readRDS(file = "/work/home/kywgroup01/user/spc/work/livermergeCCAljgfinal.RData")
liver.merge_CCA[['celltype']] = base::unname(celltype[liver.merge_CCA@meta.data$seurat_clusters])

# 1/部分细胞比例柱状图
#选择部分细胞：
A=c('Stellate cell',"Macrophages&Stellate cell")

#subset
library(ggplot2)
library(ggalluvial)
table(liver.merge_CCA$celltype)#查看各组细胞数
liver.sub=subset(liver.merge_CCA,celltype %in% A)

allcolour=c("#DC143C","#0000FF","#20B2AA","#FFA500","#9370DB","#98FB98","#F08080","#1E90FF","#7CFC00","#FFFF00",
            "#808000","#FF00FF","#FA8072","#7B68EE","#9400D3","#800080","#A0522D","#D2B48C","#D2691E","#87CEEB","#40E0D0","#5F9EA0",
            "#FF1493","#0000CD","#008B8B","#FFE4B5","#8A2BE2","#228B22","#E9967A","#4682B4","#32CD32","#F0E68C","#FFFFE0","#EE82EE",
            "#FF6347","#6A5ACD","#9932CC","#8B008B","#8B4513","#DEB887")

#绘制相对值
Cellratio <- prop.table(table(Idents(liver.sub), liver.sub$stage), margin = 2)#计算各组样本不同细胞群比例
Cellratio <- as.data.frame(Cellratio)
plot1=ggplot(Cellratio) + 
  geom_bar(aes(x =Var2, y= Freq, fill = Var1),stat = "identity",width = 0.7,size = 0.5,colour = '#222222')+ 
  theme_classic() +
  labs(x='stage',y = 'Ratio')+
  scale_fill_manual(values = allcolour)+
  theme(panel.border = element_rect(fill=NA,color="black", size=0.5, linetype="solid"))
print(plot1)

#绘制绝对值
Cellcount <- as.data.frame(table(Idents(liver.sub), liver.sub$stage))
colnames(Cellcount) <- c("celltype", "stage", "Count")
Cellcount$celltype <- as.character(Cellcount$celltype)
Cellcount$celltype = base::unname(celltype[Cellcount$celltype])

plot2 <- ggplot(Cellcount) + 
  geom_bar(aes(x = stage, y = Count, fill = celltype), 
           stat = "identity", 
           width = 0.7, 
           size = 0.5, 
           colour = '#222222') + 
  theme_classic() +
  labs(x = 'stage', y = 'Cell Count') +
  scale_fill_manual(values = allcolour) +
  theme(panel.border = element_rect(fill = NA, color = "black", size = 0.5, linetype = "solid"))
print(plot2)
