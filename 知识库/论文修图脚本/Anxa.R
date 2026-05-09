#使用环境：r_spc
.libPaths()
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

liver.merge_CCA=readRDS(file = "/work/home/kywgroup01/user/spc/work/livermergeCCAljgfinal.RData")
colnames(liver.merge_CCA@meta.data)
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
# 首先定义celltype映射关系和顺序

liver <- subset(liver.merge_CCA,  celltype== c("Hepatocyte 1","Hepatocyte 2","Hepatocyte 3","Hepatocyte 4", "Hepatocyte 5"))

GSE223558=readRDS("/work/home/kywgroup01/user/spc/data/opendata/GSE223558/all_lineages.rds")


#气泡图
pdf(file=paste('/work/home/kywgroup01/user/spc/work/改数据之后的结果/细胞移动/Anxa-肝细胞公开.pdf'),height =6,width =8)
markers <- c("Anxa2","Anxa1","Anxa3")
plot1=DotPlot(object = GSE223558,features = rev(markers),group.by = "anno",assay = "RNA")+RotatedAxis()+
  guides(size = guide_legend("Fraction of cells in group"),color= guide_legend("Nomalized expression in group"))+
  scale_color_gradientn(colours = c("#F6F0EE","#E7CFD4","#CF9198","#AA3E53"))
print(plot1)
dev.off()

#小提琴图
# 设置输出PDF文件
pdf(file = paste0('/work/home/kywgroup01/user/spc/work/改数据之后的结果/癌症/marker0.4_violin.pdf'), height = 8.8, width = 12)

# 定义基因标记
markers <- c(
  "Col3a1",
  "Col1a1"
  )

violin_list <- VlnPlot(
  object = liver.merge_CCA,
  features = markers,  # 保持原始基因顺序
  group.by = "sample",
  assay = "RNA",
  pt.size = 0,          # 隐藏数据点
  combine = FALSE       # 返回单独图形列表
)


# 自定义每个小提琴图
for (i in seq_along(violin_list)) {
  violin_list[[i]] <- violin_list[[i]] + 
    ggtitle(markers[i]) +                 # 添加基因标题
    theme(
      axis.title.x = element_blank(),      # 隐藏X轴标题
      axis.text.x = element_text(angle = 45, hjust = 1),  # 旋转X轴标签
      plot.title = element_text(hjust = 0.5, face = "bold")  # 居中标题
    ) +
    scale_fill_manual(values = rep("#20B2AA", nlevels(liver.merge_CCA)))  # 统一颜色
}

# 组合图形（4行1列）
combined_plot <- cowplot::plot_grid(plotlist = violin_list, nrow = 2)
# 打印图形
print(combined_plot)
# 关闭图形设备
dev.off()

# 过滤后的小提琴图(如果小提琴图是一条竖线)
p<-VlnPlot(liver.merge_CCA, markers,assay = "RNA",slot = "data")
head(p$data)
p=VlnPlot(
  object = subset(liver.merge_CCA,rna_Anxa2 > 0),
  features = markers,  # 保持原始基因顺序
  group.by = "sample",
  assay = "RNA",
  pt.size = 0,          # 隐藏数据点
)
print(p)



#细胞比例柱状图
library(ggplot2)
library(ggprism)
library(reshape)
library(ggalluvial)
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

