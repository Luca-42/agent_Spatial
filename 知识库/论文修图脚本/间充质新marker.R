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
GSE223558=readRDS("/work/home/kywgroup01/user/spc/data/opendata/GSE223558/all_lineages.rds")
colnames(liver.merge_CCA@meta.data)

#基因： Ntm Nr1h5 

#气泡图-----------------

markers <- c(
  "Ntm",
  "Nr1h5"
  )
plot1=DotPlot(object = liver.merge_CCA,features = rev(markers),group.by = "celltype",assay = "RNA")+RotatedAxis()+
  guides(size = guide_legend("Fraction of cells in group"),color= guide_legend("Nomalized expression in group"))+
  scale_color_gradientn(colours = c("#F6F0EE","#E7CFD4","#CF9198","#AA3E53"))
print(plot1)

pdf(file=paste('/work/home/kywgroup01/user/spc/work/改数据之后的结果/细胞比例与marker点亮/间充质/marker间充质自己.pdf'),height = 6,width =8.8)
print(plot1)
dev.off()

#小提琴图---------------------
# 定义基因标记
markers <- c(
  "Ntm",
  "Nr1h5"
  )

violin_list <- VlnPlot(
  object = liver.merge_CCA,
  features = markers,  # 保持原始基因顺序
  group.by = "celltype",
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
    scale_fill_manual(values = rep("#CF9198", nlevels(liver.merge_CCA)))  # 统一颜色
}

# 组合图形（4行1列）
combined_plot <- cowplot::plot_grid(plotlist = violin_list, nrow = 2)
print(combined_plot)

#保存
pdf(file = paste0('/work/home/kywgroup01/user/spc/work/改数据之后的结果/细胞比例与marker点亮/间充质/marker间充质_violin.pdf') ,height = 6,width =8.8)
print(combined_plot)
dev.off()

# 过滤后的小提琴图(如果小提琴图是一条竖线)
p<-VlnPlot(liver.merge_CCA, markers,assay = "RNA",slot = "data")
head(p$data)
p=VlnPlot(
  object = subset(liver.merge_CCA,rna_Anxa2 > 0),
  features = markers,  # 保持原始基因顺序
  group.by = "celltype",
  assay = "RNA",
  pt.size = 0,          # 隐藏数据点
)
print(p)

#公开数据————————————————————
markers <- c(
  "Ntm",
  "Nr1h5"
  )
plot1=DotPlot(object = GSE223558,features = rev(markers),group.by = "anno",assay = "RNA")+RotatedAxis()+
  guides(size = guide_legend("Fraction of cells in group"),color= guide_legend("Nomalized expression in group"))+
  scale_color_gradientn(colours = c("#F6F0EE","#E7CFD4","#CF9198","#AA3E53"))
print(plot1)

pdf(file=paste('/work/home/kywgroup01/user/spc/work/改数据之后的结果/细胞比例与marker点亮/间充质/marker间充质公开.pdf'),height = 6,width =8.8)
print(plot1)
dev.off()
