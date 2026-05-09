#spc空间投射,使用环境r-spc/r-spc3（先试一下）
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
#library(OpenImageR)
library(grid)
library(stringr)
library(future)
#准备---------------------

liver.merge_CCA=readRDS(file = "/work/home/kywgroup01/user/spc/work/livermergeCCAljgfinal.RData")
celltype <- c(
  "0" = "Necrotic tissue",
  "1" = "Hepatocyte 1",
  "2" = "Hepatocyte 2",
  "3" = "Hepatocyte 3",
  "4" = "Hepatocyte 4",
  "5" = "Hepatocyte 5",
  "6" = "Mesenshyme&Stellate cell",
  "7" = "Stellate cell",
  "8" = "Endothelial cell",
  "9" = "Cholangiocyte"
)
liver.merge_CCA[['celltype']] = base::unname(celltype[liver.merge_CCA@meta.data$seurat_clusters])

channel.ls = c("10um","10um","10um","20um","10um","20um","20um")
Sample.ls = c("Adult_1","Adult_2","APAP_24h_1","APAP_24h_3","APAP_72h_3","APAP_72h_5","APAP_72h_6")
Stage.ls = c("Adult","Adult","APAP_24h","APAP_24h","APAP_72h","APAP_72h","APAP_72h")
Filter.m = c(350,350,350,350,350,350,350,350,350,350,350,350,350,350,350)#过滤
color.ls2 = c("#FF5733", "#33FF57", "#3357FF", "#FF33A1", "#33FFF5", "#FF8C33", "#8C33FF",
              "#FF338C", "#33FFA5", "#FFC433", "#33D4FF", "#FF3357", "#33FF8C", "#5733FF", "#FF5733",
              "#D433FF", "#FF33C4", "#57FF33", "#338CFF", "#C4FF33", "#FF33D4", "#33FFC4", "#FF8C57",
              "#5733FF", "#33FFB5", "#FF5733", "#5733FF", "#33FFDA", "#FF57B5", "#8CFF57", "#FFDA33",
              "#33B5FF")

#选择上色的细胞类型-----------------
highlight_clusters <- c(5)  # 修改为你想要突出显示的细胞类型编号
#循环上色--------------
for (i in Sample.ls) {
  #i="APAP_72h_6"
  # 准备数据
  liver = subset(liver.merge_CCA, sample == i)
  ident <- Idents(liver)
  df <- data.frame(ident[])
  df1 <- data.frame(X = row.names(df), count = df$ident)
  df2 <- strsplit(df1$X, split = '_') # 分割行名
  df3 <- as.character(lapply(df2, function(x) x[length(x)]))
  df4 <- data.frame(X = df3, count = df1$count)
  test <- df4 %>% separate(X, c("B", "A"), sep = "x")
  test$B <- factor(test$B, levels = as.character(rev(seq(1, 96))))
  
  # 创建颜色映射 - 突出显示的细胞类型使用鲜艳颜色，其他用灰色
  test$highlight <- ifelse(test$count %in% highlight_clusters,as.character(test$count),"other")
  
  # 为突出显示的细胞类型分配颜色，其他用灰色
  color_mapping <- c(color.ls2[highlight_clusters], "other" = "gray80")
  names(color_mapping) <- c(highlight_clusters, "other")
  
  # 画图
  pdf(file = paste0('/work/home/kywgroup01/user/spc/work/改数据之后的结果/空间投射color2/肝脏细胞/hep',highlight_clusters[1], i, '.pdf'),height = 12, width = 8.8)
  p <- ggplot(test, aes(x = 97 - as.numeric(B), y = as.numeric(A), color = highlight)) +
    ggtitle(paste0("cluster in space sample:", i, ' liver')) +
    geom_point(shape = 15, size = 1.8) +
    expand_limits(x = 0, y = 0) +
    scale_x_continuous(name = "barcodeB", limits = c(NA, NA), n.breaks = 16, 
                       expand = expansion(mult = c(-0.013, -0.013))) +
    scale_y_reverse(name = "barcodeA", limits = c(NA, NA), n.breaks = 16, 
                    expand = expansion(mult = c(-0.013, -0.013))) +
    scale_color_manual(values = color_mapping) +
    coord_equal(xlim = c(98, -1), ylim = c(98, -1)) +
    theme(plot.title = element_text(hjust = 0.5, size = 25, face = "bold"),
          axis.text = element_text(size = 7, face = "bold"),
          axis.title = element_text(size = 20, face = "bold"),
          legend.text = element_text(size = 20),
          legend.title = element_blank(),
          panel.grid.major = element_blank(), 
          panel.grid.minor = element_blank(),
          panel.background = element_blank())
  print(p)
  dev.off()
}



#基因点亮---------------------------
gene_to_plot_list <- c("Cyp3a25", "Cyp2b19", "Cyp2b27.ps") # 替换为您感兴趣的基因列表
gene_to_plot_list=c("Col1a1", "Col3a1", "Reln","Zeb2")
for(gene_to_plot in gene_to_plot_list) {
dir.create(path = paste0('/work/home/kywgroup01/user/spc/work/改数据之后的结果/空间投射color2/', gene_to_plot), recursive = TRUE)

for (i in Sample.ls){
  # 准备数据
  liver = subset(liver.merge_CCA, sample == i)
  # 获取基因表达数据
  gene_data <- FetchData(liver, vars = gene_to_plot)
  # 准备空间坐标数据
  df <- data.frame(cell_id = rownames(gene_data), 
                   gene_expression = gene_data[,1])
  # 分割行名获取坐标
  df2 <- strsplit(df$cell_id, split = '_')
  df3 <- as.character(lapply(df2, function(x) x[length(x)]))
  df4 <- data.frame(X = df3, gene_expression = df$gene_expression)
  test <- df4 %>% separate(X, c("B", "A"), sep = "x")
  test$B <- factor(test$B, levels = as.character(rev(seq(1, 96))))
  # 画图
  pdf(file = paste0('/work/home/kywgroup01/user/spc/work/改数据之后的结果/空间投射color2/',gene_to_plot, '/', i, '_', gene_to_plot, '.pdf'), 
      height = 12, width = 8.8)
  p <- ggplot(test, aes(x = 97 - as.numeric(B), y = as.numeric(A), color = gene_expression)) +
    ggtitle(paste0(gene_to_plot, " expression in sample: ", i)) +
    geom_point(shape = 15, size = 1.8) +
    expand_limits(x = 0, y = 0) +
    scale_x_continuous(name = "barcodeB", limits = c(NA, NA), n.breaks = 16, 
                       expand = expansion(mult = c(-0.013, -0.013))) +
    scale_y_reverse(name = "barcodeA", limits = c(NA, NA), n.breaks = 16, 
                    expand = expansion(mult = c(-0.013, -0.013))) +
    scale_color_gradientn(colours = c("lightgrey", "blue", "red"), 
                          name = "Expression") +
    coord_equal(xlim = c(98, -1), ylim = c(98, -1)) +
    theme(plot.title = element_text(hjust = 0.5, size = 25, face = "bold"),
          axis.text = element_text(size = 7, face = "bold"),
          axis.title = element_text(size = 20, face = "bold"),
          legend.text = element_text(size = 20),
          legend.title = element_text(size = 20),
          panel.grid.major = element_blank(), 
          panel.grid.minor = element_blank(),
          panel.background = element_blank())
  
  print(p)
  dev.off()
  }
}
