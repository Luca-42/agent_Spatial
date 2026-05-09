#使用环境r_spc3
library(Seurat)
library(ggplot2)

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
liver.merge_CCA=readRDS(file = "/work/home/kywgroup01/user/spc/work/livermergeCCAljg抠图.RData")
liver.merge_CCA[['celltype']] = base::unname(celltype[liver.merge_CCA@meta.data$seurat_clusters])

DefaultAssay(liver.merge_CCA) <- "RNA"

#查找----------------------------------
# 获取所有基因名
all_genes <- rownames(liver.merge_CCA)

# 查找以cyp26/aldh1a开头的基因（不区分大小写）
cyp_genes <- all_genes[str_detect(all_genes, regex("^aldh1a", ignore_case = TRUE))]
cat(sprintf("找到了 %d 个以'cyp'开头的基因:\n", length(cyp_genes)))
print(cyp_genes)

# 获取所有基因名
all_genes <- rownames(GetAssayData(liver.merge_CCA, layer = "data"))
cyp_expression <- GetAssayData(liver.merge_CCA, layer = "data")[cyp_genes, ]
dev.off()
group = "sample"
plot1=DotPlot(object = liver.merge_CCA,features = rev(cyp_genes),group.by = group,assay = "RNA")+RotatedAxis()+
  guides(size = guide_legend("Fraction of cells in group"),color= guide_legend("Nomalized expression in group"))+
  scale_color_gradientn(colours = c("#F6F0EE","#E7CFD4","#CF9198","#AA3E53"))
print(plot1)


#群体点亮------------------------------
markerscyp <- c("Cyp26a1","Cyp26b1 ","Cyp26c1")   #https://www.science.org/doi/10.1126/science.adp0176#bibliography
markersald <- c("Aldh1a2", "Aldh1a3", "Aldh1a7", "Aldh1a1")

group = "sample"   #group.by参数celltype/stage/sample
plot1=DotPlot(object = liver.merge_CCA,features = rev(markersald),group.by = group,assay = "RNA")+RotatedAxis()+
  guides(size = guide_legend("Fraction of cells in group"),color= guide_legend("Nomalized expression in group"))+
  scale_color_gradientn(colours = c("#F6F0EE","#E7CFD4","#CF9198","#AA3E53"))
print(plot1)

#空间点亮------------------------------
Sample.ls = c("Adult_1","Adult_2","APAP_24h_1","APAP_24h_3","APAP_72h_3","APAP_72h_5","APAP_72h_6")


gene_to_plot_list=c("Aldh1a2", "Aldh1a3", "Aldh1a7", "Aldh1a1")
gene_to_plot_list=c("Cyp26a1","Cyp26c1")  #"Cyp26b1 "好像在某些样本里没有

for(gene_to_plot in gene_to_plot_list) {
dir.create(path = paste0('/work/home/kywgroup01/user/spc/work/改数据之后的结果/ald叶黄素/空间', gene_to_plot), recursive = TRUE)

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
  pdf(file = paste0('/work/home/kywgroup01/user/spc/work/改数据之后的结果/ald叶黄素/空间',gene_to_plot, '/', i, '_', gene_to_plot, '.pdf'), 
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


