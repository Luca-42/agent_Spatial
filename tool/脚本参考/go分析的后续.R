#go分析查找所有以'cyp'开头的基因,使用环境r_spc3

# 需要先跑细胞注释与细胞比例，进行注释
library(Seurat)
library(stringr)
library(ggplot2)

liver.merge_CCA=readRDS(file = "/work/home/kywgroup01/user/spc/work/livermergeCCAljgfinal.RData")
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


#选择数据层，一般使用integrated（但想看全部基因就要用RNA）
DefaultAssay(liver.merge_CCA) <- "RNA"
DefaultAssay(liver.merge_CCA) <- "integrated"

#寻找cyp基因----------------
# 获取所有基因
all_genes <- rownames(liver.merge_CCA)

# 查找以cyp开头的基因（不区分大小写）
cyp_genes <- all_genes[str_detect(all_genes, regex("^cyp", ignore_case = TRUE))]
cat(sprintf("找到了 %d 个以'cyp'开头的基因:\n", length(cyp_genes)))
print(cyp_genes)

# 获取所有基因名
all_genes <- rownames(GetAssayData(liver.merge_CCA, layer = "data"))


# 将这些基因的表达数据提取出来
#注意!!!!!!!!!!!!!!!!!!!!!!!!!
#可能报错，尝试把layer参数在“data”, “scale.data”, “counts”中变化
cyp_expression <- GetAssayData(liver.merge_CCA, layer = "data")[cyp_genes, ]
# 检查基因在哪：
#missing_genes <- setdiff(cyp_genes, all_genes)
#print(missing_genes)

# 计算这些基因在每个细胞中的平均表达量
avg_expression <- rowMeans(cyp_expression)
cat("\n平均表达量:\n")
print(avg_expression)


# 保存结果到文件
# write.csv(data.frame(CYP_genes = cyp_genes), "cyp_genes_list.csv", row.names = FALSE)

# 点亮-------------------------
#如果是点别的基因
cyp_genes=c("Col1a1","Col3a1","Reln","Zeb2")

# 按需要更改group.by参数celltype/stage/sample
dev.off()
group = "stage"
plot1=DotPlot(object = liver.merge_CCA,features = rev(cyp_genes),group.by = group,assay = "RNA")+RotatedAxis()+
  guides(size = guide_legend("Fraction of cells in group"),color= guide_legend("Nomalized expression in group"))+
  scale_color_gradientn(colours = c("#F6F0EE","#E7CFD4","#CF9198","#AA3E53"))
#colours = c('white','#20B2AA','#336699')

print(plot1)


#查看所有细胞簇内的表达量变化
#写个循环并把所有图拼起来-------------------------------------------
plot_list <- list()
for (i in celltype ){
  print(i) 
  #i="Cholangiocyte"                                   
  sub1 = subset(liver.merge_CCA,celltype==i)
  #点亮                                                #group.by参数 celltype/satge/sample
  group2 = "stage"
  plot2=DotPlot(object = sub1,features = rev(cyp_genes),group.by = group2,assay = "RNA")+
    RotatedAxis()+
    guides(size = guide_legend("Fraction of cells in group"),color= guide_legend("Nomalized expression in group"))+
    scale_color_gradientn(colours = c("#F6F0EE","#E7CFD4","#CF9198","#AA3E53"))+
    #colours = c('white','#20B2AA','#336699')

    ggtitle(i)
  print(plot2)
  #添加到列表
  plot_list[[i]] <- plot2
}
library(patchwork)

pdf(file = '/work/home/kywgroup01/user/spc/work/改数据之后的结果/cyp点亮/所有细胞类型.pdf',width =20,height =12)
  combined_plot <- wrap_plots(plot_list, ncol = 3)  # 可以调整ncol参数改变列数
  print(combined_plot)
dev.off()
 
