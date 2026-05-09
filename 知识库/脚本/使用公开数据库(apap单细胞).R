#spc使用公开数据库，环境spc-cellchat-------------------
library(Seurat)
library(stringr)

liver.parasite1=readRDS(file = "/work/home/kywgroup01/user/spc/work/livermergeCCAljgfinal.RData")
liver.parasite=readRDS(file = "/work/home/kywgroup01/user/spc/data/opendata/GSE223558/all_lineages.rds")
liver.parasite=readRDS(file = "/work/home/kywgroup01/user/spc/data/opendata/GSE223558/sub.rds")
colnames(liver.parasite@meta.data)
table(liver.parasite$sample)

# 所有基因名--------------------

cyp_genes=c("Cyp3a25","Cyp2c38","Cyp26b1","Cyp2c69","Cyp2a4","Cyp7a1","Cyp3a11","Cyp1a1","Cyp2a5","Cyp2c29","Cyp2e1")
cyp_genes = rev(cyp_genes)  #倒置
#cyp_genes=c("Col1a1","Col3a1","Reln","Zeb2")
#可视化-------------------
plot1=DotPlot(object = liver.parasite,features = rev(cyp_genes),group.by = "timepoint",assay = "RNA")+RotatedAxis()+
  guides(size = guide_legend("Fraction of cells in group"),color= guide_legend("Nomalized expression in group"))+
  scale_color_gradientn(colours = c("#F6F0EE","#E7CFD4","#CF9198","#AA3E53")
)
print(plot1)

