#pvcv划分，使用环境r_spc2/r_spc（需要能library(patchwork)的环境）
.libPaths()
library(ggplot2)
library(reshape2)
library(Seurat)
library(patchwork)
library(dplyr)
library(tidyr)
set.seed(123)
#导入数据------------------
liver.merge_CCA=readRDS(file = "/work/home/kywgroup01/user/spc/work/livermergeCCAljg抠图.RData")
# 切换至RNA assay
DefaultAssay(liver.merge_CCA) <- "RNA"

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

#选择基因(注意大小写)与片子---------------------
CV_genes <- c("Glul", "Cyp2e1","Cyp7a1")
PV_genes <- c("Ass1", "Asl","Alb", "Cyp2f2")
#判断CV、PV基因存在、
CVexisting_genes <- CV_genes[CV_genes %in% rownames(liver.merge_CCA)]
#CVmissing_genes <- setdiff(CV_genes, CVexisting_genes)
PVexisting_genes <- PV_genes[PV_genes %in% rownames(liver.merge_CCA)]
#PVmissing_genes <- setdiff(PV_genes, PVexisting_genes)

#选择片子
Sample.ls = c("Adult_1","Adult_2","APAP_24h_1","APAP_24h_3","APAP_72h_3","APAP_72h_5","APAP_72h_6")
A='APAP_72h_6'
liver.merge_CCA=subset(liver.merge_CCA,sample==A)  ###单独片子分析（注释掉就是一起分析）

### CV评分计算 ----------------------------------------------
# 方法1：Seurat模块评分
liver.merge_CCA <- AddModuleScore(
  object = liver.merge_CCA,
  features = list(Fetal_Signature = CVexisting_genes),
  name = "CV_Score",
  ctrl = 100,
  seed = 123
)

# 重命名评分列（因为会生成CV_Score的后缀）
colnames(liver.merge_CCA@meta.data)
liver.merge_CCA$CV_Score <- liver.merge_CCA$CV_Score1
# 标准化评分到0-1范围
cv_score <- liver.merge_CCA$CV_Score
liver.merge_CCA$CV_Score_scaled <- scales::rescale(cv_score, to = c(0,1))


### PV评分计算 ----------------------------------------------
# 方法1：Seurat模块评分
liver.merge_CCA <- AddModuleScore(
  object = liver.merge_CCA,
  features = list(Fetal_Signature = PVexisting_genes),
  name = "PV_Score",
  ctrl = 100,
  seed = 123
)

# 重命名评分列（因为会生成PV_Score的后缀）
colnames(liver.merge_CCA@meta.data)
liver.merge_CCA$PV_Score <- liver.merge_CCA$PV_Score1
# 标准化评分到0-1范围
pv_score <- liver.merge_CCA$PV_Score
liver.merge_CCA$PV_Score_scaled <- scales::rescale(pv_score, to = c(0,1))



### CV空间点亮-----------------------------

sample <- subset(liver.merge_CCA,sample==A)
dlmarker <- function(samplename1,gene){
  ident <- Idents(samplename1)
  df <- data.frame(ident[])
  df1 <-data.frame(X =row.names(df), count= df$ident)
  df2 <-  strsplit(df1$X,split='_')
  df3<- as.character(lapply(df2, function(x) x[length(x)]))
  df4 <- data.frame(X=df3,count=df1$count)
  test <- df4 %>% separate(X, c("B", "A"),  sep = "x")
  test$B <- factor(test$B,levels = as.character(rev(seq(1,96))))
  test$gene <- FetchData(object = samplename1,vars=gene,slot='data')[[1]]
  p <- ggplot(test, aes(x = 97-as.numeric(B), y = as.numeric(A), color=gene)) +
    ggtitle(paste0(gene,' in ',A)) +
    geom_point(shape = 15, size = 1.8)+
    expand_limits(x = 0, y = 0) +
    scale_color_gradient(low = "gray",high = "red",limits = c(0, 0.3))+
    scale_x_continuous(name="barcodeB", limits = c(NA, NA),n.breaks = 16,expand = expansion(mult = c(-0.013, -0.013))) +
    scale_y_reverse(name="barcodeA", limits = c(NA, NA),n.breaks = 16,expand = expansion(mult = c(-0.013,  -0.013))) +
    coord_equal(xlim=c(98,-1),ylim=c(98,-1)) +
    theme(plot.title = element_text(hjust = 0.5, size = 25, face = "bold"),
          axis.text=element_text(size=7,face="bold"),
          axis.title=element_text(size=20,face="bold"),
          legend.text=element_text(size=20),
          legend.title = element_blank(),
          panel.grid.major = element_blank(), panel.grid.minor = element_blank(),
          panel.background = element_blank())
  return(p)
}
p <- dlmarker(sample ,'CV_Score_scaled')
print(p)

#pdf(file=paste0('/work/home/kywgroup01/user/spc/work/改数据之后的结果/PVCV分区/CV点亮',A,'.pdf'),height = 8.8,width = 8.8)
#print(p)
#dev.off()

### PV空间点亮----------------------------------------------------
sample <- subset(liver.merge_CCA,sample==A)
dlmarker <- function(samplename1,gene){
  ident <- Idents(samplename1)
  df <- data.frame(ident[])
  df1 <-data.frame(X =row.names(df), count= df$ident)
  df2 <-  strsplit(df1$X,split='_')
  df3<- as.character(lapply(df2, function(x) x[length(x)]))
  df4 <- data.frame(X=df3,count=df1$count)
  test <- df4 %>% separate(X, c("B", "A"),  sep = "x")
  test$B <- factor(test$B,levels = as.character(rev(seq(1,96))))
  test$gene <- FetchData(object = samplename1,vars=gene,slot='data')[[1]]
  p <- ggplot(test, aes(x = 97-as.numeric(B), y = as.numeric(A), color=gene)) +
    ggtitle(paste0(gene,' in ',A)) +
    geom_point(shape = 15, size = 1.8)+
    expand_limits(x = 0, y = 0) +
    scale_color_gradient(low = "gray",high = "red",limits = c(0, 0.3))+
    scale_x_continuous(name="barcodeB", limits = c(NA, NA),n.breaks = 16,expand = expansion(mult = c(-0.013, -0.013))) +
    scale_y_reverse(name="barcodeA", limits = c(NA, NA),n.breaks = 16,expand = expansion(mult = c(-0.013,  -0.013))) +
    coord_equal(xlim=c(98,-1),ylim=c(98,-1)) +
    theme(plot.title = element_text(hjust = 0.5, size = 25, face = "bold"),
          axis.text=element_text(size=7,face="bold"),
          axis.title=element_text(size=20,face="bold"),
          legend.text=element_text(size=20),
          legend.title = element_blank(),
          panel.grid.major = element_blank(), panel.grid.minor = element_blank(),
          panel.background = element_blank())
  return(p)
}
p <- dlmarker(sample ,'PV_Score_scaled')
print(p)

#pdf(file=paste0('/work/home/kywgroup01/user/spc/work/改数据之后的结果/PVCV分区/PV点亮',A,'.pdf'),height = 8.8,width = 8.8)
#print(p)
#dev.off()
### CVPV联合空间点亮---------------------------
sample <- subset(liver.merge_CCA,sample==A)
dlmarker <- function(samplename1,gene1,gene2){
  #samplename1=sample
  #gene1='CV_Score_scaled'
  #gene2='PV_Score_scaled'
  ident <- Idents(samplename1)
  df <- data.frame(ident[])
  df1 <-data.frame(X =row.names(df), count= df$ident)
  df2 <-  strsplit(df1$X,split='_')
  df3<- as.character(lapply(df2, function(x) x[length(x)]))
  df4 <- data.frame(X=df3,count=df1$count)
  test <- df4 %>% separate(X, c("B", "A"),  sep = "x")
  test$B <- factor(test$B,levels = as.character(rev(seq(1,96))))
  test$gene1 <- FetchData(object = samplename1,vars=gene1,slot='data')[[1]]
  test$gene2 <- FetchData(object = samplename1,vars=gene2,slot='data')[[1]]
  test$combined_color <- case_when(
    test$gene2 >= 0.5 ~ "gene2_high",   #根据需要调整
    test$gene1 >= 0.5 ~ "gene1_high",   #根据需要调整
    TRUE ~ "low"
  )
  p <- ggplot(test, aes(x = 97-as.numeric(B), y = as.numeric(A),)) +
    ggtitle(paste0('CVPV_Score in ',A)) +
    geom_point(aes(color = combined_color), shape = 15, size = 1.8) +
    expand_limits(x = 0, y = 0) +
    scale_color_manual(
        name = "Gene Expression",
        values = c(
          "gene1_high" = "red",     # gene1高表达
          "gene2_high" = "blue",    # gene2高表达
          "low" = "gray"     # 低表达
        ),
        labels = c(
          "gene1_high" = " CV",
          "gene2_high" = " PV",
          "low" = "Low expression"
        )
      ) +
    scale_x_continuous(name="barcodeB", limits = c(NA, NA),n.breaks = 16,expand = expansion(mult = c(-0.013, -0.013))) +
    scale_y_reverse(name="barcodeA", limits = c(NA, NA),n.breaks = 16,expand = expansion(mult = c(-0.013,  -0.013))) +
    
    coord_equal(xlim=c(98,-1),ylim=c(98,-1)) +
    theme(plot.title = element_text(hjust = 0.5, size = 25, face = "bold"),
          axis.text=element_text(size=7,face="bold"),
          axis.title=element_text(size=20,face="bold"),
          legend.text=element_text(size=20),
          legend.title = element_blank(),
          panel.grid.major = element_blank(), panel.grid.minor = element_blank(),
          panel.background = element_blank())
  return(p)
}
p <- dlmarker(sample ,'CV_Score_scaled','PV_Score_scaled')
print(p)



#保存
#pdf(file=paste0('/work/home/kywgroup01/user/spc/work/改数据之后的结果/PVCV分区/PVCV联合点亮',A,'.pdf'),height = 8.8,width = 8.8)
#print(p)
#dev.off()




