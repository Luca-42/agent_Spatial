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
library(OpenImageR)
library(grid)
library(stringr)
library(future)

liver.merge_CCA<-readRDS("/work/home/kywgroup01/user/spc/work/livermergeCCAljgfinal.RData")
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
celltype_order <- c(
  "Necrotic tissue",
  "Hepatocyte 1", 
  "Hepatocyte 2",
  "Hepatocyte 3",
  "Hepatocyte 4",
  "Hepatocyte 5",
  "Immune&Progenitor cell",
  "Stellate cell",
  "Endothelial cell",
  "Cholangiocyte"
)

# 将celltype列转换为因子并设置水平顺序
liver.merge_CCA$celltype <- factor(liver.merge_CCA$celltype, levels = celltype_order)

channel.ls = c("10um","10um","10um","20um","10um","20um","20um")
Sample.ls = c("Adult_1","Adult_2","APAP_24h_1","APAP_24h_3","APAP_72h_3","APAP_72h_5","APAP_72h_6")
Stage.ls = c("Adult","Adult","APAP_24h","APAP_24h","APAP_72h","APAP_72h","APAP_72h")
dfwd<-c('Adult-1-10um-23.9.2_merge',
        'Adult-2-10um-ljg_merge',
        'APAP-24h-1-10um-230807_merge',
        'APAP-24h-3-20um-230807_merge',
        'APAP-72h-3-10um-230817_merge',
        'APAP-72h-5-20um-230817_merge',
        'APAP-72h-6-20um-230817_merge'
)
Filter.m = c(350,350,350,350,350,350,350,350,350,350,350,350,350,350,350)#过滤
color.ls2 = c("#FF5733", "#33FF57", "#3357FF", "#FF33A1", "#33FFF5", "#FF8C33", "#8C33FF",
              "#FF338C", "#33FFA5", "#FFC433", "#33D4FF", "#FF3357", "#33FF8C", "#5733FF", "#FF5733",
              "#D433FF", "#FF33C4", "#57FF33", "#338CFF", "#C4FF33", "#FF33D4", "#33FFC4", "#FF8C57",
              "#5733FF", "#33FFB5", "#FF5733", "#5733FF", "#33FFDA", "#FF57B5", "#8CFF57", "#FFDA33",
              "#33B5FF")

# 设置默认标识为celltype
Idents(liver.merge_CCA) <- 'celltype'

#细胞类型空间点亮
for (j in 1:7){
  #准备
  #j=1
  i=Sample.ls[j]
  n=dfwd[j]
  liver = subset(liver.merge_CCA,sample==i)
  
  #抠图
  your_spatial_data <- read.csv(paste('/work/home/kywgroup01/user/spc/work/',n,'/new_stat.csv',sep = ''),  header = TRUE)#header=FALSE
  barcodes_to_keep <- paste0(i,"_", your_spatial_data$bxa)
  liver <- subset(liver, cells = barcodes_to_keep)
  
  ident <- Idents(liver)
  df <- data.frame(ident[])
  df1 <-data.frame(X =row.names(df), count= df$ident)
  df2 <-  strsplit(df1$X,split='_')#分割行名
  df3<- as.character(lapply(df2, function(x) x[length(x)]))
  df4 <- data.frame(X=df3,count=df1$count)
  test <- df4 %>% separate(X, c("B", "A"),  sep = "x")
  test$B <- factor(test$B,levels = as.character(rev(seq(1,96))))
  color.ls4 <- color.ls2
  color.ls3 <- color.ls4[sort(as.numeric(unique(test$count)))]
  #画图
  pdf(file=paste0('/work/home/kywgroup01/user/spc/work/改数据之后的结果/空间投射color2/带有注释/',i,'.pdf'),height =  8.8,width =12)
  p <- ggplot(test, aes(x = 97-as.numeric(B), y = as.numeric(A), color=count)) +
    ggtitle(paste0("cluster in space sample:",i,'liver')) +
    geom_point(shape = 15, size = 1.8)+
    expand_limits(x = 0, y = 0) +
    scale_x_continuous(name="barcodeB", limits = c(NA, NA),n.breaks = 16,expand = expansion(mult = c(-0.013, -0.013))) +
    scale_y_reverse(name="barcodeA", limits = c(NA, NA),n.breaks = 16,expand = expansion(mult = c(-0.013,  -0.013))) +
    scale_color_manual(values = color.ls3) +
    coord_equal(xlim=c(98,-1),ylim=c(98,-1)) +
    theme(plot.title = element_text(hjust = 0.5, size = 25, face = "bold"),
          axis.text=element_text(size=7,face="bold"),
          axis.title=element_text(size=20,face="bold"),
          legend.text=element_text(size=20),
          legend.title = element_blank(),
          panel.grid.major = element_blank(), panel.grid.minor = element_blank(),
          panel.background = element_blank())
  print(p)
  dev.off()
  
}

