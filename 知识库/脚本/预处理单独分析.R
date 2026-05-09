#spc必须及时清除环境才能跑
#SCT之后保存
library(Seurat)
#library(SeuratData)
library(ggplot2)
library(patchwork)
library(dplyr)
#library(rhdf5)
library(Matrix)
library(sctransform)
library(plyr)
library(gridExtra)
library(magrittr)
library(tidyr)
#library(raster)
library(OpenImageR)
#library(ggpubr)
library(grid)
#library(wesanderson)
set.seed(123)

#循环单独处理
#循环读取
dfwd<-c('Adult-1-10um-23.9.2_merge',
        'Adult-8-10um-230609_merge',
        'APAP-24h-1-10um-230807_merge',
        'APAP-24h-3-20um-230807_merge',
        'APAP-72h-3-10um-230817_merge',
        'APAP-72h-5-20um-230817_merge',
        'APAP-72h-6-20um-230817_merge'
)

for(n in dfwd){
  #n='Adult-8-10um-230609_merge'
  
  setwd(paste("/work/home/kywgroup01/user/spc/work/",n,sep = ''))
  
  #zumis数据预处理（192）
  #读入zumis的表达矩阵
  data <- readRDS(paste('/work/home/kywgroup01/user/spc/work/',n,'/3_zumis/zUMIs_output/expression/brain_em.dgecounts.rds',sep = ''))
  #读入基因名与id文件
  data1 <- read.table('/work/home/kywgroup01/user/nhs/reference/mouse/ensembl/Mus_musculus.GRCm38.102.gene.id_name.tsv',sep = '\t',header = TRUE)
  #提取表达矩阵
  data2 <- as.data.frame(as.matrix(data$umicount$inex$all))
  #基因名去除重复
  data7 <- read.csv('/work/home/kywgroup01/user/nhs/reference/mouse/ensembl/cfjy.csv',header=FALSE)
  data_tem <- as.data.frame(array(0, dim = c(1, ncol(data2))))
  colnames(data_tem) <- colnames(data2)
  data_name <- '1'
  dele = c()
  new = c()
  flag = 1
  for (i in 1:nrow(data7)){
    a=data7[i,]
    if (a == '1') {
      if (flag != 1){
        new <- c(new,data_name)
        if (exists('newrow')){
          newrow <- rbind(newrow,data_tem)
          if (ncol(newrow) != 36742){
            print(a)
            print(i)
          }
        }else{
          newrow <- data_tem
        }
        data_tem <- as.data.frame(array(0, dim = c(1, ncol(data2))))
        colnames(data_tem) <- colnames(data2)
        flag=1
      }}else{
        data_tem1 <- data2[a,]
        if (! is.na(sum(data_tem1))){
          flag = 0
          data_tem <- data_tem + data_tem1
          data_name <- a
          dele <- c(dele,data_name)}
      }
  }
  data2 <- data2[-which(rownames(data2) %in% dele),]
  rownames(newrow) <- new
  data2 <- rbind(data2,newrow)
  #取交集
  jiaoji <- intersect(row.names(data2),as.character(data1$gene.id))
  #将基因id替换为基因名
  row.names(data1) <- data1$gene.id
  data3 <- data2[jiaoji,]
  data4 <- data1[jiaoji,]
  row.names(data3) <- as.character(data4$gene.name)
  rm(data,data1,data2,data4,data7)
  
  #将横坐标替换为坐标
  data_zuobiao <- read.table('/work/home/kywgroup01/user/nhs/reference/barcode/barcode_96_zb.txt',sep='\t',header=FALSE)
  jiaoji2 <- intersect(as.character(data_zuobiao$V1),as.character(colnames(data3)))
  data3 <- data3[,jiaoji2]
  row.names(data_zuobiao) <-data_zuobiao$V1
  data_zuobiao <- data_zuobiao[jiaoji2,]
  colnames(data3) <- as.character(data_zuobiao$V2)
  
  data0 <-t(data3)
  #保存
  write.table(data0,paste0("./",n,".symbol.tsv"),sep ="\t")
  
  #saveRDS(object = data3,file = paste('/work/home/kywgroup01/user/spc/work/',n,'/symbol.rds',sep = ''))
  
  
  #处理
  # k=paste("./",n,".symbol.tsv",sep = '')
  #data0 <- read.table(k, header = TRUE, sep = "\t", row.names = 1)
  data2 <- read.csv("./new_stat.csv")
  bxa <- data2["bxa"]
  jiaoji <- merge(data0, bxa, by.x = "row.names", by.y = "bxa")
  rownames(jiaoji) <- jiaoji[,1]
  jiaoji <- jiaoji[,-1]
  data <- t(jiaoji)
  sample1.name <- "liver"
  matrix1.data <- Matrix(as.matrix(data), sparse = TRUE)
  
  #Create Seurate object
  liver <- CreateSeuratObject(matrix1.data, min.cells = 10, project = sample1.name)
  #查看矩阵
  #rownames(liver)
  #liver
  #统计线粒体RNA，核糖体RNA
  liver$percent.mt <- PercentageFeatureSet(liver, pattern = "^mt.")
  liver$percent.rRNA <- PercentageFeatureSet(liver, pattern = "^n.R")
  pdf(file = paste("nFeature_RNA_nCount_RNA_percent.mt.pdf",sep =""),width=8.8,height=8.8)
  plot<-VlnPlot(liver, features = c("nFeature_RNA", "nCount_RNA", "percent.mt"), ncol = 3)
  print(plot)
  dev.off()
  
  #nFeature_RNA是多少种基因，nCount_RNA是多少条基因
  #去除线粒体影响，去除低质量细胞
  liver <- SCTransform(liver, vars.to.regress = "percent.mt", verbose = FALSE)
  liver <- liver[, liver$nFeature_RNA > 200 & liver$nCount_RNA > 1000 & liver$percent.mt < 40]
  saveRDS(object = liver,file = "liver.rds")
  
  #以下是单独处理与整合分析不同的部分
  
  #主成分分析，降维，临近关系，聚类
  liver <- RunPCA(liver, verbose = FALSE)
  liver <- RunUMAP(liver, dims = 1:20, verbose = FALSE)
  liver <- FindNeighbors(liver, dims = 1:30, verbose = FALSE)
  liver <- FindClusters(liver, resolution = 1.2, verbose = FALSE)
  
  #绘图
  pdf(file = paste("cluster_UMAP.pdf",sep =""))
  plot2<-DimPlot(liver, reduction = "umap", label = TRUE) 
  print(plot2)
  dev.off()
  
  #Indentify the X and Y coordinates 
  #Indentify the X and Y coordinates 
  ident <- Idents(liver)
  df <- data.frame(ident[])
  df1 <-data.frame(X =row.names(df), count= df$ident..)
  test <- df1 %>% separate(X, c("B", "A"),  sep = "x")
  test$B <- factor(test$B,levels = as.character(rev(seq(1,96))))
  
  #绘图
  imported_raster=OpenImageR::readImage("/work/home/kywgroup01/user/spc/work/APAP-24h-3-20um-230807_merge/5_st_pipeline/nothing.png")    #if you want the microscope image under the heatmap, then uncomment this line.
  print(imported_raster)  # 或者在RStudio中直接查看图像
  g <- rasterGrob(imported_raster, width=unit(1,"npc"), height=unit(1,"npc"), interpolate = FALSE)
  pdf(file = paste("ggplot_scatter_plot.pdf",sep =""))
  plot3<-ggplot(test, aes(x = as.numeric(B), y = as.numeric(A), color=count)) +
    ggtitle("UMAP") +
    geom_point(shape = 15, size = 1.67)+
    expand_limits(x = 0, y = 0) +
    scale_x_continuous(name="X", limits = c(NA, NA), expand = expansion(mult = c(-0.013, -0.013))) +
    scale_y_reverse(name="Y", limits = c(NA, NA), expand = expansion(mult = c(-0.013, 0.008))) +
    coord_equal(xlim=c(1,97),ylim=c(97,1)) +
    theme(plot.title = element_text(hjust = 0.5, size = 25, face = "bold"),
          axis.text=element_text(size=20),
          axis.title=element_text(size=20,face="bold"),
          legend.text=element_text(size=20),
          legend.title = element_blank(),
          panel.grid.major = element_blank(), panel.grid.minor = element_blank(),
          panel.background = element_blank())
  print(plot3)
  dev.off()
  
  table(liver@meta.data[["seurat_clusters"]])
  sc.s=sample(colnames(liver),)
  sc.s=subset(liver,downsample=100)
  table(sc.s@meta.data$seurat_clusters)
  markers <- FindAllMarkers(sc.s, only.pos = TRUE, min.pct = 0, logfc.threshold = 0.01)
  top10 <- markers %>% group_by(cluster) %>% top_n(n = 10, wt = avg_log2FC)
  
  liver.markers <- FindAllMarkers(liver, only.pos = TRUE, min.pct = 0, logfc.threshold = 0.01)
  liver <-ScaleData(object=liver, features = rownames(liver))
  top10 <- liver.markers %>% group_by(cluster) %>% top_n(n = 10, wt = avg_log2FC)
  print(top10, n = Inf)
  saveRDS(object = liver,file = "liver.rds")
  saveRDS(object = liver.markers,file = "liver_markers.rds")
  
  #liver2 <- read_rds("./iver_markers.rds")
  pdf(file = paste("cluster_top10gene_heatmap.pdf",sep =""), width=8.6, height=8.6)
  plot4<-DoHeatmap(liver, features = top10$gene,size = 5) + NoLegend()+theme(text = element_text(size = 5))
  print(plot4)
  dev.off()
  write.table(top10, "cluster_pc10_res0.5_top10.txt",sep="\t")
  
  saveRDS(object = liver,file = "liver.rds")
  saveRDS(object = liver.markers,file = "liver_markers.rds")
  #liver2 <- read_rds("./iver_markers.rds")rm(list = ls())
  
  #清除环境
  rm(list = ls(pattern = "^data"))
  rm(list = ls(pattern = "^jiaoji"))
  rm(dele,new,newrow)
  rm(list = ls(pattern = "^liver"))
  rm(list = ls(pattern = "^plot"))
  rm(list = ls(pattern = "^df"))
}
