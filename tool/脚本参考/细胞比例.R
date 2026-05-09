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
filtered_samples <- list()

for (j in 1:7){
  #准备
  #j=1
  i <- Sample.ls[j]
  n <- dfwd[j]
  liver <- subset(liver.merge_CCA, sample == i)
  
  #抠图
  your_spatial_data <- read.csv(paste('/work/home/kywgroup01/user/spc/work/', n, '/new_stat.csv', sep = ''), header = TRUE)
  barcodes_to_keep <- paste0(i, "_", your_spatial_data$bxa)
  liver_filtered <- subset(liver, cells = barcodes_to_keep)
  
  # 将过滤后的样本存入列表
  filtered_samples[[j]] <- liver_filtered
}

# 将所有过滤后的样本合并回一个Seurat对象
# 方法1: 使用merge函数（推荐）
liver.merge_CCA <- merge(filtered_samples[[1]], y = filtered_samples[2:7])

saveRDS(object = liver.merge_CCA,file = "/work/home/kywgroup01/user/spc/work/livermergeCCAljg抠图final.RData")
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
table(Idents(liver.merge_CCA), liver.merge_CCA$stage)#可以选择stage/sample
Cellratio <- prop.table(table(Idents(liver.merge_CCA), liver.merge_CCA$sample), margin = 2)#计算各组样本不同细胞群比例
Cellratio <- prop.table(table(liver.merge_CCA$celltype, liver.merge_CCA$stage), margin = 2)#计算各组样本不同细胞群比例
Cellratio <- as.data.frame(Cellratio)
allcolour=c("#DC143C","#0000FF","#20B2AA","#FFA500","#9370DB","#98FB98","#F08080","#1E90FF","#7CFC00","#FFFF00",
            "#808000","#FF00FF","#FA8072","#7B68EE","#9400D3","#800080","#A0522D","#D2B48C","#D2691E","#87CEEB","#40E0D0","#5F9EA0",
            "#FF1493","#0000CD","#008B8B","#FFE4B5","#8A2BE2","#228B22","#E9967A","#4682B4","#32CD32","#F0E68C","#FFFFE0","#EE82EE",
            "#FF6347","#6A5ACD","#9932CC","#8B008B","#8B4513","#DEB887")
pdf(file=paste('/work/home/kywgroup01/user/spc/work/改数据之后的结果/细胞比例与marker点亮/细胞比例(stage).pdf'),height = 6,width =8)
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
