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
liver.merge_CCA=readRDS(file = "/work/home/kywgroup01/user/spc/work/livermergeCCAljgfinal.RData")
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
#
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


### CVPV的umap----------------------------------------------------
# CV UMAP投影
p_umap <- FeaturePlot(liver.merge_CCA, 
                      features = "CV_Score_scaled",
                      reduction = "umap",
                      pt.size = 0.3) +
  scale_colour_gradientn(
    colours = c("navy", "lightgray", "red"),
    limits = c(0, 1) # 根据实际调整
  ) +
  ggtitle("CV UMAP")
print(p_umap)

# PV UMAP投影
p_umap2 <- FeaturePlot(liver.merge_CCA, 
                      features = "PV_Score_scaled",
                      reduction = "umap",
                      pt.size = 0.3) +
  scale_colour_gradientn(
    colours = c("navy", "lightgray", "red"),
    limits = c(0, 1) # 根据实际调整
  ) +
  ggtitle("PV UMAP")
print(p_umap2)


### gene折线图---------------------
existing_genes =union(CVexisting_genes,PVexisting_genes)

for(gene in existing_genes) {
  liver.merge_CCA@meta.data[[paste0(gene)]] <- FetchData(liver.merge_CCA, vars = gene)[,1]
}
colnames(liver.merge_CCA@meta.data)
genedata <- liver.merge_CCA@meta.data[, union(c("seurat_clusters"),existing_genes)]
genedata$seurat_clusters <- as.character(genedata$seurat_clusters)
#统计
geneavg=genedata %>%
  group_by(seurat_clusters) %>%
  summarise(across(all_of(existing_genes), mean))
geneavg[['celltype']] = base::unname(celltype[geneavg$seurat_clusters])#映射细胞类型
#归一化
genes_to_normalize <- c("Glul", "Cyp2e1", "Cyp7a1", "Ass1", "Asl", "Alb", "Cyp2f2")
geneavg <- geneavg %>%
  mutate(across(all_of(genes_to_normalize), ~ scales::rescale(., to = c(0, 1))))


#转化为长数据
geneavg2 = gather(geneavg, key = "gene",
       value = "expression", -'celltype')
geneavg2 <- geneavg2[geneavg2$gene != "seurat_clusters", ] #删除seurat_clusters
geneavg2 <- geneavg2 %>%filter(grepl("Hepatocyte", celltype))  #删除非肝脏细胞
geneavg2 <- geneavg2 %>%filter(!celltype %in% c("Hepatocyte 2", "Hepatocyte 3"))#（再删掉23肝细胞）
geneavg2$celltype <- factor(geneavg2$celltype) 
geneavg2$expression <- as.numeric(geneavg2$expression)

#排序
celltype_order <- geneavg2 %>%filter(gene == "Cyp2f2") %>%arrange(desc(expression)) %>%pull(celltype)
#对整个数据集按该顺序排序
geneavg2 <- geneavg2 %>%mutate(celltype = factor(celltype, levels = celltype_order)) %>%arrange(celltype, gene)
#转化为因子
geneavg2$celltype <- factor(geneavg2$celltype, levels = unique(geneavg2$celltype))
geneavg2$gene <- factor(geneavg2$gene, levels = unique(geneavg2$gene))

ggplot(data = geneavg2, aes(x = celltype, y = expression,  color = gene, shape = gene)) + 
  geom_line(aes(group = gene), size = 1) + 
  geom_point(size = 3) + 
  labs(x = "celltype", y = "expression") + 
  #theme_minimal()      # 简洁主题
  theme_bw() +
  ggtitle('PV CV gene') +
  theme(plot.title = element_text(hjust = 0.5),
        text = element_text(size = 15),
        axis.text.x = element_text(angle = 45, hjust = 1, face = "italic")) # 斜体x轴标签

### CVPV评分折线图（好像不太好，换成直接画基因的折线图）---------------------------------
colnames(liver.merge_CCA@meta.data)
#选择xy
metadata <- liver.merge_CCA@meta.data[, c("seurat_clusters", "CV_Score","PV_Score")]
metadata$seurat_clusters <- as.character(metadata$seurat_clusters)

# 计算每个聚类的平均PVCV_Score，并归一化
avg_cv <- aggregate(CV_Score ~ seurat_clusters, data = metadata, FUN = mean)
avg_cv$CV_Score_normalized <- (avg_cv$CV_Score - min(avg_cv$CV_Score)) / 
                              (max(avg_cv$CV_Score) - min(avg_cv$CV_Score))
avg_pv <- aggregate(PV_Score ~ seurat_clusters, data = metadata, FUN = mean)
avg_pv$PV_Score_normalized <- (avg_pv$PV_Score - min(avg_pv$PV_Score)) / 
                              (max(avg_pv$PV_Score) - min(avg_pv$PV_Score))
# 合并
avg_cvpv <- merge(avg_cv, avg_pv, by = "seurat_clusters")
avg_cvpv$cluster_num <- as.numeric(avg_cv$seurat_clusters)  # 转换为数值用于排序

#映射细胞类型
avg_cvpv[['celltype']] = base::unname(celltype[avg_cvpv$seurat_clusters])

#选一个排序
#avg_cvpv <- avg_cvpv[order(avg_cvpv$cluster_num), ]
#avg_cvpv <- avg_cvpv[order(avg_cvpv$CV_Score), ]
avg_cvpv <- avg_cvpv[order(avg_cvpv$PV_Score), ]

# 将celltype转换为因子以保持排序顺序
avg_cvpv$celltype <- factor(avg_cvpv$celltype, levels = avg_cvpv$celltype)  

#绘图
ggplot(avg_cvpv, aes(x = celltype)) +
  # CV_Score_normalized（蓝色）
  geom_line(aes(y = CV_Score_normalized, group = 1, color = "CV Score"), size = 1) +
  geom_point(aes(y = CV_Score_normalized, color = "CV Score"), size = 3) +
  # PV_Score_normalized（红色）
  geom_line(aes(y = PV_Score_normalized, group = 1, color = "PV Score"), size = 1) +
  geom_point(aes(y = PV_Score_normalized, color = "PV Score"), size = 3) +
  # 颜色设置
  scale_color_manual(name = "Score Type", 
                     values = c("CV Score" = "blue", "PV Score" = "red")) +
  # 其他设置
  labs(x = "Cell Type", y = "CV/PV Score") +
  geom_hline(yintercept = 0, alpha = 0.65) +
  theme_bw() +
  ggtitle('PV CV Score') +
  theme(plot.title = element_text(hjust = 0.5),
        text = element_text(size = 15),
        axis.text.x = element_text(angle = 45, hjust = 1, face = "italic"), # 斜体x轴标签
        legend.position = "bottom") # 图例位置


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



#保存--------------------------
pdf(file=paste0('/work/home/kywgroup01/user/spc/work/改数据之后的结果/PVCV分区/PVCV联合点亮',A,'.pdf'),height = 8.8,width = 8.8)
print(p)
dev.off()




