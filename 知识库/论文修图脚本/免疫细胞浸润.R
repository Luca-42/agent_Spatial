# 使用环境 spc-cellchat
# 加载必要包
library(Seurat)
library(ggplot2)
library(dplyr)
library(ggpubr)
library(CellChat)
### Part1: 免疫细胞标记基因集定义（小鼠版）------------------------------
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

immune_markers <- list(
  T_cells = c("Cd3d", "Cd3e", "Cd8a", "Cd4"),
  B_cells = c("Cd19", "Cd79a", "Ms4a1"),
  NK_cells = c("Ncr1", "Klrb1c", "Klrk1"),
  Macrophages = c("Cd68", "Adgre1", "Csf1r"),
  Dendritic = c("H2-Ab1", "Cd209a", "Itgax"),
  Neutrophils = c("S100a8", "S100a9", "Cxcr2"),
  Mast_cells = c("Mcpt4", "Cma1", "Tpsb2"),
  Exhausted_T = c("Pdcd1", "Ctla4", "Lag3"),
  Regulatory_T = c("Foxp3", "Il2ra", "Tnfrsf4"),
  Plasma = c("Sdc1", "Prdm1", "Xbp1"),
  Kupffer = c("Clec4f","Cd68","Adgre1","Irf7","Spic")
)


### Part2: 免疫细胞浸润评分计算 ------------------------------------------
# 方法1：基于标记基因的模块评分
for(cell_type in names(immune_markers)){
  liver.merge_CCA <- AddModuleScore(
    object = liver.merge_CCA,
    features = list(immune_markers[[cell_type]]),
    name = paste0(cell_type, "_Score"),
    ctrl = 50,
    seed = 123
  )
}
# 方法2：细胞类型比例计算（需预先注释，且注释细胞名称需要与上面一致）
#if("celltype" %in% colnames(liver.merge_CCA@meta.data)){
#  immune_proportion <- liver.merge_CCA@meta.data %>%
#    group_by(sample, celltype) %>%
#    dplyr::summarise(n = n()) %>%
#    dplyr::mutate(prop = n / sum(n)) %>%
#    filter(grepl("T|B|Macro|NK", celltype)) # 筛选免疫细胞类型
#}

### Part3: 可视化分析 ----------------------------------------------------
# 可视化1：免疫评分UMAP投影
p1 <- FeaturePlot(liver.merge_CCA, 
                  features = c("T_cells_Score1", "Macrophages_Score1"),
                  blend = TRUE, 
                  pt.size = 0.3) +
  scale_color_gradientn(colours = c("grey90", "blue", "red"))
print(p1)

# 可视化2：样本间免疫组成比较
#p2 <- ggplot(immune_proportion, aes(x = sample, y = prop, fill = celltype)) +
#  geom_bar(stat = "identity", position = "fill") +
#  scale_y_continuous(labels = scales::percent) +
#  labs(x = "Sample", y = "Proportion") +
#  theme_classic()
#print(p2)

# 免疫细胞互作网络（转到cellchat脚本）
# cellchat <- createCellChat(liver.merge_CCA@assays$RNA$data, 
#                            meta = liver.merge_CCA@meta.data,
#                            group.by = "celltype")
# CellChatDB <- CellChatDB.mouse
# cellchat@DB <- CellChatDB
# cellchat <- identifyOverExpressedGenes(cellchat)
### Part4: 浸润程度量化分析 -----------------------------------------------
# 分析1：免疫浸润总评分
colnames(liver.merge_CCA@meta.data)
immune_scores <- FetchData(liver.merge_CCA, 
                           vars = grep("_Score1$", colnames(liver.merge_CCA@meta.data)), 
                                       value = TRUE)
liver.merge_CCA$Immune_Infiltration <- rowSums(immune_scores)
                           
# 分析2：免疫抑制微环境评分
suppression_genes <- c("Tgfb1", "Pdcd1", "Ctla4", "Il10", "Vegfa")
liver.merge_CCA <- AddModuleScore(liver.merge_CCA, 
                                  features = list(suppression_genes),
                                  name = "Immune_Suppression")

# 可视化相关性
FeatureScatter(liver.merge_CCA, 
               feature1 = "Immune_Infiltration",
               feature2 = "Immune_Suppression1",
               group.by = "stage") +
  stat_cor(method = "spearman")

### Part5: 空间转录组分析----------------------------------------
#空间点亮
A='APAP_72h_3'
Sample.ls = c("Adult_1","Adult_2","APAP_24h_1","APAP_24h_3","APAP_72h_3","APAP_72h_5","APAP_72h_6")

GW8_3_m <- subset(liver.merge_CCA,sample==A)
dlmarker <- function(GW_tem,gene){
  ident <- Idents(GW_tem)
  df <- data.frame(ident[])
  df1 <-data.frame(X =row.names(df), count= df$ident)
  df2 <-  strsplit(df1$X,split='_')
  df3<- as.character(lapply(df2, function(x) x[length(x)]))
  df4 <- data.frame(X=df3,count=df1$count)
  test <- df4 %>% separate(X, c("B", "A"),  sep = "x")
  test$B <- factor(test$B,levels = as.character(rev(seq(1,96))))
  test$gene <- FetchData(object = GW8_3_m,vars=gene,slot='data')[[1]]
  
  #到底应不应该归一化？！！！！！！！！！！！！！！！！！！（有需要就去掉注释）
  #归一化，标准化评分到0-1范围
  #score <- test$gene
  #test$gene <- scales::rescale(score, to = c(0,1))
  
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
p <- dlmarker(GW8_3_m ,'Exhausted_T_Score1')
print(p)
### Part6: 结果导出 -----------------------------------------------------
# 保存免疫评分数据
write.csv(immune_scores, "immune_cell_scores.csv")

# 保存可视化图形
ggsave("immune_composition.pdf", p2, width = 10, height = 6)

### 其他：生物学解释指南 -----------------------------------------------------
# 1. 高免疫浸润伴随抑制性分子表达可能提示免疫耗竭状态
# 2. CD8+ T细胞与巨噬细胞的空间共定位可能反映免疫突触形成
# 3. 调节性T细胞比例升高与不良预后相关

# 细胞互作配体-受体对分析
lr_pairs <- extractEnrichedLR(cellchat)
netVisual_bubble(cellchat, 
                 sources.use = c("T_cells", "Macrophages"), 
                 targets.use = c("Cancer_cells"))



### 其他：cvpv与免疫（为什么免疫这么微弱）---------------------------
  ### 选择基因(注意大小写)与片
  CV_genes <- c("Glul", "Cyp2e1","Cyp7a1")
  PV_genes <- c("Ass1", "Asl","Alb", "Cyp2f2")
  #判断CV、PV基因存在、
  CVexisting_genes <- CV_genes[CV_genes %in% rownames(liver.merge_CCA)]
  #CVmissing_genes <- setdiff(CV_genes, CVexisting_genes)
  PVexisting_genes <- PV_genes[PV_genes %in% rownames(liver.merge_CCA)]
  #PVmissing_genes <- setdiff(PV_genes, PVexisting_genes)
  

  ### PVCV评分
  liver.merge_CCA <- AddModuleScore(
    object = liver.merge_CCA,
    features = list(Fetal_Signature = CVexisting_genes),
    name = "CV_Score",
    ctrl = 100,
    seed = 123
  )
  liver.merge_CCA <- AddModuleScore(
    object = liver.merge_CCA,
    features = list(Fetal_Signature = PVexisting_genes),
    name = "PV_Score",
    ctrl = 100,
    seed = 123
  )

  # 重命名评分列（因为会生成CV_Score的后缀）
  colnames(liver.merge_CCA@meta.data)
  liver.merge_CCA$CV_Score <- liver.merge_CCA$CV_Score1
  # 标准化评分到0-1范围
  cv_score <- liver.merge_CCA$CV_Score
  liver.merge_CCA$CV_Score_scaled <- scales::rescale(cv_score, to = c(0,1))
  # 重命名评分列（因为会生成PV_Score的后缀）
  colnames(liver.merge_CCA@meta.data)
  liver.merge_CCA$PV_Score <- liver.merge_CCA$PV_Score1
  # 标准化评分到0-1范围
  pv_score <- liver.merge_CCA$PV_Score
  liver.merge_CCA$PV_Score_scaled <- scales::rescale(pv_score, to = c(0,1))
  
  ###CVPV联合空间点亮
  dlmarker <- function(samplename1,gene1,gene2,immune){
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
    test$immune <- FetchData(object = samplename1,vars=immune,slot='data')[[1]]
    immune <- test$immune
    test$immune <- scales::rescale(immune, to = c(0,1))
    test$combined_color <- case_when(
      test$gene2 >= 0.5 ~ "gene2_high",
      test$gene1 >= 0.5 ~ "gene1_high",
      test$immune >= 0.5 ~ "immune_high",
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
            "immune_high"= "green",
            "low" = "gray"     # 低表达
          ),
          labels = c(
            "gene1_high" = " CV",
            "gene2_high" = " PV",
            "immune_high"= immune,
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
  colnames(liver.merge_CCA@meta.data)
    #选择片子
  Sample.ls = c("Adult_1","Adult_2","APAP_24h_1","APAP_24h_3","APAP_72h_3","APAP_72h_5","APAP_72h_6")
  A='APAP_72h_6'
  sample <- subset(liver.merge_CCA,sample==A)
  p <- dlmarker(sample ,'CV_Score_scaled','PV_Score_scaled','B_cells_Score1')
  print(p)
