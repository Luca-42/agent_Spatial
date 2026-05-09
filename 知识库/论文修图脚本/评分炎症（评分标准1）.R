#癌症评分
# 加载必要包
.libPaths("/work/home/kywgroup01/tools/miniconda/envs/r_spc/lib/R/library")
library(Seurat)
library(ggplot2)
library(patchwork) # 用于多图排版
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
liver.merge_CCA=readRDS(file = "/work/home/kywgroup01/user/spc/work/livermergeCCAljgfinal.RData")
liver.merge_CCA[['celltype']] = base::unname(celltype[liver.merge_CCA@meta.data$seurat_clusters])

### Part1: 定义肝癌标记基因集（小鼠同源基因）---------------------------------
# 核心肝癌标记（综合文献整理）
markers凋亡 <- c(
	"Puma", "Bad", "Bax", "Fas", "Fasl", "TnfR1", "Apaf1", "Cytochrome c", #促凋亡基因
	"Bcl2", "BclxL",                                                       #抗凋亡基因
	"Caspase3", "Caspase8", "Caspase9",                                    #Caspase家族
	"p53", "Slug"                                                          #转录调控因子
)

markers炎症_GSEA <- c("PTGS2","Cxcl1","Cxcl5","Ccl20","Myc")
markers炎症 <- c(
  "Tnf-α", "Il-1β", "Il-6", "Il-18", "Nlrp3", "Asc", "Caspase-1", "Gsdmd",  #促炎因子
  "Perk", "Atf6", "Ire1", "Grp78", "Chop",                                  #内质网应激
  "Itgam", "Irf7", "Oas2", "Ifit1", "Isg15", "Rsad2"                        #免疫调节
  )
pro_inflammatory <- c("Tnf-α", "Il-1β", "Il-6", "Il-18", "Nlrp3", "Asc", "Caspase-1", "Gsdmd")
er_stress <- c("Perk", "Atf6", "Ire1", "Grp78", "Chop")
immune_reg <- c("Itgam", "Irf7", "Oas2", "Ifit1", "Isg15", "Rsad2")

markers坏死 <- c(
  "Ripk1", "Ripk3", "Mlkl",                         #程序性坏死
  "Nlrp3", "Asc", "Caspase-1", "Gsdmd", "Il-1β",    #焦亡通路
  "Fas", "Fadd", "Tradd", "Caspase-8"               #死亡受体通路
  )
markers增殖 <- c(
  "CyclinA", "Tmed2", "Myc", "Cdkn1a",             #细胞周期调控
  "Il-7", "Atf4",                                  #生长因子信号
  "Slfn3"                                          #干细胞增殖(负调控)
  )


inflammation_markers = markers炎症_GSEA

### Part2: 基因存在性验证 -----------------------------------------------------

# 切换到RNA assay（确保使用原始表达数据）
DefaultAssay(liver.merge_CCA) <- "RNA"

# 检查基因是否存在于数据集中
existing_genes <- inflammation_markers[inflammation_markers %in% rownames(liver.merge_CCA)]
missing_genes <- setdiff(inflammation_markers, existing_genes)

# 自动处理基因名称问题
if(length(missing_genes) > 0){
  message("未检测到以下基因:")
  print(missing_genes)
  
  # 尝试大小写匹配
  corrected_genes <- sapply(missing_genes, function(g){
    rownames(liver.merge_CCA)[grep(paste0("^",g,"$"), 
                                   rownames(liver.merge_CCA), 
                                   ignore.case = TRUE)]
  })
  corrected_genes <- unlist(corrected_genes)
  
  if(length(corrected_genes) > 0){
    message("通过大小写校正找到以下基因:")
    print(corrected_genes)
    existing_genes <- unique(c(existing_genes, corrected_genes))
  }
}

### Part3: 特征打分 ------------------------------------------------------
if(length(existing_genes) >= 5){
  # 使用AddModuleScore计算
  liver.merge_CCA <- AddModuleScore(
    object = liver.merge_CCA,
    features = list(inflammation_signature = existing_genes),
    name = "inflammation_Score",
    ctrl = 100,
    assay = "RNA"  # 明确指定使用RNA assay
  )
  
  # 标准化评分到0-1范围
  #inflammation_scores <- liver.merge_CCA$inflammation_Score1
  #liver.merge_CCA$inflammation_Score_scaled <- scales::rescale(inflammation_scores, to = c(0,1))
  liver.merge_CCA$inflammation_Score_scaled <- liver.merge_CCA$inflammation_Score1
} else {
  # 备选方案：AUCell算法
  library(AUCell)
  expr_matrix <- GetAssayData(liver.merge_CCA, assay = "RNA", slot = "data")
  geneSets <- list(inflammation_markers = existing_genes)
  rankings <- AUCell_buildRankings(expr_matrix)
  cells_AUC <- AUCell_calcAUC(geneSets, rankings)
  liver.merge_CCA$inflammation_AUC <- getAUC(cells_AUC)["inflammation_markers",]
}

### Part4: 可视化分析 --------------------------------------------------------
# 创建可视化面板
p1<- FeaturePlot(liver.merge_CCA, 
                  features = "inflammation_Score_scaled",
                  reduction = "umap",
                  pt.size = 0.3) +
  scale_color_gradient2(low = "lightblue", mid = "grey", high = "red", 
                        midpoint = 0.5) +
  ggtitle("inflammation Signature Score")
#  ggtitle("Apoptosis Signature Score")
#  ggtitle("proliferation Signature Score")
#  ggtitle("necrosis Signature Score")
#print(p1)
p_vln <- VlnPlot(liver.merge_CCA,
                 features = "inflammation_Score_scaled",
                 group.by = "celltype",
                 pt.size = 0) +
  stat_summary(fun = median, geom = "point", size = 2, color = "red") +
  xlab("Cluster")
p_vln2 <- VlnPlot(liver.merge_CCA,
                 features = "inflammation_Score_scaled",
                 group.by = "stage",
                 pt.size = 0) +
  stat_summary(fun = median, geom = "point", size = 2, color = "red") +
  xlab("stage")

p2 <- DotPlot(liver.merge_CCA, 
              features = existing_genes,
              group.by = "integrated_snn_res.0.4",
              assay = "RNA") + 
  RotatedAxis() +
  scale_color_gradientn(colors = c("#F6F0EE","#E7CFD4","#CF9198","#AA3E53"))

# 组合图形
#(p1 | p2) + plot_layout(widths = c(1, 2))
(p1 | p_vln) / (p2|p_vln2) + plot_annotation(tag_levels = 'A')


### Part5: 验证分析 ---------------------------------------------------------
# 与已知标记共表达验证
print(existing_genes)
  FeatureScatter(liver.merge_CCA, 
                 feature1 = "inflammation_Score_scaled", 
                 feature2 = "Tmed2",
                 group.by = "celltype") +
    geom_smooth(method = "lm", color = "darkred")


# 细胞类型特异性分析
  RidgePlot(liver.merge_CCA, 
            features = "inflammation_Score_scaled", 
            group.by = "celltype") +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))
  
  
#提取细胞
Sample.ls = c("Adult_1","Adult_2","APAP_24h_1","APAP_24h_3","APAP_72h_3","APAP_72h_5","APAP_72h_6")

#选取时期
seu_obj <- subset(x = liver.merge_CCA,sample==c("APAP_72h_3","APAP_72h_5","APAP_72h_6"))

#选取细胞类型
#celltype2=c("Hepatocyte 1","Hepatocyte 2","Hepatocyte 4", "Hepatocyte 5") 
#seu_obj <- subset(x = seu_obj,subset = celltype %in% celltype2)

  p5=RidgePlot(seu_obj, 
            features = "inflammation_Score_scaled", 
            group.by = "celltype") +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))
  print(p5)
  
pdf(file=paste('/work/home/kywgroup01/user/spc/work/改数据之后的结果/评分/分时期评分/72-炎症.pdf'),height = 6,width =8)
  print(p5)
dev.off()

### Part6: 结果导出 ---------------------------------------------------------
# 保存带评分的Seurat对象
#saveRDS(liver.merge_CCA, file = "liver_CCA_with_inflammation_scores.rds")

# 导出关键基因表达矩阵
inflammation_expression <- FetchData(liver.merge_CCA, 
                            vars = c(existing_genes, "inflammation_Score_scaled"))