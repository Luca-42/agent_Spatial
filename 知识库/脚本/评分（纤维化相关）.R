#评分r_spc
 .libPaths("/work/home/kywgroup01/tools/miniconda/envs/r_spc/lib/R/library" )
# 加载必要包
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
  "6" = "Macrophages&Stellate cell",
  "7" = "Stellate cell",
  "8" = "Endothelial cell",
  "9" = "Cholangiocyte"
)
liver.merge_CCA=readRDS(file = "/work/home/kywgroup01/user/spc/work/livermergeCCAljgfinal.RData")
liver.merge_CCA[['celltype']] = base::unname(celltype[liver.merge_CCA@meta.data$seurat_clusters])


### Part1: 定义肝癌标记基因集（小鼠同源基因）---------------------------------
#ECM沉积与胶原代谢
fibrogenesis_genes <- c("Col1a1", "Col3a1", "Col4a1", "Fn1", "Timp1", "Mmp2", "Lox", "Loxl2")
#肝星状细胞活化
hsc_activation <- c("Acta2", "Pdgfrb", "Des", "Tgfbr1", "Tgfb1", "Ctgf")
#促纤维化炎症：
inflammatory_fibrosis <- c("Tnf", "Il6", "Ccl2", "Ccl5", "Ccr2", "Nlrp3")

hcc_markers = inflammatory_fibrosis

### Part2: 基因存在性验证 -----------------------------------------------------

# 切换到RNA assay（确保使用原始表达数据）
DefaultAssay(liver.merge_CCA) <- "RNA"

# 检查基因是否存在于数据集中
existing_genes <- hcc_markers[hcc_markers %in% rownames(liver.merge_CCA)]
missing_genes <- setdiff(hcc_markers, existing_genes)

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
    features = list(HCC_signature = existing_genes),
    name = "HCC_Score",
    ctrl = 100,
    assay = "RNA"  # 明确指定使用RNA assay
  )
  
  # 标准化评分到0-1范围
  hcc_scores <- liver.merge_CCA$HCC_Score1
  liver.merge_CCA$HCC_Score_scaled <- scales::rescale(hcc_scores, to = c(0,1))
  
} else {
  # 备选方案：AUCell算法
  library(AUCell)
  expr_matrix <- GetAssayData(liver.merge_CCA, assay = "RNA", slot = "data")
  geneSets <- list(HCC_markers = existing_genes)
  rankings <- AUCell_buildRankings(expr_matrix)
  cells_AUC <- AUCell_calcAUC(geneSets, rankings)
  liver.merge_CCA$HCC_AUC <- getAUC(cells_AUC)["HCC_markers",]
}

### Part4: 可视化分析 --------------------------------------------------------
# 创建可视化面板
p1<- FeaturePlot(liver.merge_CCA, 
                  features = "HCC_Score_scaled",
                  reduction = "umap",
                  pt.size = 0.3) +
  scale_color_gradient2(low = "lightblue", mid = "grey", high = "red", 
                        midpoint = 0.5) +
#  ggtitle("inflammation Signature Score")
  ggtitle("Apoptosis Signature Score")
#  ggtitle("proliferation Signature Score")
#  ggtitle("necrosis Signature Score")
p_vln <- VlnPlot(liver.merge_CCA,
                 features = "HCC_Score_scaled",
                 group.by = "celltype",
                 pt.size = 0) +
  stat_summary(fun = median, geom = "point", size = 2, color = "red") +
  xlab("Cluster")

p2 <- DotPlot(liver.merge_CCA, 
              features = existing_genes,
              group.by = "integrated_snn_res.0.4",
              assay = "RNA") + 
  RotatedAxis() +
  scale_color_gradientn(colors = viridis::viridis(20))

# 组合图形
#(p1 | p2) + plot_layout(widths = c(1, 2))
(p1 | p_vln) / p2 + plot_annotation(tag_levels = 'A')


### Part5: 验证分析 ---------------------------------------------------------
# 与已知标记共表达验证
if("Afp" %in% existing_genes){
  FeatureScatter(liver.merge_CCA, 
                 feature1 = "HCC_Score_scaled", 
                 feature2 = "Afp",
                 group.by = "integrated_snn_res.0.4") +
    geom_smooth(method = "lm", color = "darkred")
}

# 细胞类型特异性分析
if("celltype" %in% colnames(liver.merge_CCA@meta.data)){
  RidgePlot(liver.merge_CCA, 
            features = "HCC_Score_scaled", 
            group.by = "celltype") +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))
}

### Part6: 结果导出 ---------------------------------------------------------
# 保存带评分的Seurat对象
#saveRDS(liver.merge_CCA, file = "liver_CCA_with_HCC_scores.rds")

# 导出关键基因表达矩阵
hcc_expression <- FetchData(liver.merge_CCA, 
                            vars = c(existing_genes, "HCC_Score_scaled"))