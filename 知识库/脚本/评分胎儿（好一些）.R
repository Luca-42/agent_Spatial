# 加载必要包
library(Seurat)
library(ggplot2)
library(dplyr)

### 步骤1：定义胎儿肝脏特征基因集 ------------------------------------------
# 经典小鼠胎儿肝细胞标记（PMID: 30220460, 28798046）
fetal_genes <- c(
  "Afp",       # 甲胎蛋白（胎肝特征标记）
  "H19",       # 印记基因（胎肝高表达）
  "Dlk1",      # Delta-like 1 homolog（胎肝祖细胞）
  "Gpc3",      # Glypican-3（胎肝发育）
  "Igf2",      # 胰岛素样生长因子2
  "Cyp3a16",   # 胎儿特异性细胞色素P450
  "Ttr",       # 转甲状腺素蛋白（胎肝分泌）
  "Apoa1",     # 载脂蛋白A1
  "Hamp",      # 铁调素（胎肝低表达）
  "Hnf4a",     # 肝细胞核因子4α（早期分化）
  "Hhex",      # 造血干细胞标记
  "Cd34",      # 造血祖细胞标记
  "Sox9",      # 胆管祖细胞标记
  "Alb"        # 白蛋白（作为成熟度对照）
)

### 步骤2：基因存在性验证与校正 -------------------------------------------
# 检查基因存在情况
existing_genes <- fetal_genes[fetal_genes %in% rownames(liver.merge_CCA)]
missing_genes <- setdiff(fetal_genes, existing_genes)

# 自动处理常见命名问题
if(length(missing_genes) > 0){
  message("未检测到以下基因:")
  print(missing_genes)
  
  # 尝试大小写匹配
  corrected <- sapply(missing_genes, function(g){
    rownames(liver.merge_CCA)[grep(paste0("^", g, "$"), 
                                   rownames(liver.merge_CCA), 
                                   ignore.case = TRUE)]
  })
  corrected <- unlist(corrected)
  
  if(length(corrected) > 0){
    message("通过大小写匹配找到:")
    print(corrected)
    existing_genes <- unique(c(existing_genes, corrected))
  }
}

# 最终检查
if(length(existing_genes) < 5){
  warning(paste("仅找到", length(existing_genes), "个胎肝基因，建议检查基因注释版本"))
}

### 步骤3：胎儿特征评分计算 ----------------------------------------------
# 切换至RNA assay
DefaultAssay(liver.merge_CCA) <- "RNA"

# 方法1：Seurat模块评分
liver.merge_CCA <- AddModuleScore(
  object = liver.merge_CCA,
  features = list(Fetal_Signature = existing_genes),
  name = "Fetal_Score",
  ctrl = 100,
  seed = 123
)

# 重命名评分列
liver.merge_CCA$Fetal_Score <- liver.merge_CCA$Fetal_Score1
# 标准化评分到0-1范围
fetal_score <- liver.merge_CCA$Fetal_Score
liver.merge_CCA$Fetal_Score_scaled <- scales::rescale(fetal_score, to = c(0,1))

### 步骤4：结果可视化 ----------------------------------------------------
# 可视化1：UMAP投影
p_umap <- FeaturePlot(liver.merge_CCA, 
                      features = "Fetal_Score_scaled",
                      reduction = "umap",
                      pt.size = 0.3) +
  scale_colour_gradientn(
    colours = c("navy", "lightgray", "red"),
    limits = c(0, 1) # 根据实际调整
  ) +
  ggtitle("胎儿肝脏特征评分")

# 可视化2：分群表达
p_vln <- VlnPlot(liver.merge_CCA,
                 features = "Fetal_Score_scaled",
                 group.by = "integrated_snn_res.0.4",
                 pt.size = 0) +
  stat_summary(fun = median, geom = "point", size = 2, color = "red") +
  xlab("Cluster")

# 可视化3：关键基因表达验证
p_dot <- DotPlot(liver.merge_CCA, 
                 features = existing_genes,
                 group.by = "integrated_snn_res.0.4") + 
  RotatedAxis() +
  scale_color_viridis_c()

# 组合图形
library(patchwork)
(p_umap | p_vln) / p_dot + plot_annotation(tag_levels = 'A')

### 步骤5：发育阶段验证（需stage信息）------------------------------------
if("stage" %in% colnames(liver.merge_CCA@meta.data)){
  # 阶段相关性分析
  stage_test <- wilcox.test(Fetal_Score_scaled ~ stage, 
                            data = liver.merge_CCA@meta.data)
  
  # 阶段差异可视化
  p_stage <- ggplot(liver.merge_CCA@meta.data, 
                    aes(x = stage, y = Fetal_Score_scaled)) +
    geom_violin(aes(fill = stage), alpha = 0.6) +
    geom_boxplot(width = 0.1, outlier.shape = NA) +
    labs(title = paste("p-value:", format(stage_test$p.value, scientific = T))) +
    theme_classic()
  
  print(p_stage)
}

### 步骤6：结果保存 ------------------------------------------------------
# 保存带评分的对象
saveRDS(liver.merge_CCA, "liver_with_fetal_scores.rds")

# 导出关键数据
write.csv(data.frame(
  Cell = colnames(liver.merge_CCA),
  Fetal_Score_scaled = liver.merge_CCA$Fetal_Score_scaled,
  Stage = liver.merge_CCA$stage %||% NA,
  Cluster = liver.merge_CCA$integrated_snn_res.0.4
), "fetal_scores.csv")