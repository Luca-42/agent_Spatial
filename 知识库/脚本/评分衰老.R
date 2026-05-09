#spc衰老评分
# 加载所需的包
library(Seurat)
library(ggplot2)

#查找基因
rownames(liver.merge_CCA)[grep("^Cxcl1", rownames(liver.merge_CCA), ignore.case = T)]

  # 定义经典衰老标记基因（示例列表，需根据实际研究替换）
senescence_genes <- c(
  "Cdkn1a",   # 对应人类CDKN1A(p21)
  "Cdkn2a",   # 对应人类CDKN2A(p16INK4a)
  "Lmnb1",    # 对应人类LMNB1（注意：小鼠通常使用首字母小写命名）
  "Trp53",    # 对应人类TP53(p53)
  "Cdkn2d",   # 对应人类CDKN2D(p19ARF)
  "Cxcl1",    # 同源基因（SASP因子）
  "Il6",      # 同源基因（SASP因子）
  "Mmp1a",    # 小鼠对应MMP1（注意：小鼠MMP1对应基因为Mmp1a）
  "Serpine1",  # 同源基因PAI-1
  "Igfbp2",
  "B2m",        # β-2-microglobulin（SASP相关）
  "Timp1",      # 金属蛋白酶抑制剂
  "Igfbp5",
  "Sharpin")
  # 切换到RNA assay（确保使用原始表达数据）
  DefaultAssay(liver.merge_CCA) <- "RNA"
  
  # 检查基因是否存在
  available_genes <- senescence_genes[senescence_genes %in% rownames(liver.merge_CCA)]
  if (length(available_genes) < 3) {
    warning(paste("仅找到", length(available_genes), "个衰老标记基因，结果可靠性可能降低"))
  }
  print(senescence_genes %in% rownames(liver.merge_CCA))
  # 计算衰老得分
  liver.merge_CCA <- AddModuleScore(
    object = liver.merge_CCA,
    features = list(SASP = available_genes), # 可添加多个基因集
    name = "Senescence",
    ctrl = 100,   # 控制基因数量
    seed = 123    # 随机种子保证可重复性
  )
  
  # 重命名得分列（自动生成的列名为Senescence1）
  colnames(liver.merge_CCA@meta.data) <- gsub(
    "Senescence1", 
    "Senescence_Score", 
    colnames(liver.merge_CCA@meta.data)
  )
  senescence_score <- liver.merge_CCA$Senescence_Score
  liver.merge_CCA$senescence_score_scaled <- scales::rescale(senescence_score, to = c(0,1))
  # 可视化结果
  p <- FeaturePlot(
    object = liver.merge_CCA,
    features = "senescence_score_scaled",
    reduction = "umap",
    pt.size = 0.5
  ) + 
    scale_colour_gradientn(
      colours = c("navy", "lightgray", "red"),
      limits = c(0,1) # 根据实际得分调整范围
    ) +
    ggtitle("Senescence Score Projection")
  
  print(p)
  
  # 保存修改后的Seurat对象
  # saveRDS(liver.merge_CCA, "liver_CCA_with_senescence.rds")
  
