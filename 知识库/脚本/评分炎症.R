# 炎症微环境分析脚本
library(Seurat)
library(ggplot2)
library(dplyr)
library(patchwork)

### 模块1：炎症相关基因集定义 ------------------------------------------
# 经典炎症反应标记（PMID: 32561753, 33177698）
inflammation_genes <- c(
  pro_inflammatory = c("Il6", "Tnf", "Il1b", "Ccl2", "Ccl5", 
                       "Cxcl1", "Cxcl2", "Cxcl10", "Nlrp3", "Ptgs2"),
  anti_inflammatory = c("Il10", "Tgfb1", "Il4", "Il13", "Arg1"),
  # 细胞类型特异性标记
  macrophage = c("Adgre1", "Cd68"),
  neutrophil = c("S100a8", "S100a9"),
  # 炎症相关通路核心基因
  nfkb = c("Nfkb1", "RelA", "IkBkg")
)

### 模块2：基因验证与预处理 ---------------------------------------------
# 检查基因存在性
available_genes <- lapply(inflammation_genes, function(genes){
  genes[genes %in% rownames(seurat_obj)]
})

# 自动处理命名问题
if(sum(lengths(available_genes)) < 10){
  message("尝试大小写校正...")
  corrected_genes <- lapply(inflammation_genes, function(genes){
    sapply(genes, function(g){
      rownames(seurat_obj)[grep(paste0("^",g,"$"), 
                                rownames(seurat_obj), 
                                ignore.case = T)]
    }) %>% unlist() %>% unique()
  })
}

# 生成最终基因列表
final_genes <- unique(unlist(available_genes))

### 模块3：炎症评分计算 ------------------------------------------------
# 方法1：加权模块评分（促炎/抗炎分开计算）
seurat_obj <- AddModuleScore(seurat_obj,
                             features = list(
                               ProInflammation = final_genes[final_genes %in% inflammation_genes$pro_inflammatory],
                               AntiInflammation = final_genes[final_genes %in% inflammation_genes$anti_inflammatory]
                             ),
                             name = "Inflammation",
                             ctrl = 100,
                             seed = 123)

# 计算净炎症评分
seurat_obj$NetInflammation <- seurat_obj$Inflammation1 - seurat_obj$Inflammation2

# 方法2：通路活性评分（可选）
# 使用AUCell或Vision包进行通路活性分析

### 模块4：可视化分析 ------------------------------------------------
# 可视化1：UMAP投影
p1 <- FeaturePlot(seurat_obj, 
                  features = c("Inflammation1", "Inflammation2", "NetInflammation"),
                  blend = T, 
                  order = T) &
  scale_colour_gradientn(colours = c("grey90", "blue", "red"))

# 可视化2：分群差异
p2 <- VlnPlot(seurat_obj,
              features = "NetInflammation",
              group.by = "celltype",
              pt.size = 0) +
  geom_boxplot(width=0.2) +
  stat_compare_means(label = "p.signif")

# 可视化3：细胞互作网络（CellChat）
if(require(CellChat)){
  cellchat <- createCellChat(seurat_obj@assays$RNA$data, 
                             meta = seurat_obj@meta.data,
                             group.by = "celltype")
  cellchat <- identifyOverExpressedGenes(cellchat)
  cellchat <- computeCommunProb(cellchat)
  netVisual_chord_gene(cellchat, sources.use = c(1,2), targets.use = c(3,4), 
                       lab.cex = 0.8, legend.pos.y = 30)
}

### 模块5：统计学分析 ------------------------------------------------
# 分析1：样本间差异
if("sample" %in% colnames(seurat_obj@meta.data)){
  compare_list <- list(c("Control", "Disease1"), c("Disease1", "Disease2"))
  p3 <- ggplot(seurat_obj@meta.data, aes(sample, NetInflammation)) +
    geom_violin(aes(fill = sample)) +
    geom_boxplot(width=0.2) +
    stat_compare_means(comparisons = compare_list) +
    theme_classic()
}


### 模块6：结果导出 ------------------------------------------------
# 保存结果
saveRDS(seurat_obj, "seurat_with_inflammation_scores.rds")

# 导出可视化图形
ggsave("inflammation_analysis.pdf", 
       plot = (p1 | p2) / p3, 
       width = 16, height = 12)

### 高级分析建议 --------------------------------------------------
# 1. 空间炎症分析（SpatialDecon/SPOTlight）
# 2. 与代谢重编程关联（scMetabolism）
# 3. 拟时序分析（Monocle3）