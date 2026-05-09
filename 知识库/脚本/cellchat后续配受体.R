#  配受体可视化图-----------------
# 提取前5个对COLLAGEN通路贡献最大的配受体对
topLRs <- pairLR.CCL[1:5, ]

# 循环可视化每个配受体对
for (i in 1:nrow(topLRs)) {
  LR.pair <- topLRs[i, ]
  p <- netVisual_individual(
    cellchat = stim.cellchat,
    signaling = pathway.show,
    pairLR.use = LR.pair,
    layout = "circle"
  )
  print(p)
}


#配受体贡献图-----------------

# 提取COLLAGEN通路中所有配受体对的贡献
LR.contribution <- extractEnrichedLR(
  object = stim.cellchat,
  signaling = pathway.show,
  geneLR.return = FALSE
)

# 按贡献度排序
LR.contribution <- LR.contribution[order(-LR.contribution$weight), ]

# 条形图展示前10个配受体对的贡献
library(ggplot2)
p <- ggplot(LR.contribution[1:10, ], aes(x = reorder(interaction_name, weight), y = weight)) +
  geom_bar(stat = "identity", fill = "steelblue") +
  coord_flip() +
  labs(title = paste("Top 10 LR pairs contributing to", pathway.show),
       x = "LR pair", y = "Contribution weight") +
  theme_minimal()
print(p)

#配受体表达热图------------------


# 提取这些配受体对涉及的基因
LR.genes <- unique(unlist(lapply(LR.contribution$interaction_name_2[1:10], function(x) unlist(strsplit(x, "[-_]")))))

# 提取表达矩阵
expr.mat <- as.matrix(GetAssayData(liver.sub, slot = "data")[LR.genes, ])

# 按细胞类型平均表达
library(dplyr)
meta <- liver.sub@meta.data
expr.avg <- sapply(unique(meta$celltype), function(ct) {
  cells <- rownames(meta)[meta$celltype == ct]
  rowMeans(expr.mat[, cells])
})

# 热图
pheatmap::pheatmap(expr.avg,
                   cluster_rows = TRUE,
                   cluster_cols = TRUE,
                   show_rownames = TRUE,
                   fontsize_row = 8,
                   main = "Expression of top LR genes in cell types")



#配受体空间可视化----------------
# 假设你有一个 Seurat 对象包含 spatial 信息
# 你需要将 CellChat 的配受体映射回空间图
SpatialFeaturePlot(liver.sub, features = c("Col1a1", "Itgb1"))  # 举例：COLLAGEN 通路中的配受体