#spc火山图，环境使用：

setwd("/work/home/kywgroup01/user/spc/work/改数据之后的结果/火山图")
#liver.merge_CCA=readRDS( "/work/home/kywgroup01/user/spc/work/livermergeCCAljgfinal.RData")
#table(celltype,cluster)

#选取两组cluster
a="2"
b="9"

#marker
markers2 <- FindMarkers(
  object = liver.merge_CCA,
  ident.1 = a,          # 对比组1（cluster 6）
  ident.2 = b,          # 对比组2（cluster 1）
  group.by = 'integrated_snn_res.0.4',  # 指定聚类结果列名
  slot = "data",          # 使用标准化后的数据（默认是"data"）
  min.pct = 0.25,         # 基因在至少25%的细胞中表达
  logfc.threshold = 0.25, # 对数倍变化阈值
  only.pos = FALSE        # 保留上调+下调的基因
)#筛选p值太低的

markers2=readRDS(file = ""

#画火山图
library(ggplot2)
library(ggrepel)

# 检查数据列名（确保包含所需字段）
colnames(markers2)

# 创建绘图数据（添加基因名称和显著性标记）
plotdata <- markers2 %>%
  mutate(
    gene = rownames(markers2),  # 确保基因名称存在
    significance = case_when(
      p_val_adj < 0.05 & avg_log2FC > 2 ~ "Upregulated",
      p_val_adj < 0.05 & avg_log2FC < -2 ~ "Downregulated",
      TRUE ~ "Not significant"
    )
  )

# 生成火山图
plot <- ggplot(plotdata, aes(x = avg_log2FC, y = -log10(p_val_adj))) +
  geom_point(aes(color = significance, size = pct.1), alpha = 0.7) +
  geom_vline(xintercept = c(-2, 2), linetype = "dashed", color = "grey50") +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "grey50") +
  geom_text_repel(
    data = subset(plotdata, abs(avg_log2FC) > 2 & p_val_adj < 0.05),
    aes(label = gene),
    size = 3,
    max.overlaps = 20,  # 控制重叠标签数量
    box.padding = 0.5,
    segment.color = "grey50"
  ) +
  scale_color_manual(
    values = c(
      "Upregulated" = "salmon2",
      "Downregulated" = "olivedrab",
      "Not significant" = "gray"
    )
  ) +
  scale_size(range = c(1, 5), name = "Expression Percentage") +  # 调整点大小范围
  labs(
    title = paste0("Cluster ",a," vs Cluster ",b,": Differential Expression"),
    x = "Log2 Fold Change",
    y = "-Log10(Adjusted p-value)"
  ) +
  theme_bw() +
  theme(
    plot.title = element_text(face = "bold", hjust = 0.5, size = 14),
    legend.position = "right",
    panel.grid = element_blank(),
    plot.background = element_rect(fill = "transparent", colour = NA)
  )

# 保存图片
pdf(
  file = paste0('/work/home/kywgroup01/user/spc/work/改数据之后的结果/火山图/',a,'vs',b,'.pdf'),
  height = 8,
  width = 10
)
print(plot)
dev.off()
