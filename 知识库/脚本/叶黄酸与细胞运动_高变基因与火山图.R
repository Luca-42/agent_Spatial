#spc火山图
.libPaths("/work/home/kywgroup01/tools/miniconda/envs/r_spc/lib/R/library")
#setwd("/work/home/kywgroup01/user/spc/work/改数据之后的结果/火山图")
liver.merge_CCA=readRDS( "/work/home/kywgroup01/user/spc/work/livermergeCCAljgfinal.RData")

#选取两组cluster
a="APAP_72h_5"
b="APAP_72h_6"

#marker
markers2 <- FindMarkers(
  object = liver.merge_CCA,
  ident.1 = a,          # 对比组1（cluster 6）
  ident.2 = b,          # 对比组2（cluster 1）
  group.by = 'sample',  # 指定聚类结果列名
  slot = "data",          # 使用标准化后的数据（默认是"data"）
  min.pct = 0.25,         # 基因在至少25%的细胞中表达
  logfc.threshold = 0.25, # 对数倍变化阈值
  only.pos = FALSE        # 保留上调+下调的基因
)#筛选p值太低的

saveRDS(object = markers2,file = paste0('/work/home/kywgroup01/user/spc/work/改数据之后的结果/有序性/',a,'_',b,'_marker.RData'))


#画火山图
library(ggplot2)
library(ggrepel)

# 检查数据列名（确保包含所需字段）
colnames(markers2)

# 创建绘图数据（添加基因名称和显著性标记）
plotdata <- markers2 %>%
  mutate(
    gene = rownames(markers2),
    significance = case_when(
      p_val_adj < 0.05 & avg_log2FC > 0.3 ~ "Upregulated",  # 原阈值 2 → 0.3
      p_val_adj < 0.05 & avg_log2FC < -0.3 ~ "Downregulated",
      TRUE ~ "Not significant"
    )
  )
# 生成火山图
plot <- ggplot(plotdata, aes(x = avg_log2FC, y = -log10(p_val_adj))) +
  geom_point(aes(color = significance, size = pct.1), alpha = 0.7) +
  geom_vline(xintercept = c(-2, 2), linetype = "dashed", color = "grey50") +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "grey50") +
  geom_text_repel(
    aes(label = gene),  # 对所有基因标注
    size = 2,          # 调整字体大小（因为点很多，建议调小）
    max.overlaps = Inf, # 允许无限重叠（否则默认只显示部分）
    box.padding = 0.3,  # 调整标签间距
    segment.color = "grey50",
    min.segment.length = 0.1,
    alpha = 0.7        # 调整标签透明度
  ) +
  scale_color_manual(
    values = c(
      "Upregulated" = "salmon2",
      "Downregulated" = "olivedrab",
      "Not significant" = "gray"
    )
  ) +
  scale_size(range = c(1, 5), name = "Expression Percentage") +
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
print(plot)

# 保存图片
pdf(
  file = paste0('/work/home/kywgroup01/user/spc/work/改数据之后的结果/有序性/',a,'vs',b,'.pdf'),
  height = 6,
  width = 6
)
print(plot)
dev.off()
