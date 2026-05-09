# 加载必要包
library(Seurat)
library(ggplot2)
library(dplyr)

### 数据准备 ------------------------------------------------------------
# 提取评分数据（确保评分列存在）
if (!all(c("Senescence_Score", "HCC_Score_scaled") %in% colnames(liver.merge_CCA@meta.data))) {
  stop("请先完成衰老评分和肝癌评分计算")
}

# 创建绘图数据框（包含分组信息）
plot_data <- FetchData(liver.merge_CCA, 
                       vars = c("HCC_Score_scaled", "Fetal_Score_scaled", 
                                "integrated_snn_res.0.4", "stage", "sample"))

### 大数据优化策略 ------------------------------------------------------
# 策略1：分层随机采样（保持各cluster比例）
set.seed(123)
if(nrow(plot_data) > 20000) {
  sampled_data <- plot_data %>% 
    group_by(integrated_snn_res.0.4) %>% 
    slice_sample(prop = 0.3) %>% # 按30%比例采样
    ungroup()
  message("已降采样至", nrow(sampled_data), "个细胞")
} else {
  sampled_data <- plot_data
}

### 基础散点图函数 ------------------------------------------------------

#我自己写的
p = ggplot(data = sampled_data) + 
  geom_point(mapping = aes(x = HCC_Score_scaled, y = Fetal_Score_scaled))+
  labs(x = "衰老评分", y = "肝癌评分") 

print(p)

#ai写的
create_scatter <- function(data, color_var = NULL, facet_var = NULL) {
  p <- ggplot(data, aes(x = Senescence_Score, y = HCC_Score_scaled)) +
    geom_point(
      aes(color = !!sym(color_var)), 
      alpha = current_alpha, 
      size = 0.8, 
      shape = 16 # 使用实心圆提高渲染效率
    ) +
    geom_hex(
      bins = 50, # 添加六边形密度图
      alpha = 0.7,
      show.legend = FALSE
    ) +
    scale_fill_viridis_c(option = "B") +
    labs(x = "衰老评分", y = "肝癌评分") +
    theme_bw(base_size = 12) +
    theme(
      panel.grid.minor = element_blank(),
      legend.position = "bottom"
    )
  
  # 添加分面
  if(!is.null(facet_var)){
    p <- p + facet_wrap(as.formula(paste("~", facet_var)))
  }
  
  return(p)
}

### 分面可视化 ----------------------------------------------------------
#integrated_snn_res.0.4 <- c("0","1","2","3","4","5","6","7","8","9") 
#Stage= c("Adult","Adult","APAP_24h","APAP_24h","APAP_72h","APAP_72h","APAP_72h")
# 按cluster着色
p_cluster <- create_scatter(sampled_data, color_var = integrated_snn_res.0.4) +
  guides(color = guide_legend(
    title = "Cluster",
    override.aes = list(size=3, alpha=1) # 图例显示更清晰
  )) 

# 按stage分面
p_stage <- create_scatter(sampled_data, facet_var = "stage") +
  theme(strip.text = element_text(size=10))

### 组合输出 -----------------------------------------------------------
# 使用拼图包组合图形
library(patchwork)
combined_plot <- (p_cluster + p_stage) + 
  plot_layout(widths = c(2, 3)) +
  plot_annotation(tag_levels = 'A')

# 显示并保存
print(combined_plot)
ggsave("combined_scatter.png", combined_plot, width = 16, height = 8, dpi = 300)

### 附加统计层 ---------------------------------------------------------
# 添加密度等高线（可选）
p_cluster + 
  geom_density_2d(color = "red", linetype = "dashed", size = 0.5)

# 分位数标注（核心分布区域）
quantile_data <- sampled_data %>%
  summarise(
    x_q25 = quantile(Senescence_Score, 0.25),
    x_q75 = quantile(Senescence_Score, 0.75),
    y_q25 = quantile(HCC_Score_scaled, 0.25),
    y_q75 = quantile(HCC_Score_scaled, 0.75)
  )

p_cluster +
  geom_rect(
    data = quantile_data,
    aes(xmin = x_q25, xmax = x_q75, 
        ymin = y_q25, ymax = y_q75),
    fill = NA, 
    color = "darkred",
    size = 1
  )