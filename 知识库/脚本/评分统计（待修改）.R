#衰老与癌变
# 加载必要包
library(Seurat)
library(ggplot2)
library(dplyr)
library(tidyr)

### 参数设置 ------------------------------------------------------------
# 定义需要分析的分组变量（根据实际metadata列名修改）
#group_vars <- c("Adult","APAP_24h","APAP_72h")
#group_vars <- c("Adult_1","Adult_2","APAP_24h_1","APAP_24h_3","APAP_72h_3","APAP_72h_5","APAP_72h_6")
#group_vars <- c("0","1","2","3","4","5","6","7","8","9") 

colnames(liver.merge_CCA@meta.data)
# 定义评分列名（根据实际列名修改）
score_columns <- c("Senescence_Score", "HCC_Score_scaled","Fetal_Score_scaled") 

plot=VlnPlot(liver.merge_CCA,
             features = c("Senescence_Score", "HCC_Score_scaled","Fetal_Score_scaled"), 
             pt.size=0.01,
             split.by = 'sample',
             group.by = 'stage',
             ncol =3)
print(plot)










### 函数定义：分组统计双评分 ---------------------------------------------
calculate_group_scores <- function(seurat_obj, group_var, score_cols) {
  # 检查分组变量是否存在
  if (!group_var %in% colnames(seurat_obj@meta.data)) {
    message(paste("分组变量", group_var, "不存在，跳过分析"))
    return(NULL)
  }
  
  # 检查评分列是否存在
  missing_scores <- setdiff(score_cols, colnames(seurat_obj@meta.data))
  if (length(missing_scores) > 0) {
    message(paste("以下评分列缺失:", paste(missing_scores, collapse = ", ")))
    return(NULL)
  }
  
  # 计算各组的平均评分
  group_means <- seurat_obj@meta.data %>%
    group_by(!!sym(group_var)) %>%
    summarise(
      Senescence_Mean = mean(Senescence_Score, na.rm = TRUE),
      HCC_Mean = mean(HCC_Score_scaled, na.rm = TRUE),
      .groups = 'drop'
    )
  
  return(group_means)
}

### 主分析流程 -----------------------------------------------------------
# 存储所有分组结果
all_group_stats <- list()

# 循环处理每个分组变量
for (group_var in group_vars) {
  group_stats <- calculate_group_scores(liver.merge_CCA, group_var, score_columns)
  
  if (!is.null(group_stats)) {
    # 添加分组变量类型标识
    group_stats$GroupType <- group_var
    all_group_stats[[group_var]] <- group_stats
  }
}

# 合并所有结果
combined_stats <- bind_rows(all_group_stats)

### 可视化 ---------------------------------------------------------------
if (!is.null(combined_stats)) {
  # 基础散点图
  base_plot <- ggplot(combined_stats, 
                      aes(x = Senescence_Mean, 
                          y = HCC_Mean)) +
    geom_point(aes(color = GroupType), size = 5, alpha = 0.8) +
    geom_smooth(method = "lm", se = FALSE, color = "darkred") +
    scale_color_brewer(palette = "Set1") +
    labs(x = "平均衰老评分", 
         y = "平均肝癌评分",
         title = "双评分关联分析") +
    theme_minimal(base_size = 14) +
    theme(legend.position = "bottom")
  
  # 添加分组标签
  labeled_plot <- base_plot + 
    ggrepel::geom_text_repel(
      aes(label = get(names(combined_stats)[1])), # 使用分组变量值作为标签
      size = 3,
      box.padding = 0.5
    )
  
  # 分面可视化
  faceted_plot <- base_plot + 
    facet_wrap(~GroupType, scales = "free") +
    theme(strip.background = element_rect(fill = "grey90"))
  
  # 显示图形
  print(labeled_plot)
  print(faceted_plot)
  
  # 保存结果
  ggsave("scatterplot_labeled.png", labeled_plot, width = 8, height = 6)
  ggsave("scatterplot_faceted.png", faceted_plot, width = 10, height = 6)
} else {
  message("无有效分组数据可供分析")
}

### 统计结果导出 ---------------------------------------------------------
if (!is.null(combined_stats)) {
  # 导出CSV
  write.csv(combined_stats, "group_score_statistics.csv", row.names = FALSE)
  
  # 相关性分析
  cor_results <- combined_stats %>%
    group_by(GroupType) %>%
    summarise(
      Pearson = cor(Senescence_Mean, HCC_Mean, method = "pearson"),
      Spearman = cor(Senescence_Mean, HCC_Mean, method = "spearman")
    )
  
  print(knitr::kable(cor_results, caption = "组间评分相关性"))
}
