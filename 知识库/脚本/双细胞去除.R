#双联体细胞检测，使用spc-double环境     
#如果使用了SCT，需要将NormalizeData注释掉，并且设置所有sct = TRUE
#
library(DoubletFinder)
library(Seurat)

#读入
liver.merge_CCA=readRDS(file = "/work/home/kywgroup01/user/spc/work/livermergev4.RData")
# 查看对象中的细胞数量
dim(liver.merge_CCA)
# 检查元数据
head(liver.merge_CCA@meta.data)

#预处理------------------------
liver.merge_CCA <- NormalizeData(liver.merge_CCA)    
liver.merge_CCA <- FindVariableFeatures(liver.merge_CCA)
liver.merge_CCA <- ScaleData(liver.merge_CCA)
liver.merge_CCA <- RunPCA(liver.merge_CCA)
liver.merge_CCA <- RunUMAP(liver.merge_CCA, dims = 1:10)

#设置参数优化pk值----------------------
sweep.res <- paramSweep(liver.merge_CCA, PCs = 1:10, sct = FALSE)
sweep.stats <- summarizeSweep(sweep.res, GT = FALSE)
bcmvn <- find.pK(sweep.stats)  # 选择最高BCmetric对应的pK值
optimal_pK <- as.numeric(as.character(bcmvn$pK[which.max(bcmvn$BCmetric)]))

#估计双联体比例（nExp）-----------------
nExp <- round(0.008 * ncol(liver.merge_CCA))  # 按需调整比例

#运行DoubletFinder-----------------
class(liver.merge_CCA)
print(liver.merge_CCA[["pca"]])
print(optimal_pK)
print(nExp)

liver.merge_CCA <- doubletFinder(
  liver.merge_CCA,
  PCs = 1:10,                # 与PCA使用的dims一致
  pN = 0.25,                  # 默认参数
  pK = optimal_pK,            # 优化后的pK值
  nExp = nExp,                # 估计的双联体数
  sct = FALSE                 # 若使用SCT标准化则设为TRUE
)

#（根据head更改参数）结果与可视化-------------------------------
head(liver.merge_CCA@meta.data)            # 列名类似"DF.classifications_0.25_0.3_30
#根据上一步更改下一秒的参数
p=DimPlot(liver.merge_CCA, group.by = "DF.classifications_0.25_0.02_487")+    #可视化双联体
  ggtitle("Find Double Cell") +  # 添加主标题
  theme(plot.title = element_text(hjust = 0.5, size = 16, face = "bold"))  # 居中并加粗标题
pdf(file=paste0('/work/home/kywgroup01/user/spc/work/改数据之后的结果/双细胞/Doubleumap.pdf'),height = 6,width = 6)
print(p)
dev.off()

#过滤双联体
seurat_clean <- subset(liver.merge_CCA, DF.classifications_0.25_0.02_487 == "Singlet")   
seurat_double <- subset(liver.merge_CCA, DF.classifications_0.25_0.02_487 == "Doublet")   
saveRDS(object = seurat_clean,file = "/work/home/kywgroup01/user/spc/work/改数据之后的结果/双细胞/Doubleclean.RData")


#小提琴图------------------
doublet_col <- "DF.classifications_0.25_0.02_487"

violin_plot <- VlnPlot(
  #seurat_double,
  liver.merge_CCA,
  features = "nCount_RNA",  # 使用 UMI 计数（或其他数值特征）
  group.by = "stage",      # 按样本分组
  split.by = doublet_col,   # 按双联体分类拆分
  pt.size = 0,             # 不显示点（避免过密）
  cols = c("Singlet" = "gray70", "Doublet" = "#E41A1C"),  # 自定义颜色
  log = FALSE               # 对数坐标（可选）
) +
  ggtitle("violin_plot") +
  xlab("stage") +
  ylab("UMI Count") +
  theme(
    plot.title = element_text(size = 16, hjust = 0.5, face = "bold"),
    axis.text.x = element_text(angle = 45, hjust = 1)  # 样本名倾斜 45°
  )
print(violin_plot)

pdf(file=paste0('/work/home/kywgroup01/user/spc/work/改数据之后的结果/双细胞/小提琴图.pdf'),height = 6,width = 6)
print(violin_plot)
dev.off()

#比例图-----------------------
library(ggplot2)
meta_data <- liver.merge_CCA@meta.data
# 计算所有分类的比例（Singlet + Doublet）
full_ratio <- meta_data %>%
  group_by(stage, .data[[doublet_col]]) %>%
  summarise(count = n()) %>%
  mutate(ratio = count / sum(count))

# 并排柱状图
stacked_bar <- ggplot(full_ratio, 
                     aes(x = stage, y = ratio, fill = .data[[doublet_col]])) +
  geom_bar(stat = "identity", position = position_dodge(), width = 0.7) +
  geom_text(aes(label = scales::percent(ratio, accuracy = 0.1)),
            position = position_dodge(width = 0.7),
            vjust = -0.5, size = 3.5) +
  scale_fill_manual(values = c("Singlet" = "#377EB8", "Doublet" = "#E41A1C")) +
  scale_y_continuous(labels = scales::percent) +
  labs(title = "Single vs Double",
       x = "stage",
       y = "Percentage",
       fill = "Classification") +
  theme_classic(base_size = 14) +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold"),
    axis.text.x = element_text(angle = 45, hjust = 1)
  )

print(stacked_bar)

pdf(file=paste0('/work/home/kywgroup01/user/spc/work/改数据之后的结果/双细胞/比例图.pdf'),height = 6,width = 6)
print(stacked_bar)
dev.off()


#空间---------------
# 加载包（与您的模板一致）
library(Seurat)
library(ggplot2)
library(dplyr)
library(tidyr)

head(liver.merge_CCA@meta.data)            # 列名类似"DF.classifications_0.25_0.3_30

# 假设双联体分类列名为（根据实际修改）：
doublet_col <- "DF.classifications_0.25_0.02_487"

# 样本列表（与模板一致）
Sample.ls <- c("Adult_1", "Adult_8", "APAP_24h_1", "APAP_24h_3", "APAP_72h_3", "APAP_72h_5", "APAP_72h_6")

# 颜色设置
color_mapping <- c("Doublet" = "#E41A1C", "Singlet" = "gray90")  # 双联体红色，单细胞浅灰色

# 循环生成每个样本的空间图
for (i in Sample.ls) {
  # 提取当前样本数据
  liver <- subset(liver.merge_CCA, sample == i)
  
  # 获取细胞坐标和双联体分类
  ident <- liver@meta.data[[doublet_col]]
  df <- data.frame(cell_id = rownames(liver@meta.data), doublet = ident)
  
  # 解析空间坐标（与模板一致）
  df1 <- df %>% 
    separate(cell_id, into = c(NA, NA, "coord"), sep = "_", remove = FALSE) %>%
    separate(coord, into = c("B", "A"), sep = "x") %>%
    mutate(
      B = factor(B, levels = rev(as.character(1:96))),  # 调整坐标顺序
      A = as.numeric(A)
    )
  
  # 画图
  pdf(file = paste0('/work/home/kywgroup01/user/spc/work/改数据之后的结果/双细胞/doublet_', i, '.pdf'), 
      height = 12, width = 8.8)
  
  p <- ggplot(df1, aes(x = 97 - as.numeric(B), y = A, color = doublet)) +
    geom_point(shape = 15, size = 1.8, alpha = 0.8) +  # 方形点，适当透明度
    scale_color_manual(values = color_mapping) +
    labs(title = paste0("Doublet Spatial Distribution: ", i),
         x = "barcodeB", 
         y = "barcodeA") +
    scale_x_continuous(limits = c(0, 96), expand = c(0, 0)) +
    scale_y_reverse(limits = c(96, 0), expand = c(0, 0)) +  # Y轴反转以匹配空间坐标
    coord_equal() +  # 保持纵横比
    theme_classic() +
    theme(
      plot.title = element_text(hjust = 0.5, size = 20, face = "bold"),
      axis.text = element_blank(),
      axis.ticks = element_blank(),
      axis.title = element_text(size = 15),
      legend.position = "right",
      panel.background = element_blank()
    )
  
  print(p)
  dev.off()
}

rm(list = ls())
gc()  # 强制垃圾回收，释放内存
