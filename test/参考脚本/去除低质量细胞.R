#去除cluster3
liver.merge_CCA=readRDS("/work/home/kywgroup01/user/spc/work/livermergeCCAljgfinal.RData")

#查看
colnames(liver.merge_CCA@meta.data)
table(liver.merge_CCA$integrated_snn_res.0.4)

# 假设要排除 cluster 3
liver.merge_CCA <- subset(liver.merge_CCA, idents = "3", invert = TRUE)
table(liver.merge_CCA$integrated_snn_res.0.4)
#去除基因数少的点
summary(liver.merge_CCA$nFeature_RNA)  # 查看最小值、中位数、最大值
liver.merge_CCA <- subset(liver.merge_CCA, subset = nFeature_RNA > 350)
table(liver.merge_CCA$integrated_snn_res.0.4)
