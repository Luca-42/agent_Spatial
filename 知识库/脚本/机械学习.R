#spc机械学习 使用环境spc-ai
.libPaths()

library(caret)#不能用
library(randomForest )
library(e1071)
library(ggplot2 )
library(Seurat)
library(dplyr)
set.seed(123)

#载入公共数据与我的数据------------------------
traindata <- readRDS("/work/home/kywgroup01/user/spc/data/opendata/GSE223558/all_lineages.rds")
testdata=readRDS(file = "/work/home/kywgroup01/user/spc/work/livermergeCCAljg2.RData")

#merge之后共同pca-----------------
liver.merge=merge(traindata,y = c(testdata),add.cell.ids = c(train,test),merge.data = T)

table(liver.merge$CellType,liver.merge$orig.ident,) 
liver.merge <- NormalizeData(liver.merge, normalization.method = "LogNormalize", scale.factor = 10000)
liver.merge <- FindVariableFeatures(liver.merge, selection.method = "vst", nfeatures = 2000)
liver.merge <- ScaleData(liver.merge, features = rownames(liver.merge))
liver.merge <- RunPCA(liver.merge, features = VariableFeatures(liver.merge), npcs = 50)

if(FALSE){  #注释掉了
liver.merge <- RunUMAP(liver.merge, dims = 1:20, reduction = "pca")
color.ls2 = c("#FF5733", "#33FF57", "#3357FF", "#FF33A1", "#33FFF5", "#FF8C33", "#8C33FF",
              "#FF338C", "#33FFA5", "#FFC433", "#33D4FF", "#FF3357", "#33FF8C", "#5733FF", "#FF5733",
              "#D433FF", "#FF33C4", "#57FF33", "#338CFF", "#C4FF33", "#FF33D4", "#33FFC4", "#FF8C57",
              "#5733FF", "#33FFB5", "#FF5733", "#5733FF", "#33FFDA", "#FF57B5", "#8CFF57", "#FFDA33",
              "#33B5FF")
cluster_u <- DimPlot(liver.merge, group.by ='CellType', reduction = "umap", label = T,shuffle = T,raster=FALSE) + 
  scale_color_manual(values = color.ls2)+ggtitle('CCA_cluster')+theme(plot.title = element_text(size=20,hjust=0.5))
print(cluster_u)
}
#分开--------------------------------
traindata=subset(liver.merge,orig.ident==c("P1TLH","P2TLH","P3TLH","P4TLH","P5TLH"))
testdata=subset(liver.merge,orig.ident==c("Adult_1","Adult_8","APAP_24h_1","APAP_24h_3","APAP_72h_3","APAP_72h_5","APAP_72h_6"))
#提取数据集（data）-------------------
trainframe <- as.data.frame(as.matrix(traindata@assays[["RNA"]]@data))
#添加基因名与细胞名(celltype)
cell_type_df <- data.frame(
  Cell_ID = rownames(traindata@meta.data),  # 细胞编号
  Cell_Type = traindata@meta.data[["CellType"]]  # 替换为实际的细胞类型列名
)
trainframe$gene <- rownames(trainframe)# 添加基因名作为列
                                       # 添加细胞名作为列
                                       # 
testframe <- as.data.frame(as.matrix(testdata@assays[["RNA"]]@data))
#添加基因名与细胞名(celltype)
testframe$gene <- rownames(testframe)  # 添加基因名作为列
                                       # 添加细胞名作为列
                                       # 
#提取数据集（pca）-------------------
#train
pca_train <- as.data.frame(traindata@reductions[["pca"]]@cell.embeddings)
#添加基因名(或者pca)与细胞名(CellType)
cell_type_df <- data.frame(            # 添加细胞名作为列
  Cell_ID = rownames(traindata@meta.data), 
  Cell_Type = traindata@meta.data[["CellType"]] 
)          
pca_train$Cell_ID <- rownames(pca_train)
pca_train <- merge(pca_train, cell_type_df, by = "Cell_ID", all.x = TRUE)
head(pca_train)
#转化为因子类型
class(pca_train$Cell_Type)
pca_train$Cell_Type <- as.factor(pca_train$Cell_Type)

#test 
pca_test <- as.data.frame(testdata@reductions[["pca"]]@cell.embeddings)
#添加基因名(或者pca)与细胞名(CellType)
cell_type_df <- data.frame(            # 添加细胞名作为列
  Cell_ID = rownames(testdata@meta.data), 
  Cell_Type = testdata@meta.data[["CellType"]] 
) 
pca_test$Cell_ID <- rownames(pca_test)

#训练模型（目标变量是celltype）-------------------
#训练
rf_model <- randomForest(Cell_Type ~ ., data=pca_train, ntree=500, mtry=2)
# 查看模型
print(rf_model)
# 查看特征重要性
importance(rf_model)

#可视化评估模型----------------------
#查看哪些PC对分类贡献最大。
varImpPlot(rf_model, main = "Variable Importance")#值越高表示该PC对分类越重要。

#误差率随树数量的变化
#三条线分别表示OOB误差、各类别误差，稳定后说明树数量足够。
plot(rf_model, main = "Error Rate vs. Number of Trees")

#自动预测注释------------------
predicted_celltypes <- predict(rf_model, newdata = pca_test)
head(predicted_celltypes)
#概率
predicted_probs <- predict(rf_model, newdata = pca_test, type = "prob")
# 查看前5个细胞的概率分布
head(predicted_probs)
#合并回seurat对象

#验证注释------------------




