#轨迹分析2 使用Monocle3
setwd("/work/home/kywgroup01/user/spc/work/改数据之后的结果/轨迹分析")   #设置工作路径
.libPaths("/work/home/kywgroup01/tools/miniconda/envs/spc-monocle/lib/R/library" )
.libPaths()
library(monocle3)
library(SingleCellExperiment)
library(Matrix)
library(Seurat)  # 如果从 Seurat 对象转换数据
library(tidyverse)
library(patchwork)
library(ggplot2)
library(ggpubr)
library(leidenbase)
set.seed(123)
#预处理与注释----------------------------
liver.merge_CCA=readRDS(file = "/work/home/kywgroup01/user/spc/work/livermergeCCAljgfinal.RData")
colnames(liver.merge_CCA@meta.data)
liver.merge_CCA <- FindClusters(liver.merge_CCA, resolution = 0.4, verbose = FALSE)
DimPlot(liver.merge_CCA,label = T)
# 假设你的cluster数字与细胞类型对应如下（请务必根据实际数据修改！）
celltype <- c(
  "0" = "Necrotic tissue",
  "1" = "Hepatocyte 1",
  "2" = "Hepatocyte 2",
  "3" = "Hepatocyte 3",
  "4" = "Hepatocyte 4", 
  "5" = "Hepatocyte 5",
  "6" = "Immune&Progenitor cell",
  "7" = "Stellate cell",
  "8" = "Endothelial cell",
  "9" = "Cholangiocyte"
)
liver.merge_CCA[['celltype']] = base::unname(celltype[liver.merge_CCA@meta.data$seurat_clusters])
DimPlot(liver.merge_CCA,group.by = "celltype", label = TRUE,)

#提取部分celltype---------------------------------
celltype2=c("Immune&Progenitor cell","Stellate cell")  #https://chat.deepseek.com/a/chat/s/276c36d5-2977-41e8-98bc-78364f90e42e
seu_obj <- subset(x = liver.merge_CCA,subset = celltype %in% celltype2)
#Monocle3流程-------------------------------------
data=GetAssayData(seu_obj,assay = "RNA",slot ='counts')       #提取原始数据
cell_metadata= seu_obj@meta.data                              #提取元数据
gene_metadata=data.frame(gene_short_name=rownames(data))    #创建基因注释数据框
rownames(gene_metadata)=rownames(data)                      #设置行名为基因名

#创建celldataset对象，输入表达矩阵，细胞元数据，基因注释
cds=new_cell_data_set(data,cell_metadata = cell_metadata,gene_metadata = gene_metadata)
cds=preprocess_cds(cds,num_dim=50)
plot_pc_variance_explained(cds)
#去批次（可选）
cds=align_cds(cds, alignment_group = "orig.ident")

#PCA降维
cds=reduce_dimension(cds,preprocess_method ="PCA")

#展示monocle细胞类型---------------------------------
#警告：No trajectory to plot. Has learn_graph() been called yet?是正常的，因为还没画路线图
plot_cells(cds)
plot_cells(cds,color_cells_by = "celltype",cell_size = 0.5,group_label_size = 5)
#展示monocle与基因表达 #可以改
markers=c(   
  "Cyp2e1",
  "Cyp2c29",
  "Cyp2a5",
  "Cyp3a25"
)
plot_cells(cds, genes =markers ,cell_size = 0.5,group_label_size = 5)


# 假入要对批次进行校正-----------------------
plot_cells(cds, color_cells_by="cluster", label_cell_groups=FALSE)
cds = preprocess_cds(cds, num_dim = 100, residual_model_formula_str = "~ plate")
# 校正后再降维
cds = reduce_dimension(cds)
# 再次检查批次效应
plot_cells(cds, color_cells_by="cluster", label_cell_groups=FALSE)

#细胞聚类分组（聚类成一类）-------------------------
cds <- cluster_cells(cds, resolution = 1e-6)
plot_cells(cds,color_cells_by = "cluster")
plot_cells(cds,color_cells_by = "partition",
           group_cells_by = "partition")

#UMAP图结合
cds.embed=cds@int_colData$reducedDims$UMAP
int.embed=Embeddings(seu_obj,reduction = "umap")
int.embed=int.embed[rownames(cds.embed),]
cds@int_colData$reducedDims$UMAP=int.embed

#生成轨迹树------------------------------
#聚类
cds=cluster_cells(cds,reduction_method = "UMAP", cluster_method = 'louvain')
cds=learn_graph(cds)     #构建轨迹

#轨迹学习Learn the trajectory graph
cds=learn_graph(cds,verbose = T,learn_graph_control = list(minimal_branch_len=80))     #修剪分支,越大分支越少
                
#保存
saveRDS(cds,file = "/work/home/kywgroup01/user/spc/work/monocle肝脏.RData")
cds=readRDS(file = "/work/home/kywgroup01/user/spc/work/monocle2.RData")
#画轨迹图
p=plot_cells(cds ,color_cells_by = "celltype",label_groups_by_cluster = F,
             label_leaves = F,label_branch_points = F)
print(p)   
#轨迹树（优化的轨迹图）
plot_cells(cds ,
           color_cells_by = "celltype",
           label_groups_by_cluster = F,
           label_leaves = F,
           label_branch_points = F,
           cell_size = 0.5,group_label_size = 4)
#自动生成起点
plot_cells(cds ,
           color_cells_by = "celltype",
           label_groups_by_cluster = F,
           label_leaves = T,
           label_branch_points = T,
           cell_size = 0.5,group_label_size = 4)
#拟时序
#手动设置起点
cds=order_cells(cds)
filename <- paste("/work/home/kywgroup01/user/spc/work/改数据之后的结果/轨迹分析/",celltype2[1], celltype2[2], celltype2[3], celltype2[4], celltype2[5],celltype2[6],'monocle.pdf',sep = "")

pdf(file=filename ,height = 8.8,width =12)
p=plot_cells(cds ,
           color_cells_by = "pseudotime",       #颜色=演进时间(拟时序)
           label_groups_by_cluster = F,
           label_leaves = F,
           label_branch_points = F,
           cell_size = 0.5,trajectory_graph_segment_size = 2)
print(p) 
dev.off()
#下游基因分析-----------------------------
#轨迹中不同路径基因表达差异
#基因按照轨迹变化
cds_gene=graph_test(cds ,neighbor_graph = "principal_graph",cores = 4)
#上面这句会出现bug下面是修改：
trace('calculateLW', edit = T, where = asNamespace("monocle3")) #在出现的文档中"Matrix::rBind"整体改为"rbind"(而不是只改rBind)
#保存
write.csv(cds_gene,file="/work/home/kywgroup01/user/spc/work/改数据之后的结果/轨迹分析/cds_gene肝细胞.csv")
cds_gene <- read.csv("/work/home/kywgroup01/user/spc/work/改数据之后的结果/轨迹分析/cds_gene肝细胞.csv", header = TRUE,  row.names = 1,   stringsAsFactors = FALSE)  

res_ids=row.names(subset(cds_gene,q_value<0.01))#选p值小的
gene_module_df=find_gene_modules(cds[res_ids,],resolution = c(10^seq(-6,-1)))  #基因模块分析
#保存
write.csv(gene_module_df,file = "/work/home/kywgroup01/user/spc/work/改数据之后的结果/轨迹分析/gene_module_df肝细胞.csv")

#cell_group_df有两行变量
cell_group_df=tibble::tibble(cell=row.names(colData(cds)),cell_group=colData(cds)$celltype)
agg_mat=aggregate_gene_expression(cds,gene_module_df,cell_group_df)#基因平均表达量
row.names(agg_mat)=stringi::stri_c("Module",row.names(agg_mat))
#monocle热图
pheatmap::pheatmap(agg_mat,scale = "column",clustering_method = "ward.D2")

#gene拟时序变化  (这些图代表谁么到时候看看)
genes_sig=cds_gene%>%top_n(n=4,morans_I)%>%pull(gene_short_name)%>%as.character()   #提取top4基因
#显示celltype
plot_genes_in_pseudotime(cds[genes_sig,],color_cells_by = "celltype",min_expr = 0.5,ncol = 2)
#显示拟时序
plot_genes_in_pseudotime(cds[genes_sig,],color_cells_by = "pseudotime",min_expr = 0.5,ncol = 2)
#将基因表达用UMAP显示
plot_cells(cds ,genes = genes_sig,show_trajectory_graph = F,label_cell_groups = F,label_leaves = F)

#显示基因轨迹
library(viridis)
markers2=c(   
  "Cyp2e1",
  "Cyp2c29",
  "Cyp2a5",
  "Cyp3a25"
)
plot_cells(cds,
           genes = markers2,
           label_cell_groups = F,
           show_trajectory_graph = T,
           cell_size = 1,trajectory_graph_color = "black",
           label_branch_points = F,
           label_roots = F,label_leaves = F)+
  scale_color_viridis(option = "inferno")

