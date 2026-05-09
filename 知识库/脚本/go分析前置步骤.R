# go前置步骤，使用环境r_spc
# 用来查找对照组与实验组的差异基因
# 包与数据--------------------------
library(Seurat)#v4版本
library(ggplot2)
library(patchwork)
library(dplyr)
library(Matrix)
library(sctransform)
library(plyr)
library(gridExtra)
library(magrittr)
library(tidyr)
library(OpenImageR)
library(grid)
library(stringr)
library(future)
set.seed(123)

liver.merge_CCA=readRDS('/work/home/kywgroup01/user/spc/work/livermergeCCAljgfinal.RData')
colnames(liver.merge_CCA@meta.data)

#对比-------------------------
table(liver.merge_CCA@meta.data$stage)    #(stage/sample)

#选取两个stage/sample 
#   Adult APAP_24h APAP_72h 
a="Adult"
b="APAP_72h"
#marker
markers <- FindMarkers(
  object = liver.merge_CCA,
  ident.1 = a,          # 对比组1
  ident.2 = b,          # 对比组2
  group.by = 'stage',   # 指定stage
  slot = "data",          # 使用标准化后的数据（默认是"data"）
  min.pct = 0.25,         # 基因在至少25%的细胞中表达
  logfc.threshold = 0.25, # 对数倍变化阈值
  only.pos = FALSE        # 保留上调+下调的基因
)#筛选p值太低的


#保存-------------------------
filename <- paste("/work/home/kywgroup01/user/spc/work/改数据之后的结果/富集分析/",a,"&",b,"_marker",".RData",sep = "")
filename
saveRDS(markers,file =filename)
