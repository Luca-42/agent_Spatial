#KEGG分析，使用环境spc-go
#在KEGG分析之前，需要先在seurat环境里比对对照组与实验组，得到差异基因列表
.libPaths()
.libPaths("/work/home/kywgroup01/tools/miniconda/envs/spc-go/lib/R/library")

# 加载包
library(clusterProfiler)
library(org.Mm.eg.db)  # 小鼠数据使用
library(enrichplot)
library(ggplot2)
library(pathview)#生成通路级热图
library(topGO)

## 步骤1：准备差异基因列表 ---------------------------
# 各组之间的差异基因（包含基因名和log2FC）
i='Adult&APAP_24h'
#i='Adult&APAP_72h'
#i='APAP_24h&APAP_72h'
markers2= readRDS(paste0('/work/home/kywgroup01/user/spc/work/改数据之后的结果/富集分析/',i,'_marker.RData'))

# 3. KEGG 富集分析（基因id转化）-----------------
# #提取基因名
marker=rownames(markers2)
# 转化
gene_entrez <- bitr(marker,
fromType = "SYMBOL",
toType = "ENTREZID",
OrgDb = "org.Mm.eg.db")

#log2fc和ENTREZID整合
gene_entrez_log2fc = data.frame(ENTREZID=gene_entrez$ENTREZID,log2fc=markers2$avg_log2FC)
write.table(gene_entrez_log2fc,paste0('/work/home/kywgroup01/user/spc/work/改数据之后的结果/富集分析/KEGG/',i,'_entrez_log2fc.txt'),sep = "\t", row.names = FALSE,quote = FALSE)




#enrichKEGG
KEGG<- enrichKEGG(gene = gene_entrez$ENTREZID,   #基因列表(同GO)
organism = "mmu",  #物种
keyType = "kegg",  #指定的基因ID类型，默认为kegg
minGSSize = 1,
maxGSSize = 500,
pvalueCutoff = 0.01,
pAdjustMethod = "fdr",
qvalueCutoff = 0.01)

#保存与可视化---------------------
#保存为rdata
saveRDS(KEGG, file = paste0('/work/home/kywgroup01/user/spc/work/改数据之后的结果/富集分析/KEGG/',i,'.RData'))
# 3. 保存为 CSV 文件
kegg_result=readRDS(file = paste0('/work/home/kywgroup01/user/spc/work/改数据之后的结果/富集分析/KEGG/',i,'.RData'))
result_df <- as.data.frame(kegg_result)
write.csv(result_df, file = paste0('/work/home/kywgroup01/user/spc/work/改数据之后的结果/富集分析/KEGG/',i,'.csv'), row.names = TRUE)

# 3. 富集结果可视化
p1=dotplot(KEGG, showCategory = 15)  # 气泡图:cite[5]:cite[9]
#p2=barplot(KEGG, showCategory = 10)  # 柱状图

# 4.保存
pdf(file=paste0('/work/home/kywgroup01/user/spc/work/改数据之后的结果/富集分析/KEGG/',i,'.pdf'),height = 12,width = 8.8)
print(p1)
dev.off()


#通路图----------------------------------
# 4. 通路映射可视化（需基因表达量数据）
gene_fc <- c(2.1, -1.8, 3.0)           # 基因logFC向量
names(gene_fc) <- gene_entrez           # 命名向量
pathview(gene.data = markers2, 
         pathway.id = "mmu04512",       # 通路ID（如Cell Cycle）
         species = "mmu", 
         limit = list(gene = 2),        # 颜色标度范围
         low = "green", high = "red")   # 下调绿、上调红:cite[6]

#脚本绘制效果不好，使用网页绘制，首先转化为ko号:

library(clusterProfiler)
library(org.Hs.eg.db)  # 人类示例，小鼠用org.Mm.eg.db
web_table <- bitr(rownames(markers2), 
                fromType = "SYMBOL", 
                toType = c("ENTREZID", "ENSEMBL"), 
                OrgDb = org.Mm.eg.db)

web_table$gender <- c("F", "M")



