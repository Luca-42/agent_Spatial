#KEGG分析，使用环境spc-go
#在KEGG分析之前，需要先在seurat环境里比对对照组与实验组，得到差异基因列表

# 加载包
library(clusterProfiler)
library(org.Mm.eg.db)  # 小鼠数据使用
library(enrichplot)
library(ggplot2)
#library(pathview)#生成通路级热图
library(topGO)


## 步骤1：准备差异基因列表 ---------------------------
# 各组之间的差异基因（包含基因名和log2FC）
markers2= readRDS("/work/home/kywgroup01/user/spc/work/改数据之后的结果/富集分析/Adult&APAP_24h_marker.RData")
#markers2= readRDS("/work/home/kywgroup01/user/spc/work/改数据之后的结果/富集分析/Adult&APAP_72h_marker.RData")
#markers2= readRDS("/work/home/kywgroup01/user/spc/work/改数据之后的结果/富集分析/APAP_24h&APAP_72h_marker.RData")

#基因名字转化为基因ID

# 3. KEGG 富集分析（基因id转化）
# #提取基因名
marker=rownames(markers2)

# 转化
gene_entrez <- bitr(marker, 
                    fromType = "SYMBOL", 
                    toType = "ENTREZID", 
                    OrgDb = "org.Mm.eg.db")

KEGG<- enrichKEGG(gene = gene_entrez$ENTREZID,   #基因列表(同GO) 
                  organism = "mmu",  #物种
                  keyType = "kegg",  #指定的基因ID类型，默认为kegg
                  minGSSize = 1, 
                  maxGSSize = 500,
                  pvalueCutoff = 0.01,  
                  pAdjustMethod = "fdr",
                  qvalueCutoff = 0.01)
write.csv(KEGG, file = paste0('/work/home/kywgroup01/user/spc/work/改数据之后的结果/富集分析/KEGG/',i,'.csv') ) # 推荐不保存行名 row.names = FALSE

# 3. 富集结果可视化
p1=dotplot(KEGG, showCategory = 15)  # 气泡图:cite[5]:cite[9]
p2=barplot(KEGG, showCategory = 10)  # 柱状图

pdf(file=paste0('/work/home/kywgroup01/user/spc/work/改数据之后的结果/富集分析/KEGG/',i,'.pdf'),height = 12,width = 8.8)
print(p1)
dev.off()

# 4. 通路映射可视化（需基因表达量数据）
gene_fc <- c(2.1, -1.8, 3.0)           # 基因logFC向量
names(gene_fc) <- gene_entrez           # 命名向量
pathview(gene.data = gene_fc, 
         pathway.id = "hsa04110",       # 通路ID（如Cell Cycle）
         species = "hsa", 
         limit = list(gene = 2),        # 颜色标度范围
         low = "green", high = "red")   # 下调绿、上调红:cite[6]
