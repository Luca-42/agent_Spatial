# 加载包使用环境spc-go
library(clusterProfiler)
#library(org.Hs.eg.db)    # 人类数据使用
library(org.Mm.eg.db)  # 小鼠数据使用
library(enrichplot)
library(ggplot2)
library(topGO)
library(Rgraphviz)
library(ggraph)
library(GOplot)
library(openxlsx)
library(igraph)
library(graphlayouts)
library(stringr)
## 步骤1：准备差异基因列表 ---------------------------
# markers2 是差异分析结果（包含基因名和log2FC）
markers2= readRDS("/work/home/kywgroup01/user/spc/work/markers.RData")

# 提取显著差异基因（根据阈值筛选）
de_genes <- subset(markers2, p_val_adj < 0.05 & abs(avg_log2FC) > 0.7)

## 步骤3：GO富集分析 ---------------------------
de_genes <- subset(markers2, p_val_adj < 0.05 & abs(avg_log2FC) > 0.7)
degs.list=rownames(de_genes)
gene<-bitr(de_genes$gene,fromType = 'SYMBOL',toType = 'ENTREZID',OrgDb = 'org.Mm.eg.db') #基因名ID转换，把基因名转换成ENTREZID
GO<-enrichGO(#GO富集
  gene$ENTREZID,
  OrgDb = 'org.Mm.eg.db',
  keyType = "ENTREZID",
  ont = "ALL",
  pvalueCutoff = 0.05,
  pAdjustMethod = "BH",
  qvalueCutoff = 0.05,
  minGSSize = 10,
  maxGSSize = 500,
  readable = TRUE
) 
barplot(GO, split="ONTOLOGY")+facet_grid(ONTOLOGY~., scale="free") #GO聚类条形图，fig1
dotplot(GO, split="ONTOLOGY")+facet_grid(ONTOLOGY~., scale="free") #GO聚类气泡图,fig2

#GO富集和弦图，fig9
GOplotIn<-GO[1:10,c(2,3,10,12)] #我们先提取GO富集结果的前10行，和提取ID,Description,p.adjust,GeneID四列。
GOplotIn$geneID <-str_replace_all(GOplotIn$geneID,'/',',') #把GeneID列中的’/’替换成‘,’
names(GOplotIn)<-c('ID','Term','adj_pval','Genes')#修改列名，后面和弦图绘制的时候需要这样的格式，不然会报错
GOplotIn$Category = "BP"#因为我们提取的前10列为BP,所以再加一列分类信息
#构建基因表达矩阵
genedata<-data.frame(ID=de_genes$gene,logFC=de_genes$avg_log2FC)
circ<-GOplot::circle_dat(GOplotIn,genedata) #GOplot导入数据格式整理
# 检查基因是否存在于 circ$genes 中
genedata=toupper(genedata$ID)
chord<-chord_dat(data = circ,genes = genedata) #生成含有选定基因的数据框
GOChord( #GO富集和弦图，fig9
  data = chord,
  title = 'GOchord plot',
  space = 0,#GO Term间距
  limit = c(1,1),
  gene.order = 'logFC',
  gene.space = 0.25,
  gene.size = 5,
  lfc.col = c('red','white','blue'), #上下调基因颜色
  #ribbon.col = brewer.pal(length(GOplotIn$Term)),#GO Term colors
  process.label = 10 #GO Term字体大小
)

## 步骤4：KEGG富集分析 ---------------------------
setwd("/work/home/kywgroup01/user/spc/work/改数据之后的结果/富集分析")
# 读取基因-通路映射表
gene2pathway <- read.delim("mmu_pathway_gene.txt", header = FALSE, col.names = c("pathway", "gene"))
head(gene2pathway)
gene2pathway<- gene2pathway %>%mutate(pathway = gsub("path:", "", pathway),gene = gsub("mmu:", "", gene))
# 读取通路描述信息
pathway2name <- read.delim("mmu_pathway_list.txt", header = FALSE, col.names = c("pathway", "name"))
pathway2name$pathway <- gsub("path:", "", pathway2name$pathway)  # 清理通路ID格式
degs_entrez <- bitr(degs.list, fromType = "SYMBOL", toType = "ENTREZID", OrgDb = org.Mm.eg.db)$ENTREZID
KEGG <- enricher(
  gene          = degs_entrez,       # 输入基因列表（Entrez ID）
  universe      = NULL,            # 背景基因集（可选）
  pAdjustMethod = "fdr",           # 校正方法
  pvalueCutoff  = 0.05,            # 0.01-0.05
  qvalueCutoff  = 0.1,             # 0.05-0.2
  minGSSize     = 1,               # 最小通路基因数
  maxGSSize     = 500,             # 最大通路基因数
  TERM2GENE     = gene2pathway,    # 基因-通路映射表（列名需为 pathway, gene）
  TERM2NAME     = pathway2name     # 通路描述信息（列名需为 pathway, name）
)
# 查看结果
head(KEGG)
#条形图
barplot(KEGG, showCategory = 15, title = "KEGG Pathway Enrichment",font.size = 10)
#点图
dotplot(KEGG,showCategory = 15, color = "p.adjust",size = "GeneRatio")   # 点大小反映基因比例
#通路-基因网络图（Gene-Concept Network）
cnetplot(KEGG, 
         showCategory = 10,   # 显示前10个通路
         foldChange = NULL,   # 若无表达量变化数据可忽略
         circular = FALSE, 
         colorEdge = TRUE)
#通路关系图（Enrichment Map）
KEGG <- pairwise_termsim(KEGG)
emapplot(KEGG, 
         showCategory = 20,   # 显示前20个通路
         color = "p.adjust", 
         layout = "kk")       # 使用 Kamada-Kawai 布局算法
