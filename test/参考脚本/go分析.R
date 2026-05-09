# 加载包使用环境spc-go
#不用这个了，用《富集分析》脚本
.libPaths("/work/home/kywgroup01/tools/miniconda/envs/spc-go/lib/R/library" )
library(clusterProfiler)
#library(org.Hs.eg.db)    # 人类数据使用
library(org.Mm.eg.db)  # 小鼠数据使用
library(enrichplot)
library(ggplot2)
library(topGO)
library(Rgraphviz)
#library(ggraph)


#在go之前，需要先在seurat环境里比对对照组与实验组，得到差异基因列表
## 步骤1：准备差异基因列表 ---------------------------
# 选择：
#markers2= readRDS("/work/home/kywgroup01/user/spc/work/markers.RData")
markers2= readRDS("/work/home/kywgroup01/user/spc/work/改数据之后的结果/富集分析/Adult&APAP_24h_marker.RData")
#markers2= readRDS("/work/home/kywgroup01/user/spc/work/改数据之后的结果/富集分析/Adult&APAP_72h_marker.RData")
markers2= readRDS("/work/home/kywgroup01/user/spc/work/改数据之后的结果/富集分析/APAP_24h&APAP_72h_marker.RData")

# 提取显著差异基因（根据阈值筛选）
de_genes <- subset(markers2, p_val_adj < 0.05 & abs(avg_log2FC) > 0.7)   #严格
de_genes <- subset(markers2, p_val_adj < 0.1 & abs(avg_log2FC) > 0.25)   #宽松
#gene_list <- de_genes$avg_log2FC
#names(gene_list) <- rownames(de_genes)

## 步骤3：GO富集分析 ---------------------------
#de_genes <- subset(markers2, p_val_adj < 0.05 & abs(avg_log2FC) > 0.7)
degs.list=rownames(de_genes)
#生物学功能
erich.go.MF = enrichGO(gene =degs.list,
                       OrgDb = org.Mm.eg.db,
                       keyType = "SYMBOL",
                       ont = "MF",
                       pvalueCutoff = 0.05,
                       qvalueCutoff = 0.05)
#生物学过程
erich.go.BP = enrichGO(gene =degs.list,
                       OrgDb = org.Mm.eg.db,
                       keyType = "SYMBOL",
                       ont = "BP",
                       pvalueCutoff = 0.05,
                       qvalueCutoff = 0.05)
#细胞亚定位
erich.go.CC = enrichGO(gene =degs.list,
                       OrgDb = org.Mm.eg.db,
                       keyType = "SYMBOL",
                       ont = "CC",
                       pvalueCutoff = 0.05,
                       qvalueCutoff = 0.05)

## 步骤4：保存结果 ---------------------------
# 写入CSV文件
write.csv(as.data.frame(go_results), 
          file = "/work/home/kywgroup01/user/spc/work/改数据之后的结果/富集分析/GO_enrichment_results.csv", 
          row.names = FALSE)

## 步骤5：可视化 ---------------------------
setwd("/work/home/kywgroup01/user/spc/work/改数据之后的结果/富集分析")
# 1. 点图（按富集因子排序）
pdf("/work/home/kywgroup01/user/spc/work/改数据之后的结果/富集分析/GO_DotPlot2.pdf", width = 6, height = 12)
p1=dotplot(erich.go.MF, showCategory = 10, 
        title = "GO MF",
        font.size = 8) +
  theme(axis.text.y = element_text(size = 8))
p2=dotplot(erich.go.BP, showCategory = 10, 
        title = "GO BP",
        font.size = 8) +
  theme(axis.text.y = element_text(size = 8))
p3=dotplot(erich.go.CC, showCategory = 10, 
        title = "GO CC",
        font.size = 8) +
  theme(axis.text.y = element_text(size = 8))
plot = p1 / p2/ p3
print(plot)
dev.off()

# 2. 网络图（展示基因与通路的关联）
pdf("/work/home/kywgroup01/user/spc/work/改数据之后的结果/富集分析/GO_Network.pdf", width = 12, height = 10)
emapplot(pairwise_termsim(erich.go.BP), 
         showCategory = 15, 
         layout = "kk") +
  ggtitle("GO Enrichment Network")
dev.off()

# 3. 富集结果条形图（自定义）
pdf("/work/home/kywgroup01/user/spc/work/改数据之后的结果/富集分析/GO_BarPlot.pdf", width = 10, height = 6)
ggplot(as.data.frame(erich.go.BP)[1:20, ], 
       aes(x = reorder(Description, Count), y = Count, fill = -log10(pvalue))) +
  geom_bar(stat = "identity") +
  coord_flip() +
  labs(x = "GO Terms", y = "Gene Count", 
       title = "Top 20 Enriched GO Terms") +
  scale_fill_gradient(low = "blue", high = "red") +
  theme_minimal()
dev.off()


#点亮一些基因（可以选择细胞类型与时期）----------------------------
#

liver.merge_CCA=readRDS(file = "/work/home/kywgroup01/user/spc/work/livermergeCCAljgfinal.RData")
markers3 <-  c(
  "Cyp2e1","Cyp2f2"
)
plot1=DotPlot(object = liver.merge_CCA,features = rev(markers3),group.by = "stage",assay = "RNA")+RotatedAxis()+
    guides(size = guide_legend("Fraction of cells in group"),color= guide_legend("Nomalized expression in group"))+
    scale_color_gradientn(colours = c('white','#98FB98','#20B2AA','#336699'))
print(plot1)

##有向无环图-------------------------------------
pdf("有向无环图.pdf", width=14, height=10, pointsize=6)
plot3=plotGOgraph(erich.go.BP,  #输出enrichGO或gseGO的有向无环图(与输入的对象对应)
            firstSigNodes = 10,  #显著性节点的个数,默认10个
            sigForAll = T,  #是否在所有节点展示score/p-value
            useFullNames = T,  #是否使用全称
)
print(plot3)
dev.off()


#提取特定条目对应的基因列表----------------------
# 加载必要包
library(clusterProfiler)
library(tidyverse)
go_enrich=erich.go.CC



# ===================== 函数定义 =====================
get_genes_per_term <- function(enrich_result, 
                               gene_id_sep = "/", 
                               max_terms = 50) {
  #' 获取富集分析中每个条目对应的基因列表
  #'
  #' @param enrich_result GO富集结果(enrichResult对象)
  #' @param gene_id_sep 基因分隔符(默认"/")
  #' @param max_terms 最大显示条目数(默认50)
  #'
  #' @return 包含每个条目对应基因列表的数据框
  
  # 检查输入类型
  if (!inherits(enrich_result, "enrichResult")) {
    stop("输入必须是enrichResult对象")
  }
  
  # 将enrichResult转换为数据框
  df <- as.data.frame(enrich_result)
  
  # 验证必要列是否存在
  required_cols <- c("ID", "Description", "geneID")
  if (!all(required_cols %in% colnames(df))) {
    stop(paste("缺少必要列:", 
               paste(setdiff(required_cols, colnames(df)), collapse = ", ")))
  }
  
  # 限制条目数量
  if (nrow(df) > max_terms) {
    message("注意: 结果包含", nrow(df), "个条目，仅显示前", max_terms, "个")
    df <- head(df, max_terms)
  }
  
  # 创建每个条目对应基因列表的数据框
  result_df <- df %>%
    dplyr::select(ID, Description, geneID) %>%
    dplyr::mutate(Genes = strsplit(as.character(geneID), split = gene_id_sep)) %>%
    dplyr::select(-geneID) %>%
    tidyr::unnest(Genes) %>%
    dplyr::group_by(ID, Description) %>%
    dplyr::summarise(
      Gene_List = list(Genes), 
      Gene_Count = dplyr::n(),
      Genes = paste(Genes, collapse = ", "),
      .groups = "drop"
    )
  
  return(result_df)
}

# ===================== 使用示例 =====================

# 示例：使用clusterProfiler的enrichResult对象
# 假设你有一个名为go_enrich的enrichResult对象
# 获取所有条目对应的基因列表
all_terms_genes <- get_genes_per_term(
  enrich_result = go_enrich  # 替换为实际的enrichResult对象
)

# 打印结果
if (nrow(all_terms_genes) > 0) {
  cat("=== 富集条目及对应基因 ===\n")
  
  # 按条目打印详细基因列表
  for (i in 1:nrow(all_terms_genes)) {
    term <- all_terms_genes[i, ]
    cat("\n[", i, "/", nrow(all_terms_genes), "] ", 
        term$Description, " (", term$ID, ")\n", sep = "")
    cat("基因数量:", term$Gene_Count, "\n")
    cat("基因列表:", term$Genes, "\n")
  }
  
  # 创建汇总表格
  cat("\n=== 条目基因汇总表 ===\n")
  print(all_terms_genes %>% dplyr::select(ID, Description, Gene_Count, Genes))
  
  # 可选：保存结果到CSV
  write.csv(all_terms_genes %>% dplyr::select(ID, Description, Gene_Count, Genes),
            "all_terms_genes.csv", row.names = FALSE)
  
  # ===================== 可视化 =====================
  
  # 1. 基因数量条形图
  p_count <- ggplot(all_terms_genes, 
                    aes(x = reorder(Description, Gene_Count), 
                        y = Gene_Count)) +
    geom_bar(stat = "identity", fill = "steelblue") +
    labs(title = "每个GO条目的基因数量",
         x = "GO条目", y = "基因数量") +
    coord_flip() +  # 水平条形图更易阅读
    theme_minimal() +
    theme(axis.text.y = element_text(size = 8))
  
  print(p_count)
  
  # 2. 基因-条目关系热图（仅当条目数量适中时）
  if (nrow(all_terms_genes) <= 20) {
    # 提取所有唯一基因
    all_genes <- unique(unlist(all_terms_genes$Gene_List))
    
    # 创建基因-条目关系矩阵
    gene_term_matrix <- matrix(0, 
                              nrow = length(all_genes), 
                              ncol = nrow(all_terms_genes),
                              dimnames = list(all_genes, all_terms_genes$Description))
    
    for (i in 1:nrow(all_terms_genes)) {
      term_genes <- all_terms_genes$Gene_List[[i]]
      gene_term_matrix[term_genes, i] <- 1
    }
    
    # 转换为长格式用于ggplot2
    gene_term_long <- as.data.frame(gene_term_matrix) %>%
      tibble::rownames_to_column("Gene") %>%
      tidyr::pivot_longer(cols = -Gene, names_to = "Term", values_to = "Present")
    
    # 创建热图
    p_heatmap <- ggplot(gene_term_long, 
                        aes(x = Gene, y = Term, fill = factor(Present))) +
      geom_tile(color = "white") +
      scale_fill_manual(values = c("0" = "white", "1" = "steelblue"), 
                        guide = "none") +
      labs(title = "Gene-Term Association",
           x = "Genes", y = "GO Terms") +
      theme_minimal() +
      theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 8),
            axis.text.y = element_text(size = 8))
    
    print(p_heatmap)
  } else {
    message("条目数量超过20，跳过热图生成（可调整max_terms参数）")
  }
  
} else {
  message("未找到任何富集条目")
}
