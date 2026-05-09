# 加载必要包
.libPaths("/work/home/kywgroup01/tools/miniconda/envs/r_spc/lib/R/library")
library(Seurat)
library(ggplot2)
library(patchwork) # 用于多图排版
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
liver.merge_CCA=readRDS(file = "/work/home/kywgroup01/user/spc/work/livermergeCCAljgfinal.RData")
liver.merge_CCA[['celltype']] = base::unname(celltype[liver.merge_CCA@meta.data$seurat_clusters])

### Part1: 定义肝癌标记基因集（小鼠同源基因）---------------------------------
# 核心肝癌标记（综合文献整理）
markers凋亡 <- c(
	"Puma", "Bad", "Bax", "Fas", "Fasl", "TnfR1", "Apaf1", "Cytochrome c",  #促凋亡基因
	"Bcl2", "BclxL",                                                        #抗凋亡基因
	"Caspase3", "Caspase8", "Caspase9",                                     #Caspase家族
	"p53", "Slug"                                                           #转录调控因子
)
markers_GSEA <- c("PTGS2","Cxcl1","Cxcl5","Ccl20","Myc")
markers_APAP_inflammation <- c(
  # ① 核心促炎细胞因子
  "Il1b", "Il6", "Tnf", "Il18", 
  # ② 趋化因子-受体轴（招募 Ly6C+ 单核/中性粒）
  "Cxcl1", "Cxcl2", "Cxcl10", "Ccl2", "Ccl3", "Ccl4", "Ccl5", 
  "Cxcr2", "Ccr2", 
  # ③ NF-κB 与炎症小体平台
  "Nfkb1", "Nlrp3", "Casp1", "Ikbkb", 
  # ④ 补体级联（APAP 早期即激活）
  "C3", "C3ar1", "C5ar1", 
  # ⑤ 损伤相关模式分子（DAMPs）与应急分泌
  "Saa1", "Saa3", "Lcn2", "Hmgb1", 
  # ⑥ 肝巨噬细胞极化/活化标志
  "Cd44", "Anxa5", "Spp1", "Lgals3", "Mmp9", "Angpt2", 
  # ⑦ 转录调控 & 上游感应
  "Stat3", "Irf3", "Trif", "Ticam1"
)
pro_inflammatory <- c("Tnf-α", "Il-1β", "Il-6", "Il-18", "Nlrp3", "Asc", "Caspase-1", "Gsdmd")
er_stress <- c("Perk", "Atf6", "Ire1", "Grp78", "Chop")
immune_reg <- c("Itgam", "Irf7", "Oas2", "Ifit1", "Isg15", "Rsad2")

markers坏死 <- c(
  "Ripk1", "Ripk3", "Mlkl",                         #程序性坏死
  "Nlrp3", "Asc", "Caspase-1", "Gsdmd", "Il-1β",    #焦亡通路
  "Fas", "Fadd", "Tradd", "Caspase-8"               #死亡受体通路
  )
markers增殖 <- c(
  # G1/S 转换
  "CyclinD1", "CyclinE1", "Cdk2", "Cdk4", "Myc",
  # S/G2 进展
  "CyclinA2", "CyclinB1", "Cdk1", "Pcna", "Mki67",
  # 复制机器
  "Mcm2", "Mcm3", "Mcm4", "Mcm5", "Rrm1", "Rrm2",
  # 有丝分裂机器
  "Aurka", "Aurkb", "Plk1", "Kif11", "Cenpa",
  # 生长信号 & 负调控
  "Il7", "Atf4", "Slfn3", "Cdkn1a", "Cdkn2a"
)
markers迁移 <- c(
  # 基质降解 & 细胞外基质重塑
  "Mmp2", "Mmp9", "Mmp14", "Timp1", "Timp2",
  # 细胞骨架重排 / 伪足形成
  "Rac1", "Cdc42", "Rhoa", "Wasf2", "Coro1c", "Pfn1", "Dstn",
  # 黏附 & 脱黏附
  "Itgb1", "Itga5", "Vcl", "Paxillin", "Tln1", "Cdh1", "Cdh2",
  # 趋化信号 & 趋化因子受体
  "Cxcr4", "Cxcr2", "Ccr2", "Ccr7", "Ccl21a", "Ccl2", "Ccl5",
  # 上皮-间质转化（EMT）核心
  "Snai1", "Snai2", "Twist1", "Zeb1", "Zeb2", "Vim", "Fn1",
  # 生长因子 / 酪氨酸激酶轴
  "Met", "Pdgfra", "Pdgfrb", "Fgfr1", "Egfr", "Vegfa"
)


### Part2: 基因存在性验证 -----------------------------------------------------
#选择
inflammation_markers = markers_GSEA


# 切换到RNA assay（确保使用原始表达数据）
DefaultAssay(liver.merge_CCA) <- "RNA"

# 检查基因是否存在于数据集中
existing_genes <- inflammation_markers[inflammation_markers %in% rownames(liver.merge_CCA)]
missing_genes <- setdiff(inflammation_markers, existing_genes)

# 自动处理基因名称问题
if(length(missing_genes) > 0){
  message("未检测到以下基因:")
  print(missing_genes)
  
  # 尝试大小写匹配
  corrected_genes <- sapply(missing_genes, function(g){
    rownames(liver.merge_CCA)[grep(paste0("^",g,"$"), 
                                   rownames(liver.merge_CCA), 
                                   ignore.case = TRUE)]
  })
  corrected_genes <- unlist(corrected_genes)
  
  if(length(corrected_genes) > 0){
    message("通过大小写校正找到以下基因:")
    print(corrected_genes)
    existing_genes <- unique(c(existing_genes, corrected_genes))
  }
}

### Part3: 特征打分 ------------------------------------------------------

  # 使用AddModuleScore计算
  liver.merge_CCA <- AddModuleScore(
    object = liver.merge_CCA,
    features = list(inflammation_signature = existing_genes),
    name = "inflammation_Score",
    ctrl = 100,
    assay = "RNA"  # 明确指定使用RNA assay
  )
  
  liver.merge_CCA$inflammation_Score_scaled <- liver.merge_CCA$inflammation_Score1


# 细胞类型特异性分析-------
  RidgePlot(liver.merge_CCA, 
            features = "inflammation_Score_scaled", 
            group.by = "celltype") +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))
  
  
#提取细胞
Sample.ls = c("Adult_1","Adult_2","APAP_24h_1","APAP_24h_3","APAP_72h_3","APAP_72h_5","APAP_72h_6")

#选取时期
seu_obj <- subset(x = liver.merge_CCA,sample==c("APAP_24h_1","APAP_24h_3"))

#选取细胞类型
#celltype2=c("Hepatocyte 1","Hepatocyte 2","Hepatocyte 4", "Hepatocyte 5") 
#seu_obj <- subset(x = seu_obj,subset = celltype %in% celltype2)

  p5=RidgePlot(seu_obj, 
            features = "inflammation_Score_scaled", 
            group.by = "celltype") +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))
  print(p5)
  
pdf(file=paste('/work/home/kywgroup01/user/spc/work/改数据之后的结果/评分/分时期评分/adult-增殖.pdf'),height = 6,width =8)
  print(p5)
dev.off()


#相关性-----------
print(existing_genes)
  FeatureScatter(liver.merge_CCA, 
                 feature1 = "inflammation_Score_scaled", 
                 feature2 = "Apaf1",
                 group.by = "celltype") +
    geom_smooth(method = "lm", color = "darkred")
