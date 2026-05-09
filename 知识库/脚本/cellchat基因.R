#加载数据和包-------------
#1使用环境spc-cellchat
library(CellChat)
library(Seurat)  # 如果使用 Seurat 对象
library(NMF)
library(igraph)
library(RColorBrewer)
liver.merge_CCA=readRDS(file = "/work/home/kywgroup01/user/spc/work/livermergeCCAljgfinal.RData")
#注释，之前完成可忽略--------------------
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
#预处理-------------------------
A='APAP_72h_3'
liver.sub=subset(liver.merge_CCA,sample==A)
data.input <- GetAssayData(liver.sub, assay = "RNA", slot = "data")  # 归一化后的数据
data.meta =liver.sub@meta.data[,c("celltype","sample")]#教程里是c("seurat_annotation","stim")
#创建cellchat对象-----------
stim.cellchat <- createCellChat(object = data.input)
stim.cellchat <- addMeta(stim.cellchat,meta =data.meta)
stim.cellchat <- setIdent(stim.cellchat,ident.use = "celltype")
levels(stim.cellchat@idents)
groupSize=as.numeric(table(stim.cellchat@idents))
#预处理---------------------
#加载数据库
stim.cellchat@DB <- CellChatDB.mouse  # 或 CellChatDB.mouse
showDatabaseCategory(CellChatDB.mouse)
dplyr::glimpse(CellChatDB.mouse$interaction)#从结果来看好像大写挺多
#标准预处理#别搞多线程之类的
stim.cellchat <- subsetData(stim.cellchat,features = NULL)

#识别配受体对-----------------
stim.cellchat=identifyOverExpressedGenes(stim.cellchat)
stim.cellchat=identifyOverExpressedInteractions(stim.cellchat)
stim.cellchat=projectData(stim.cellchat,PPI.mouse)

#通信网络---------------
stim.cellchat <- computeCommunProb(stim.cellchat, raw.use = F,)#t、f都可以尝试
#stim.cellchat@net$prob[1:5, 1:5, 1:10]  # 这句没啥用
stim.cellchat <- filterCommunication(stim.cellchat,min.cells = 10)#过滤
stim.cellchat <- computeCommunProbPathway(stim.cellchat)
stim.cellchat <- aggregateNet(stim.cellchat)
stim.cellchat <- netAnalysis_computeCentrality(stim.cellchat,slot.name = "netP")
#查看保存数据----------------------
group1.net=subsetCommunication(stim.cellchat)
#write.csv(group1.net,file = "/work/home/kywgroup01/user/spc/work/改数据之后的结果/cellchat/group1.csv")
#saveRDS(stim.cellchat,file = "/work/home/kywgroup01/user/spc/work/cellchat_stim.RData")
#stim.cellchat=readRDS(file = "/work/home/kywgroup01/user/spc/work/cellchat_stim.RData")
#可视化-------------------
#环形图
par(mfrow=c(1,2),mar=c(2,2,3,2))
netVisual_circle(stim.cellchat@net$count,
                 vertex.weight = groupSize,
                 weight.scale = T,
                 label.edge = F,
                 title.name = "Number of interactions"
)
netVisual_circle(stim.cellchat@net$weight,
                 vertex.weight = groupSize,
                 weight.scale = T,
                 label.edge = F,
                 title.name = "Interaction  weights"
)
#每个亚群的信号传递
mat= stim.cellchat@net$weight
par(mfrow=c(3,4),mar=c(1,1,1,1))#修改c(3,4)可以改变展示的图片数，或者直接把循环拆开
for (i in 1:nrow(mat)){
  mat2=matrix(0,nrow = nrow(mat),ncol = ncol(mat),dimnames = dimnames(mat))
  mat2[i, ]=mat[i, ]
  netVisual_circle(mat2,
                   vertex.weight = groupSize,
                   arrow.width = 0.2,
                   arrow.size = 0.1,
                   edge.weight.max = max(mat),
                   title.name = rownames(mat)[i])
}
dev.off()

#成绩图，用于展示两大类细胞的互作
tim.cellchat@netP$pathways   
all_pathways=stim.cellchat@netP$pathways                #查看通路
length(stim.cellchat@netP$pathways)  # 显示有多少条通路被识别
#pathway.show=group1.net$pathway_name

# 筛选相关通路
apoptosis_pathways <- grep("apoptosis|death|FAS|TNF|TRAIL", all_pathways, value = TRUE, ignore.case = TRUE)
print(apoptosis_pathways)

#指定通路，很重要：-----------------
#通路功能：https://chat.deepseek.com/a/chat/s/dd8314d6-bb2d-4692-9f6e-8f859f6087ae
pathway.show="HGF" #选择一些和验证有关和缺氧有关的通路

levels(stim.cellchat@idents)     #根据这里的顺序选择序号，不要根据上面注释的顺序
#vertex.receiver=seq(8.12)
vertex.receiver=c(3,4,5,6,7)           #可以选择显示哪两类细胞,括号里选择的会在左边，剩下的右边。
netVisual_aggregate(stim.cellchat,
                    signaling = pathway.show,
                    vertex.receiver = vertex.receiver,
                    layout = "hierarchy")
#热图
netVisual_heatmap(stim.cellchat, signaling =pathway.show,color.heatmap = "Reds")

#通路贡献
netAnalysis_contribution(stim.cellchat,signaling =pathway.show)
#单个受配体
pairLR.CCL= extractEnrichedLR(stim.cellchat,signaling = pathway.show,geneLR.return =F )
#提取对这个通路贡献最大的配受体来展示
LR.show=pairLR.CCL[1, ]
netVisual_individual(stim.cellchat,signaling = pathway.show,pairLR.use = LR.show,layout = "circle")
#netVisual_individual(stim.cellchat,signaling = pathway.show,pairLR.use = LR.show,layout = "spatial")

levels(stim.cellchat@idents)     #看所有细胞类型
netVisual_bubble(stim.cellchat,
                 sources.use = "Immune&Progenitor cell",      #选一种细胞类型
                 remove.isolate = F,
                 angle.x = 45,#文字倾斜
                 font.size = 14)
#指定互作细胞与通路
stim.cellchat@netP$pathways                #查看通路
p= netVisual_bubble(stim.cellchat,             
                    sources.use = c(1,2,5,6),      #选一种细胞类型
                    targets.use = c(3,4,7,8,9),
                    remove.isolate = F,
                    signaling = c("FN1","COLLAGEN"),        #选定通路
                    angle.x = 45,#文字倾斜
                    font.size = 14)
print(p)


#细胞贡献
plotGeneExpression(stim.cellchat, signaling = pathway.show)   #小提琴图
colors=brewer.pal(8,"Oranges")
plotGeneExpression(stim.cellchat, signaling = pathway.show,type = "dot",color.use = colors)    #气泡图

#细胞扮演的角色  发送接收才是最重要的
#sander发送者,receiver接收者,mediator调节者,influencer影响者
stim.cellchat=netAnalysis_computeCentrality(stim.cellchat,slot.name = "netP")
netAnalysis_signalingRole_network(stim.cellchat,signaling = pathway.show,
                                  width = 15,height=6,font.size = 10)
#2D空间可视化
levels(stim.cellchat@idents)
length(stim.cellchat)                 
#由于comparison参数要有两个以上数据集才能正常运行，这里只有一个，应该是前面没有安装标准步骤分割数据导致的
netAnalysis_signalingRole_scatter(stim.cellchat)
netAnalysis_signalingRole_scatter(stim.cellchat,signaling = c("FN1","COLLAGEN"))

#对某些类群最大贡献的信号
netAnalysis_signalingRole_heatmap(stim.cellchat,pattern = "outgoing")
netAnalysis_signalingRole_heatmap(stim.cellchat,pattern = "incoming")
netAnalysis_signalingRole_heatmap(stim.cellchat,signaling = c("FN1","SPP1"),pattern = "outgoing")   #选择特定通路
netAnalysis_signalingRole_heatmap(stim.cellchat,signaling = c("FN1","SPP1"),pattern = "incoming")   #选择特定通路
dev.off()

#NMF聚类
library(NMF)
library(ggalluvial)
selectK(stim.cellchat,pattern = "outgoing")
nPatterns=3  #选择曲线中第一个下降的点
stim.cellchat=identifyCommunicationPatterns(stim.cellchat,pattern = "outgoing",k=nPatterns ,
                                            width=5,height=9,font.size = 6)
dev.off()
netAnalysis_river(stim.cellchat,pattern = "outgoing") #聚类pattern图
netAnalysis_dot(stim.cellchat,pattern = "outgoing") #气泡图

saveRDS(stim.cellchat,file = "/work/home/kywgroup01/user/spc/work/cellchat_stim.RData")

#实验组与对照组（重点是那个保守与特异性细胞通路）
#https://www.bilibili.com/video/BV1Yz4216787/?spm_id_from=333.788.videopod.episodes&vd_source=14117c9a384819e837410db66591bddc&p=20

#指定基因，可能没有----------------------------------------
# 首先查看这些基因是否在CellChat数据库的通路中
all_pathways <- stim.cellchat@netP$pathways
cyp_related_pathways <- grep("CYP|cyp|drug|metaboli|xenobiotic", all_pathways, value = TRUE, ignore.case = TRUE)
print(cyp_related_pathways)

# 如果没有直接相关的通路，我们可以查看这些基因参与的配体-受体对
# 提取包含这些基因的配体-受体对
cyp_genes <- c("Cyp2e1", "Cyp2c29", "Cyp2c53.ps")
lr_pairs <- subsetCommunication(stim.cellchat)
cyp_lr_pairs <- lr_pairs[lr_pairs$ligand %in% cyp_genes | lr_pairs$receptor %in% cyp_genes, ]
# 可视化这些基因的表达模式
# 小提琴图
plotGeneExpression(stim.cellchat, features = cyp_genes)

# 气泡图
plotGeneExpression(stim.cellchat, features = cyp_genes, type = "dot", 
                   color.use = brewer.pal(8, "Oranges"))

# 如果这些基因参与了特定的配体-受体对，我们可以可视化这些相互作用
if(nrow(cyp_lr_pairs) > 0) {
  # 提取相关通路
  cyp_pathways <- unique(cyp_lr_pairs$pathway_name)
  
  # 可视化每个通路
  for(pathway in cyp_pathways) {
    print(pathway)
    
    # 层次图
    netVisual_aggregate(stim.cellchat, signaling = pathway,
                        layout = "hierarchy", vertex.receiver = c(1,2))
    
    # 热图
    netVisual_heatmap(stim.cellchat, signaling = pathway, 
                      color.heatmap = "Reds", title = pathway)
    
    # 通路贡献分析
    netAnalysis_contribution(stim.cellchat, signaling = pathway)
    
    # 提取并可视化最重要的配体-受体对
    pairLR <- extractEnrichedLR(stim.cellchat, signaling = pathway, geneLR.return = FALSE)
    if(nrow(pairLR) > 0) {
      LR.show <- pairLR[1, ] # 取最重要的一个对
      netVisual_individual(stim.cellchat, signaling = pathway, 
                           pairLR.use = LR.show, layout = "circle")
    }
  }
} else {
  message("没有找到Cyp基因参与的配体-受体对")
}

# 如果没有直接参与配体-受体对，我们可以分析这些基因表达细胞与其他细胞的通信
# 找出高表达Cyp基因的细胞
cyp_expressing_cells <- WhichCells(stim.cellchat, expression = Cyp2e1 > 0 | Cyp2c29 > 0 | Cyp2c53.ps > 0)
cyp_celltypes <- unique(stim.cellchat@idents[cyp_expressing_cells])

# 可视化这些细胞与其他细胞的通信
if(length(cyp_celltypes) > 0) {
  # 气泡图展示这些细胞的输出信号
  netVisual_bubble(stim.cellchat, 
                   sources.use = cyp_celltypes,
                   remove.isolate = FALSE,
                   angle.x = 45,
                   font.size = 14,
                   title = "Cyp-expressing cells outgoing signals")
  
  # 气泡图展示这些细胞的输入信号
  netVisual_bubble(stim.cellchat, 
                   targets.use = cyp_celltypes,
                   remove.isolate = FALSE,
                   angle.x = 45,
                   font.size = 14,
                   title = "Cyp-expressing cells incoming signals")
}
#对照组---------------------------
A='Adult_1'
liver.sub=subset(liver.merge_CCA,sample==A)
data.input <- GetAssayData(liver.sub, assay = "RNA", slot = "data")  # 归一化后的数据
data.meta =liver.sub@meta.data[,c("celltype","sample")]
ctrl.cellchat <- createCellChat(object = data.input)
ctrl.cellchat <- addMeta(ctrl.cellchat,meta =data.meta)
ctrl.cellchat <- setIdent(ctrl.cellchat,ident.use = "celltype")
levels(ctrl.cellchat@idents)
groupSize=as.numeric(table(ctrl.cellchat@idents))
ctrl.cellchat@DB <- CellChatDB.mouse  # 或 CellChatDB.mouse
ctrl.cellchat <- subsetData(ctrl.cellchat,features = NULL)
ctrl.cellchat=identifyOverExpressedGenes(ctrl.cellchat)
ctrl.cellchat=identifyOverExpressedInteractions(ctrl.cellchat)
ctrl.cellchat=projectData(ctrl.cellchat,PPI.mouse)
ctrl.cellchat <- computeCommunProb(ctrl.cellchat, raw.use = F,)#t、f都可以尝试
ctrl.cellchat <- filterCommunication(ctrl.cellchat,min.cells = 10)#过滤
ctrl.cellchat <- computeCommunProbPathway(ctrl.cellchat)
ctrl.cellchat <- aggregateNet(ctrl.cellchat)
ctrl.cellchat <- netAnalysis_computeCentrality(ctrl.cellchat,slot.name = "netP")
saveRDS(ctrl.cellchat,file = "/work/home/kywgroup01/user/spc/work/cellchat_ctrl.RData")

#整合两组----------------
stim.cellchat=readRDS("/work/home/kywgroup01/user/spc/work/cellchat_stim.RData")
ctrl.cellchat=readRDS("/work/home/kywgroup01/user/spc/work/cellchat_ctrl.RData")
object.list=list(CTRL=ctrl.cellchat,STIM=stim.cellchat)
cellchat=mergeCellChat(object.list,add.names = names(object.list))
#对比图----------------------------
#对比数量与强度
gg1= compareInteractions(cellchat,show.legend = F,group = c(1,2))
gg2= compareInteractions(cellchat,show.legend = F,group = c(1,2),measure = "weight")
gg1+gg2
dev.off()

#特异性与保守信号通路(重要，学习一下什么意思)
gg1=rankNet(cellchat,mode = "comparison",stacked = T,do.stat = T)
gg2=rankNet(cellchat,mode = "comparison",stacked = F,do.stat = T)
gg1+gg2
dev.off()

#热图
diff.count=cellchat@net$STIM$count-cellchat@net$CTRL$count
write.csv(diff.count,"/work/home/kywgroup01/user/spc/work/改数据之后的结果/cellchat/diffcount.csv",quote = F,)
#write.csv(cellchat@net$STIM$count,"/work/home/kywgroup01/user/spc/work/改数据之后的结果/cellchat/STIMcount.csv",quote = F)
#write.csv(cellchat@net$CTRL$count,"/work/home/kywgroup01/user/spc/work/改数据之后的结果/cellchat/CTRLcount.csv",quote = F)
diff.count=read.csv(file = "/work/home/kywgroup01/user/spc/work/改数据之后的结果/cellchat/diffcount.csv",row.names = 1)
#要启动2.18.0版本的ComplexHeatmap
library(ComplexHeatmap, lib.loc = "/work/home/kywgroup01/tools/miniconda/envs/spc-cellchat/lib/R/library")
pheatmap(diff.count,
         treeheight_row = "0",treeheight_col = "0",
         cluster_rows = T,cluster_cols = T)




