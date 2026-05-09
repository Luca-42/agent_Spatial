#公开数据转化为seurat数据，使用环境spc-readdata2
.libPaths()
setwd()
library(Seurat)

#读取rds和rdata--------------------------------
GSE223560=readRDS("/work/home/kywgroup01/user/spc/data/opendata/GSE223560_seurat_object.rds")
GSE223558=readRDS("/work/home/kywgroup01/user/spc/data/opendata/all_lineages.rds")
class(GSE223560)
GSE223560
#1、读取数据CellClusterType.txt.gz的类型(成功)-----------------------------------
#读取GEO数据
#教程：http://www.bio-info-trainee.com/9645.html
library(Seurat)
library(stringr)
library(R.utils)
#读取
locl="GSE115469"
setwd(paste0("/work/home/kywgroup01/user/spc/data/opendata/",locl))
ct=data.table::fread(paste0(locl,'_Data.csv.gz'),data.table = F) 
phe=data.table::fread(paste0(locl,'_CellClusterType.txt.gz'),data.table = F) 
#改格式，第一行作列名
ct[1:4,1:4]
rownames(ct)=ct$V1
ct=ct[,-1]
rownames(phe)=phe$CellName
phe=phe[,-1]
#创建
sce.all=CreateSeuratObject(counts = ct,meta.data = phe)
class(sce.all)       # 查看对象类型
slotNames(sce.all)   # 查看 S4 对象的 slots
names(sce.all)       # 查看可用的 assay 名称
as.data.frame(sce.all@assays[["RNA"]]@counts[1:10, 1:2])
head(sce.all@meta.data, 10)
table(sce.all$orig.ident)

#保存
saveRDS(object = sce.all,file = paste0(locl,".RData"))



# 1. read 10x标准文件夹(成功)------------------------------
library(Seurat)
library(SeuratDisk)
#data.dir所指的文件夹内的文件必须是标准的10X格式，不能有其他前缀。
# 正确例子：features.tsv.gz | barcodes.tsv.gz | matrix.mtx.gz 

seurat_data=Read10X(data.dir = "/work/home/kywgroup01/user/spc/data/opendata/GSE223561_RAW_apap01")
seurat_obj<- CreateSeuratObject(counts = seurat_data,
                                project = "GSE223561_RAW",    #样本名字
                                min.features=200,
                                min.cell=3
                                )

# 2. 直接读取 h5 文件（失败）----------------------------------
library(Seurat)
library(hdf5r)
seurat_data <- Read10X_h5("/work/home/kywgroup01/user/spc/data/72_raw_feature_bc_matrix.h5")
seurat_obj<- CreateSeuratObject(counts = seurat_data,
                                project = "72_raw_feature_bc",    #样本名字
                                min.features=200,
                                min.cell=3
)

# 3.读取csv.gz格式文件-------------------------------
library(Seurat)
seurat_data=read.csv(gzfile(" csv.gz"),row.names = 1)  #row.names =可能需要根据数据调整，但一般不用管。
seurat_obj<- CreateSeuratObject(counts = seurat_data,
                                project = "name1",    #样本名字
                                min.features=200,
                                min.cell=3
)

# 3.读取csv格式文件-------------------------------
library(Seurat)
seurat_data=read.csv(file = " csv",row.names = 1)  
seurat_obj<- CreateSeuratObject(counts = seurat_data,
                                project = "name1",    #样本名字
                                min.features=200,
                                min.cell=3
)




# 3.读取txt格式文件-------------------------------
library(Seurat)
seurat_data=fread(file = " txt",data.table = F)  
#获取行名
rownames(seurat_data)=seurat_data[,1]
seurat_data=seurat_data[,-1]
seurat_obj<- CreateSeuratObject(counts = seurat_data,
                                project = "name1",    #样本名字
                                min.features=200,
                                min.cell=3
)




# 多样本循环读取-------------------------------
#读取文件夹名
dirname=list.files("")
scRNAlist=list()
for(i in 1:length(dirname)){}



