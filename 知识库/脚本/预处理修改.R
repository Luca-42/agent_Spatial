#spc修改
library(Seurat)
#library(SeuratData)
library(ggplot2)
library(patchwork)
library(dplyr)
#library(rhdf5)
library(Matrix)
library(sctransform)
library(plyr)
library(gridExtra)
library(magrittr)
library(tidyr)
#library(raster)
library(OpenImageR)
#library(ggpubr)
library(grid)
#library(wesanderson)
set.seed(123)
#准备
dfwd<-c('Adult-1-10um-23.9.2_merge',
        'Adult-8-10um-230609_merge',
        'APAP-24h-1-10um-230807_merge',
        'APAP-24h-3-20um-230807_merge',
        'APAP-72h-3-10um-230817_merge',
        'APAP-72h-5-20um-230817_merge',
        'APAP-72h-6-20um-230817_merge'
)

#循环
for(n in dfwd){
#n='APAP-72h-6-20um-230817_merge'
setwd(paste("/work/home/kywgroup01/user/spc/work/",n,sep = ''))

#修改
k=paste("./",n,".symbol.tsv",sep = '')
data0 <- read.table(k, header = TRUE, sep = "\t", row.names = 1)
data2 <- read.csv("./new_stat.csv")
bxa <- data2["bxa"]
jiaoji <- merge(data0, bxa, by.x = "row.names", by.y = "bxa")
rownames(jiaoji) <- jiaoji[,1]
jiaoji <- jiaoji[,-1]
#保存
write.table(jiaoji,paste0("./",n,".symbol.tsv"),sep ="\t")
print(paste0("./",n,".symbol.tsv"))

#清理
rm(list = ls(pattern = "^data"))
rm(list = ls(pattern = "^jiaoji"))
rm(dele,new,newrow,bxa)
rm(list = ls(pattern = "^liver"))
rm(list = ls(pattern = "^plot"))
rm(list = ls(pattern = "^df"))
}
