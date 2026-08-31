rm(list = ls())
setwd('/home/data/project/56.LZPJ-1003-6/')
file.dir = '14_GSEA'
if (! dir.exists(file.dir)){
  dir.create(file.dir)
}
setwd(file.dir)

library(data.table)
library(org.Hs.eg.db)
library(clusterProfiler)
library(biomaRt)
library(enrichplot)
library(DESeq2)
library(tidyverse)

dat <- read.csv('../00_rawdata/dat.count.tcga.csv',row.names = 1,check.names = F)
dat <- round(dat,digits = 0)
group <- read.csv('../12_clinical/clinical_risk.csv') %>% dplyr::select(c('id','Group'))
dat <- dat[,group$id]
kegggmt<-read.gmt("../../../files/GSVA/h.all.v2024.1.Hs.symbols.gmt") #读gmt文件
colData=data.frame(sample=group$id,group=group$Group)  
colData$group <- factor(colData$group,levels = c("High risk","Low risk"),
                        labels = c("High_risk","Low_risk")) 

gsea_exp<-dat
dds<-DESeqDataSetFromMatrix(countData = gsea_exp,colData=colData,design = ~group)
dds = dds[rownames(counts(dds)) > 1,]
dds<-DESeq(dds)
res =results(dds, contrast = c("group","High_risk","Low_risk"))
res =res[order(res$padj),]
head(res)
summary(res)
table(res$padj<0.05)
allGeneSets<-as.data.frame(res)
allGeneSets<-na.omit(allGeneSets)
logFCcutoff <- 0
allGeneSets$change = as.factor(
  ifelse(allGeneSets$padj < 0.05 & abs(allGeneSets$log2FoldChange) > logFCcutoff,
         ifelse(allGeneSets$log2FoldChange > logFCcutoff,'Up','Down'),'Nosig')
)

DEGeneSets <- subset(allGeneSets,
                     allGeneSets$padj < 0.05 & abs(allGeneSets$log2FoldChange) > 0)
genelist <- allGeneSets$log2FoldChange
names(genelist) <- rownames(allGeneSets)
geneList <- sort(genelist, decreasing = T)
DEGeneSets <- DEGeneSets[order(DEGeneSets$padj),]
dim(DEGeneSets)
set.seed(666)
KEGG<-GSEA(geneList,TERM2GENE = kegggmt,pvalueCutoff = 1) #GSEA分析
sortKEGG<-data.frame(KEGG)
sortKEGG <- sortKEGG[which(sortKEGG$p.adjust < 0.05),]
sortKEGG<-sortKEGG[order(sortKEGG$enrichmentScore, decreasing = T),]
write.csv(sortKEGG,file = 'GSEA_Hallmark.csv',row.names = F)

paths <- rownames(sortKEGG[c(1:5),])

my_colors <- c('#C27C88', '#A6C1D9', '#fee090', '#D7DAB9', '#E29E8A')  # 可替换为你喜欢的颜色
my_colors <- my_colors[1:length(paths)]
p = gseaplot2(KEGG,paths,base_size =10,color = my_colors,rel_heights = c(1.5, 0.3, 0.5),
              title='High Risk Group',pvalue_table = F)
png(filename = '01.HighRisk_GSEA.png',w=8,h=6,units = "in",res = 300,bg='white')
print(p)
dev.off()
pdf(file = '01.HighRisk_GSEA.pdf',w=8,h=6)
print(p)
dev.off()

