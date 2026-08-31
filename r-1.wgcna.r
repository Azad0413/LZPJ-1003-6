rm(list = ls())
setwd('/home/data/project/56.LZPJ-1003-6/')
file.dir = '01_WGCNA'
if (! dir.exists(file.dir)){
  dir.create(file.dir)
}
setwd(file.dir)

gene_set <- readxl::read_xlsx('../00_rawdata/zinc_homeostasis.xlsx',skip = 1)
length(unique(gene_set$Genes))
colnames(gene_set) <- 'symbol'
gene_set$type <- 'zinc_homeostasis'

dat <- read.csv('../00_rawdata/dat.fpkm.tcga.csv',row.names = 1,check.names = F)
dat <- log2(dat + 1)
library(GSVA)
dat.final2 <- as.matrix(dat)
gene_list <- split(as.matrix(gene_set)[,1],
                   gene_set[,2])
param <- ssgseaParam(
  dat.final2,
  gene_list,
  assay = NA_character_,
  annotation = NA_character_,
  minSize = 1,
  maxSize = Inf,
  alpha = 0.25,
  normalize = TRUE
)
interest_score <- gsva(param)

write.csv(interest_score,file = "ZH.score.csv",row.names = T)

library(tidyverse)
library(WGCNA)
library(reshape2)
library(stringr)
options(stringsAsFactors = F)
enableWGCNAThreads()
exprMat<-scale(dat)
dim(exprMat)
type = "unsigned"
corType = "pearson"
corFnc = ifelse(corType=="pearson", cor, bicor)
maxPOutliers = ifelse(corType=="pearson",1,0.05)
robustY = ifelse(corType=="pearson",T,F)
dataExpr <- exprMat[rownames(dat),]
m.mad <- apply(dataExpr,1,mad)
dataExprVar <- dataExpr[which(m.mad >
                                max(quantile(m.mad, probs=seq(0, 1, 0.25))[2],0.01)),]
dataExpr <- as.data.frame(t(dataExprVar))
gsg = goodSamplesGenes(dataExpr, verbose = 3)
gsg$allOK
if (!gsg$allOK){
  # Optionally, print the gene and sample names that were removed:
  if (sum(!gsg$goodGenes)>0)
    printFlush(paste("Removing genes:",
                     paste(names(dataExpr)[!gsg$goodGenes], collapse = ",")));
  if (sum(!gsg$goodSamples)>0)
    printFlush(paste("Removing samples:",
                     paste(rownames(dataExpr)[!gsg$goodSamples], collapse = ",")));
  # Remove the offending genes and samples from the data:
  dataExpr = dataExpr[gsg$goodSamples, gsg$goodGenes]
}
nGenes = ncol(dataExpr)
nSamples = nrow(dataExpr)
dim(dataExpr)
library(dendextend)
library(colorspace)
sampleTree = hclust(dist(dataExpr,method = 'euclidean'), method = "complete")

plot(sampleTree, main = "Sample clustering to detect outliers", sub="", xlab="",label=F)

pdf('01.sample_tree.pdf',w=8,h=4)
plot(sampleTree, main = "Sample clustering to detect outliers", sub="", xlab="",label=F)
abline(h =40, col = "red")
dev.off()
png('01.sample_tree.png',w=8,h=4,units = 'in',res = 300,bg = 'white')
plot(sampleTree, main = "Sample clustering to detect outliers", sub="", xlab="",label=F)
abline(h =40, col = "red")
dev.off()
clust = cutreeStatic(sampleTree, cutHeight = 40, minSize = 2)
table(clust)
keepSamples = (clust==0)
dataExpr = dataExpr[keepSamples,]
nGenes = ncol(dataExpr)
nSamples = nrow(dataExpr)
powers = c(c(1:10), seq(from = 12, to=20, by=2))
sft = pickSoftThreshold(dataExpr, powerVector=powers,
                        networkType=type, verbose=5)

pdf(file = '02.Threshold.pdf',w=9,h=6)
par(mfrow = c(1,2))
cex1 = 0.9

plot(sft$fitIndices[,1], -sign(sft$fitIndices[,3])*sft$fitIndices[,2],
     xlab="Soft Threshold (power)",
     ylab="Scale Free Topology Model Fitsigned R^2",type="n",
     main = paste("Scale independence"))
text(sft$fitIndices[,1], -sign(sft$fitIndices[,3])*sft$fitIndices[,2],
     labels=powers,cex=cex1,col="red")
# 筛选标准。R-square=0.85
abline(h=0.85,col="red")
# Soft threshold与平均连通性
plot(sft$fitIndices[,1], sft$fitIndices[,5],
     xlab="Soft Threshold (power)",ylab="Mean Connectivity", type="n",
     main = paste("Mean connectivity"))
text(sft$fitIndices[,1], sft$fitIndices[,5], labels=powers,
     cex=cex1, col="red")
power = sft$powerEstimate
power
dev.off()
## 5
png(file = '02.Threshold.png',w=9,h=6,units = 'in',res = 600)
par(mfrow = c(1,2))
cex1 = 0.9

plot(sft$fitIndices[,1], -sign(sft$fitIndices[,3])*sft$fitIndices[,2],
     xlab="Soft Threshold (power)",
     ylab="Scale Free Topology Model Fitsigned R^2",type="n",
     main = paste("Scale independence"))
text(sft$fitIndices[,1], -sign(sft$fitIndices[,3])*sft$fitIndices[,2],
     labels=powers,cex=cex1,col="red")
# 筛选标准。R-square=0.85
abline(h=0.85,col="red")
# Soft threshold与平均连通性
plot(sft$fitIndices[,1], sft$fitIndices[,5],
     xlab="Soft Threshold (power)",ylab="Mean Connectivity", type="n",
     main = paste("Mean connectivity"))
text(sft$fitIndices[,1], sft$fitIndices[,5], labels=powers,
     cex=cex1, col="red")
power = sft$powerEstimate
dev.off()
power
## 04-3一步法网络构建---------
power <- 5
net = blockwiseModules(dataExpr, power = power, maxBlockSize = nGenes,
                       TOMType = type, minModuleSize = 100,
                       reassignThreshold = 0, mergeCutHeight = 0.25,
                       numericLabels = TRUE, pamRespectsDendro = FALSE,
                       saveTOMs=TRUE, corType = corType,
                       maxPOutliers=maxPOutliers, loadTOMs=TRUE,
                       saveTOMFileBase = "DiffGene_TOM",
                       verbose = 3)
table(net$colors)  

moduleLabels = net$colors
moduleColors = labels2colors(moduleLabels)
table(moduleLabels)
table(moduleColors)
png(filename = "03.cluster_dendrogram.png", height = 6, width = 8,unit = 'in',res = 300)
plotDendroAndColors(net$dendrograms[[1]], moduleColors[net$blockGenes[[1]]],
                    "Module colors",
                    dendroLabels = FALSE, hang = 0.03,
                    addGuide = TRUE, guideHang = 0.05)
dev.off()
pdf(file = "03.cluster_dendrogram.pdf", height = 6, width = 8)
plotDendroAndColors(net$dendrograms[[1]], moduleColors[net$blockGenes[[1]]],
                    "Module colors",
                    dendroLabels = FALSE, hang = 0.03,
                    addGuide = TRUE, guideHang = 0.05)
dev.off()

MEs = net$MEs
MEs_col = MEs
colnames(MEs_col) = paste0("ME", labels2colors(
  as.numeric(str_replace_all(colnames(MEs),"ME",""))))
MEs_col = orderMEs(MEs_col)
sizeGrWindow(6,6)
pdf('04.Eigengene_dendrogram_and_heatmap.pdf',w=5,h=5)
plotEigengeneNetworks(MEs_col,
                      setLabels = "Eigengene dendrogram and heatmap",
                      marDendro = c(1,3,4,4),
                      marHeatmap = c(3,3,0,2),
                      plotDendrograms = T,
                      xLabelsAngle = 90)

dev.off()
png('04.Eigengene_dendrogram_and_heatmap.png',w=5,h=5,unit = 'in',res = 300)
plotEigengeneNetworks(MEs_col,
                      setLabels = "Eigengene dendrogram and heatmap",
                      marDendro = c(1,3,4,4),
                      marHeatmap = c(3,3,0,2),
                      plotDendrograms = T,
                      xLabelsAngle = 90)

dev.off()
# Plot the dendrogram
plotEigengeneNetworks(MEs_col, "Eigengene dendrogram", marDendro = c(0,4,2,0),
                      plotHeatmaps = FALSE)
plotEigengeneNetworks(MEs_col, "Eigengene adjacency heatmap", marHeatmap = c(3,4,2,2),
                      plotDendrograms = FALSE, xLabelsAngle = 90)


## 04-6 关联表型数据------
tiics_result <- interest_score

# trait<-t(rbind(diff_tiics,diff_pcd))
trait<-tiics_result[,rownames(dataExpr)] %>% as.data.frame()
colnames(trait) <- rownames(tiics_result)
### 模块与表型数据关联
if (corType=="pearson") {
  modTraitCor = cor(MEs_col, trait, use = "p",method = 'spearman')
  modTraitP = corPvalueStudent(modTraitCor, nSamples)
} else {
  modTraitCorP = bicorAndPvalue(MEs_col, traitData, robustY=robustY)
  modTraitCor = modTraitCorP$bicor
  modTraitP   = modTraitCorP$p
}
modTraitCor2 <- modTraitCor[!rownames(modTraitCor) %in% "MEgrey",]
modTraitP2 <- modTraitP[!rownames(modTraitP) %in% "MEgrey",]
textMatrix = paste(signif(modTraitCor2, 3), 
                   "\n(", signif(modTraitP2, 1), 
                   ")", 
                   sep = "")
dim(textMatrix) = dim(modTraitCor2)
pdf(file = '05.heatmap.pdf',w = 6,h = 9)
par(mar = c(9, 8, 3, 1));
labeledHeatmap(Matrix = as.matrix(modTraitCor2), 
               xLabels = colnames(trait), 
               yLabels = colnames(MEs_col)[-ncol(MEs_col)], 
               cex.lab = 1, 
               ySymbols = colnames(MEs_col)[-ncol(MEs_col)], 
               colorLabels = FALSE, 
               colors = blueWhiteRed(50, 0.8),
               textMatrix = textMatrix, 
               setStdMargins = FALSE, 
               cex.text = 0.8, 
               zlim = c(-1,1),
               main = paste("Module-Zinc Homeostasis relationships"))
dev.off()

png(file = '05.heatmap.png',w = 6,h = 9,units = 'in',res = 300)
par(mar = c(9, 8, 3, 1));
labeledHeatmap(Matrix = as.matrix(modTraitCor2), 
               xLabels = colnames(trait), 
               yLabels = colnames(MEs_col)[-ncol(MEs_col)], 
               cex.lab = 1, 
               ySymbols = colnames(MEs_col)[-ncol(MEs_col)], 
               colorLabels = FALSE, 
               colors = blueWhiteRed(50, 0.8),
               textMatrix = textMatrix, 
               setStdMargins = FALSE, 
               cex.text = 0.8, 
               zlim = c(-1,1),
               main = paste("Module-Zinc Homeostasis relationships"))
dev.off()
modules <- unique(moduleColors)

# 初始化一个空的数据框
all_module_genes <- data.frame(Gene = character(), Module = character(), stringsAsFactors = FALSE)

# 遍历每个模块并将基因和模块信息合并到数据框中
for (module in modules) {
  module_genes <- colnames(dataExpr)[moduleColors == module]
  temp_df <- data.frame(Gene = module_genes, Module = module, stringsAsFactors = FALSE)
  all_module_genes <- rbind(all_module_genes, temp_df)
}

# 查看结果
head(all_module_genes)

table(all_module_genes$Module)
write.csv(all_module_genes,file = 'all.module.genes.csv',row.names = F,quote = F)

