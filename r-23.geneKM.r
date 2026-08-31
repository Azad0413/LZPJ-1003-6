rm(list = ls())
setwd("/home/data/project/56.LZPJ-1003-6/")
file.dir = '23_geneKM'
if (! dir.exists(file.dir)){
  dir.create(file.dir)
}
setwd(file.dir)

library(tidyverse)
dat<-read.csv('../00_rawdata/dat.fpkm.tcga.csv',row.names = 1,check.names = F)
hubgene <- read.csv('../07_Lasso/lasso_genes.csv',header = F)
km.dat <- dat[hubgene$V1,]
## 3 OS KM曲线------
survival <- read.csv('../00_rawdata/survival.tcga.csv',row.names = 1)
dat.km <- t(km.dat[,colnames(km.dat)%in%rownames(survival)])%>%as.data.frame()
survival <- survival[rownames(dat.km),]
dat.km <- cbind(dat.km,survival)
dat.km$OS <- as.numeric(dat.km$OS)
dat.km$OS.time <- as.numeric(dat.km$OS.time)
library(survival)
library(survminer)
res <- data.frame(symbol = hubgene$V1,pvalue = NA)

for (i in c(1:3)) {
  library(survival)
  best_cut <- surv_cutpoint(dat.km, time = "OS.time", event = "OS", variables = colnames(dat.km)[i],minprop = 0.4)
  dat.km$group <- factor(ifelse(dat.km[, i] > best_cut$cutpoint$cutpoint, 'High', 'Low'), levels = c('High', 'Low'))
  # 生存分析
  kmfit <- survfit(Surv(OS.time, OS) ~ group, data = dat.km)
  res$pvalue[i] <- surv_pvalue(kmfit)$pval
  
  # 绘制生存曲线
  KM <- ggsurvplot(
    kmfit,
    pval = TRUE,
    conf.int = FALSE,
    legend.labs = c("High", "Low"),
    legend.title = "Group",
    title = colnames(dat.km)[i],
    font.main = c(15, "bold"),
    risk.table = TRUE,
    risk.table.col = "strata",
    linetype = "strata",
    surv.median.line = "hv",
    ggtheme = theme_bw(),
    palette = c("#815c94",'#1661ab')
  )
  
  print(KM)
  # # # 
  fn1 <- sprintf('%02d.%s.pdf', i, colnames(dat.km)[i])  # PDF文件名
  fn2 <- sprintf('%02d.%s.png', i, colnames(dat.km)[i])  # PNG文件名
  pdf(file = fn1, w = 7, h = 6, onefile = FALSE)
  print(KM)
  dev.off()
  png(file = fn2, w = 7, h = 6, units = 'in', res = 300)
  print(KM)
  dev.off()
}


