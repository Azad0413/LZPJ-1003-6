rm(list = ls())
setwd('/home/data/project/56.LZPJ-1003-6/')
file.dir = '00_rawdata'
if (! dir.exists(file.dir)){
  dir.create(file.dir)
}
setwd(file.dir)

##01-1 TCGA -------
library(TCGAbiolinks)
library(readr)
library(readxl)
library(tidyverse)
## 读取从xena下载的数据
tcga.expr<-read_tsv(file = '/home/data/files/database/TCGAmatrix/TCGA-CESC.star_counts.tsv.gz')%>%as.data.frame()%>%
  column_to_rownames(var = 'Ensembl_ID')
## xena下载的数据经过了log2+1转化，需要将其还原
tcga.expr<-2^tcga.expr-1
## 对数据进行id转化
genecode<-read.table(file = '/home/data/files/GENEANNO/gencode.v36.annotation.gtf.gene.probemap')
probe2symbol<-genecode[,(1:2)]
colnames(probe2symbol)<-c('ID','symbol')
probe2symbol<-probe2symbol[-1,]
dat.tcga<-tcga.expr
dat.tcga$ID <- rownames(dat.tcga)
dat.tcga$ID<-as.character(dat.tcga$ID)
probe2symbol$ID<-as.character(probe2symbol$ID)
dat.tcga<-dat.tcga %>%
  inner_join(probe2symbol,by='ID')%>% 
  select(-ID)%>%     ## 去除多余信息
  select(symbol,everything())%>%     ## 重新排列
  mutate(rowMean=rowMeans(.[grep('TCGA',names(.))]))%>%    ## 求出平均数
  arrange(desc(rowMean))%>%       ## 把表达量的平均值从大到小排序
  distinct(symbol,.keep_all = T)%>%      ## symbol留下第一个
  select(-rowMean)%>%     ## 反向选择去除rowMean这一列
  tibble::column_to_rownames(colnames(.)[1])   ## 把第一列变成行名并删除
dim(dat.tcga)

## 筛选癌症组织，去掉癌旁组织。01-09为肿瘤，10-19为正常对照
mete=data.frame(colnames(dat.tcga))  # 取第一行样本id
for (i in 1:length(mete[,1])) {
  num=as.numeric(as.character(substring(mete[i,1],14,15)))
  if(num %in% seq(1,9)){mete[i,2]="T"}
  if(num %in% seq(10,29)){mete[i,2]="N"}
}
names(mete)=c("id","group")
table(mete$group)
mete$group=as.factor(mete$group)
mete=subset(mete,mete$group=="T")
exp_tumor<-dat.tcga[,which(colnames(dat.tcga)%in%mete$id)] %>% as.data.frame()
survival <- read_tsv('/home/data/files/database/TCGAsurvival/TCGA-CESC.survival.tsv.gz')
exp_tumor <- exp_tumor[,which(colnames(exp_tumor)%in%survival$sample)]
write.csv(exp_tumor,file = 'dat.count.tcga.csv',row.names = T,quote = F)
survival <- survival[which(survival$sample %in% colnames(exp_tumor)),]
survival <- survival[,-4]
write.csv(survival,file = 'survival.tcga.csv',row.names = F,quote = F)

##fpkm-----
expr_fpkm<-read_tsv(file = '/home/data/files/database/TCGAmatrix/TCGA-CESC.star_fpkm.tsv.gz')%>%as.data.frame()%>%
  column_to_rownames(var = 'Ensembl_ID')
## xena下载的数据经过了log2+1转化，需要将其还原
expr_fpkm<-2^expr_fpkm-1
## 对数据进行id转化
dat_fpkm<-expr_fpkm
dat_fpkm$ID <- rownames(dat_fpkm)
dat_fpkm$ID<-as.character(dat_fpkm$ID)
probe2symbol$ID<-as.character(probe2symbol$ID)
dat_fpkm<-dat_fpkm %>%
  inner_join(probe2symbol,by='ID')%>% 
  select(-ID)%>%     ## 去除多余信息
  select(symbol,everything())%>%     ## 重新排列
  mutate(rowMean=rowMeans(.[grep('TCGA',names(.))]))%>%    ## 求出平均数
  arrange(desc(rowMean))%>%       ## 把表达量的平均值从大到小排序
  distinct(symbol,.keep_all = T)%>%      ## symbol留下第一个
  select(-rowMean)%>%     ## 反向选择去除rowMean这一列
  tibble::column_to_rownames(colnames(.)[1])   ## 把第一列变成行名并删除
dim(dat_fpkm)
# dat_fpkm <- read.csv('dat.fpkm.tcga.csv',check.names = F,row.names = 1)
dat_fpkm<-dat_fpkm[,colnames(exp_tumor)]
dat_fpkm<-dat_fpkm[rownames(exp_tumor),] %>% na.omit()

write.csv(dat_fpkm,file = 'dat.fpkm.tcga.csv',row.names = T)

# fpkm转TPM
FPKM2TPM <- function(fpkm){
  exp(log(fpkm) - log(sum(fpkm)) + log(1e6))
}

dat_tpm <- apply(dat_fpkm,2,FPKM2TPM)
write.csv(dat_tpm,file = 'dat.tpm.tcga.csv',row.names = T)


##验证集-----
## GSE44001
library(GEOquery)
library(Biobase)
library(GEOquery)
library(Biobase)
library(tidyverse)
gset<-getGEO("GSE44001",
             destdir = '.',
             GSEMatrix = T,
             getGPL = F)
expr<-as.data.frame(exprs(gset[[1]]))
gpl<-getGEO("GPL14951",destdir = '.')
a=gset[[1]]
gpl<-Table(gpl)
colnames(gpl)
probe2symobl<-gpl %>%
  dplyr::select('ID','ILMN_Gene')%>%
  filter('ILMN_Gene'!='')%>%
  separate('ILMN_Gene',c('symbol','drop'),sep = '///')%>%
  dplyr::select(-drop)
probe2symobl=probe2symobl[probe2symobl$symbol!='',]
dat.va<-expr
dat.va$ID<-rownames(dat.va)
dat.va$ID<-as.character(dat.va$ID)
probe2symobl$ID<-as.character(probe2symobl$ID)
dat.va<-dat.va %>%
  inner_join(probe2symobl,by='ID')%>%
  dplyr::select(-ID)%>%     ## 去除多余信息
  dplyr::select(symbol,everything())%>%     ## 重新排列
  mutate(rowMean=rowMeans(.[grep('GSM',names(.))]))%>%    ## 求出平均数
  arrange(desc(rowMean))%>%       ## 把表达量的平均值从大到小排序
  distinct(symbol,.keep_all = T)%>%      ## symbol留下第一个
  dplyr::select(-rowMean)%>%     ## 反向选择去除rowMean这一列
  tibble::column_to_rownames(colnames(.)[1])   ## 把第一列变成行名并删除
pd<-pData(a)
dat.va['CXCL8',] <- dat.va['IL8',] 
write.csv(dat.va,file = 'dat.GSE44001.csv',row.names = T)
survival.va<-data.frame(sample=pd$geo_accession,OS=pd$characteristics_ch1.3,OS.time=pd$characteristics_ch1.2)
range(survival.va$OS.time)
survival.va$OS.time <- gsub('disease_free_survival_(dfs)_(months): ','',survival.va$OS.time,fixed = T)
survival.va <- na.omit(survival.va)
table(survival.va$OS)
survival.va$OS <- ifelse(survival.va$OS=='status_of_dfs: 0',0,1)
survival.va$OS<-as.numeric(survival.va$OS)
survival.va$OS.time <- as.numeric(survival.va$OS.time)*30

write.csv(survival.va,file = 'survival.GSE44001.csv',row.names = F)

##差异-----
gset<-getGEO("GSE9750",
             destdir = '.',
             GSEMatrix = T,
             getGPL = F)
expr<-as.data.frame(exprs(gset[[1]]))
gpl<-getGEO("GPL96",destdir = '.')
a=gset[[1]]
gpl<-Table(gpl)
colnames(gpl)
probe2symobl<-gpl %>%
  dplyr::select('ID','Gene Symbol')%>%
  filter('Gene Symbol'!='')%>%
  separate('Gene Symbol',c('symbol','drop'),sep = '///')%>%
  dplyr::select(-drop)
probe2symobl=probe2symobl[probe2symobl$symbol!='',]
dat<-expr
dat$ID<-rownames(dat)
dat$ID<-as.character(dat$ID)
probe2symobl$ID<-as.character(probe2symobl$ID)
dat<-dat %>%
  inner_join(probe2symobl,by='ID')%>%
  dplyr::select(-ID)%>%     ## 去除多余信息
  dplyr::select(symbol,everything())%>%     ## 重新排列
  mutate(rowMean=rowMeans(.[grep('GSM',names(.))]))%>%    ## 求出平均数
  arrange(desc(rowMean))%>%       ## 把表达量的平均值从大到小排序
  distinct(symbol,.keep_all = T)%>%      ## symbol留下第一个
  dplyr::select(-rowMean)%>%     ## 反向选择去除rowMean这一列
  tibble::column_to_rownames(colnames(.)[1])   ## 把第一列变成行名并删除
pd<-pData(a)
group <- data.frame(sample = pd$geo_accession,group = pd$title[])
group <- group[-c(1:9),]
group$group <- c(rep('Normal',24),rep('CC',33))
dat <- dat[,group$sample]
dat <- log2(dat + 1)


write.csv(dat,file = 'dat.GSE9750.csv',row.names = T)
write.csv(group,file = 'group.GSE9750.csv',row.names = F)


##pancancer------
library(easyTCGA)
# tcga_expr_file <- "https://toil-xena-hub.s3.us-east-1.amazonaws.com/download/tcga_RSEM_gene_fpkm.gz"
# tcga_clin_file <- "https://tcga-pancan-atlas-hub.s3.us-east-1.amazonaws.com/download/Survival_SupplementalTable_S1_20171025_xena_sp"

tcga_expr_file <- "tcga_RSEM_gene_fpkm.gz"
tcga_clin_file <- "Survival_SupplementalTable_S1_20171025_xena_sp"


getpancancer_xena(tcga_expr_file = tcga_expr_file,
                  tcga_clin_file = tcga_clin_file,
                  type = "tcga")

load(file="output_pancancer_xena/TCGA_pancancer_mrna_clin.rdata")

head(colnames(tcga_mrna_clin))
gene <- read.csv('../07_Lasso/lasso_genes.csv',header = F)
gene <- gene$V1
library(tidyverse)
plot_df <- tcga_mrna_clin %>%
  select(sample_id,project,all_of(gene)) %>%
  # 这个分组你可以任意指定，并不一定要tumor、normal
  mutate(sample_type=ifelse(as.numeric(substr(.$sample_id,14,15))<10,"tumor","normal"))

ggplot2::ggplot(plot_df,aes(project,HLF))+
  ggplot2::geom_boxplot(aes(fill=sample_type))+
  ggplot2::labs(x=NULL,y="expression")+
  ggplot2::theme_bw()+
  ggplot2::theme(legend.position = "top",
                 axis.text.x = ggplot2::element_text(angle = 45,hjust = 1))+
  ggpubr::stat_compare_means(ggplot2::aes(group = sample_type,label = "p.format"),
                             method = "wilcox.test",label = 'p.signif')

