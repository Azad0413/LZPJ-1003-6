rm(list = ls())
setwd('/home/data/project/56.LZPJ-1003-6/')
file.dir = '15_Carcinogenic_pathways'
if (! dir.exists(file.dir)){
  dir.create(file.dir)
}
setwd(file.dir)
path <- readxl::read_xlsx('immune-tumor.xlsx')
table(path$Signatures)
tumorpath <- path[which(!path$Signatures %in% c('Immune suppression','Cytolytic Activity','Antigen processing machinery')),]
immuepath <- path[which(path$Signatures %in% c('Immune suppression','Cytolytic Activity','Antigen processing machinery')),]

dat <- read.csv('../00_rawdata/dat.fpkm.tcga.csv',row.names = 1,check.names = F)
dat <- log2(dat + 1)
group <- read.csv('../12_clinical/clinical_risk.csv') 
dat <- dat[,group$id]
table(group$Group)
control.sample <- group$id[which(group$Group== 'Low risk')]

library(GSVA)
library(readxl)
gene_set <- tumorpath
dat.final2 <- as.matrix(dat)
gene_list <- split(as.matrix(gene_set)[,2],
                   gene_set[,1])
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
ssgsea_score = gsva(param)
write.table(ssgsea_score,
            file = "Carcinogenic_pathways.xls",
            sep = "\t",
            quote = F)

library(tidyverse)
##加小提琴图
violin.dat <- ssgsea_score %>% as.data.frame()
violin.dat$Type<-rownames(violin.dat)
violin.dat<-gather(violin.dat,
                   key = sample,
                   value = expr,
                   -c("Type"))
table(group$Group)
## 样本分组
violin.dat$Group<-ifelse(violin.dat$sample%in%control.sample,'Low risk','High risk')
violin.dat$Group <- factor(violin.dat$Group,levels = c('Low risk','High risk'))
##分面图形
library(ggplot2)
library(tidyverse)
library(ggpubr)
library(ggsci)
library(rstatix)
stat.test<-violin.dat%>%
  group_by(Type)%>%
  wilcox_test(expr ~ Group)%>%
  adjust_pvalue(method = 'fdr')
stat.test
de.res <- stat.test[which(stat.test$p.adj < 0.05),]
write.csv(de.res,file = 'res.wilcox.Carcinogenic_pathways.csv',row.names = F)
colnames(violin.dat)
boxplot <- ggplot(violin.dat, aes(x = Type, 
                                  y = expr, 
                                  fill = Group)) +
  # 精致误差线
  stat_boxplot(geom = "errorbar",
               width = 0.15,
               position = position_dodge(0.75)) +
  
  # 箱线图：无离群点，适度宽度
  geom_boxplot(width = 0.5,
               position = position_dodge(0.75),
               outlier.shape = NA,
               color = "black", 
               lwd = 0.3) +
  
  # 添加散点（可选 jitter 更自然）
  geom_jitter(position = position_jitterdodge(jitter.width = 0.1, dodge.width = 0.75),
              size = 0.8,
              shape = 21,
              stroke = 0.2,
              color = "black") +
  
  scale_fill_manual(values = c("#9EBDC4", "#E29E8A")) +  # 可换为 Morandi 色如 #C1B2A3, #A3B1BF
  
  # 添加显著性标记
  stat_compare_means(aes(group = Group), 
                     label = "p.signif", 
                     hide.ns = F, 
                     size = 4, 
                     label.y.npc = "top",label.x.npc = 'centre') +
  
  # 标签设置
  labs(x = NULL, y = "Score") +
  # 美化主题
  theme_bw(base_size = 12) +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold", size = 16),
    axis.text.x = element_text(angle = 75, hjust = 1, face = "bold", size = 12),
    axis.text.y = element_text(face = "bold", size = 12),
    axis.title.y = element_text(face = "bold", size = 14),
    legend.title = element_text(face = "bold", size = 12),
    legend.text = element_text(size = 11),
    legend.position = "top",
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    panel.border = element_rect(color = "grey60", size = 0.4)
  )# + facet_wrap(~Type,scale = 'free',ncol = 4)
boxplot
ggsave('01.Carcinogenic_pathways.pdf',boxplot,width = 8,height = 6)
ggsave('01.Carcinogenic_pathways.png',boxplot,width = 8,height = 6,units = 'in',dpi = 300,bg = 'white')

