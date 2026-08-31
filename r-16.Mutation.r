rm(list = ls())
setwd('/home/data/project/56.LZPJ-1003-6/')
file.dir = '16_Mutation'
if (! dir.exists(file.dir)){
  dir.create(file.dir)
}
setwd(file.dir)
## PART A TMB------ 
risk <- read.delim2('../08_risk/risk.xls')
maf <- readRDS('CESC.rds')
library(maftools)
maf_sample <- data.frame(barcode = maf@clinical.data$Tumor_Sample_Barcode)
maf_sample$sample <- stringr::str_sub(maf_sample$barcode, 1, 16)
sample<-subset(maf_sample)$barcode
maf<-subsetMaf(maf,tsb = sample)
High <- risk$id[which(risk$risk == 0)]
High.sample <- as.character(maf_sample$barcode[which(maf_sample$sample %in% High)])
maf.high <- subsetMaf(maf,tsb = High.sample)

custom_colors <- c(
  "Missense_Mutation" = "#7A9DB3",
  "Nonsense_Mutation" = "#C27C88",
  "Frame_Shift_Del"   = "#E6B07C",
  "Frame_Shift_Ins"   = "#AACB73",
  "In_Frame_Del"      = "#D8A7CA",
  "In_Frame_Ins"      = "#9999CC",
  "Splice_Site"       = "#FFD580",
  "Translation_Start_Site" = "#9EADC8",
  "Nonstop_Mutation"  = "#B9B0B0"
)

trace(oncoplot,edit = T)
pdf(file = "01.oncoplot_HighRisk.pdf", height = 8, width = 10)
oncoplot(maf = maf.high, top = 20, colors = custom_colors)
dev.off()

png(file = "01.oncoplot.HighRisk.png",  height = 8, width = 10, units = "in", res = 300)
oncoplot(maf = maf.high, top = 20, colors = custom_colors)
dev.off()


Low <- risk$id[which(risk$risk == 1)]
Low.sample <- maf_sample$barcode[which(maf_sample$sample %in% Low)]
maf.Low <- subsetMaf(maf,tsb = Low.sample)


pdf(file = "02.oncoplot_LowRisk.pdf", height = 8, width = 10)
oncoplot(maf = maf.Low, top = 20, colors = custom_colors)
dev.off()

png(file = "02.oncoplot.LowRisk.png", height = 8, width = 10, units = "in", res = 300)
oncoplot(maf = maf.Low, top = 20, colors = custom_colors)
dev.off()


gene <- read.csv('../07_Lasso/lasso_genes.csv',header = F)

library(maftools)

synonymous<-maf@maf.silent

table(synonymous$Variant_Classification)

##同义突变保留silent
synonymous<-synonymous[synonymous$Variant_Type=='SNP'&synonymous$Variant_Classification=='Silent',]
colnames(synonymous)
synonymous<-dplyr::select(synonymous,c('Tumor_Sample_Barcode','Variant_Type','Variant_Classification'))
table(synonymous$Tumor_Sample_Barcode)
synonymous<-data.frame(table(synonymous$Tumor_Sample_Barcode))
colnames(synonymous)<-c('Tumor_Sample_Barcode','Synonymous')
##非同义突变 缺失突变和无义突变
non.synoymous<-maf@variant.classification.summary
colnames(non.synoymous)
View(maf@variant.classification.summary)
non.synoymous<-dplyr::select(non.synoymous,c('Tumor_Sample_Barcode','Missense_Mutation','Nonsense_Mutation','total'))
non.synoymous$Non_synoymous<-rowSums(non.synoymous[,c(2,3)])
non.synoymous<-non.synoymous[,c(1,5,4)]
all.mut<-merge(synonymous,non.synoymous,by='Tumor_Sample_Barcode')
## 加上aging score
all.mut$Tumor_Sample_Barcode<-stringr::str_sub(all.mut$Tumor_Sample_Barcode,1,16)
score <- read.csv('../12_clinical/clinical_risk.csv')%>%
  dplyr::select(c('id','riskScore','Group'))
colnames(score) <- c('sample','riskScore','Group')
all.mut <- merge(all.mut, score, by.x="Tumor_Sample_Barcode", by.y="sample")


all.mut<-all.mut[-1,]
library(tidyr)
library(ggplot2)
library(ggpubr)
theme_nice <- theme(panel.background = element_rect(colour = 'black', size = 1, fill = 'white'),
                    panel.grid = element_blank()) + 
  theme(axis.text.x=element_text(size=12,face="bold"),
        axis.text.y=element_text(size=12,face="bold"), 
        axis.title.y=element_text(size = 15,face="bold"),
        axis.title.x=element_text(size = 15,face="bold"),
        plot.title = element_text(hjust = 0.5,size = 15,face="bold"),
        legend.text = element_text(face = "bold", size = 15),
        legend.title = element_text(face = "bold", size = 15),
        legend.position = "top",
        text = element_text())
colnames(all.mut)
all.mut$scores<-as.numeric(all.mut$riskScore)
##all-------
mutall <- ggplot(all.mut, aes(x = scores,y = total)) +
  geom_point(aes(x = scores,
                 y = total,
                 color = Group),
             all.mut) +
  stat_cor(method = "spearman") +
  scale_color_manual(values = c("#7A9DB3", "#C27C88"), name = "Group") +
  geom_smooth(method = "lm",
              se = T,
              color = "#C98C70",
              formula = 'y ~ x') +
  theme_bw() 
mutall
my_comparisons = list(c("High risk", "Low risk"))
colnames(all.mut)
all_dis <- ggboxplot(all.mut,
                     x = "Group",
                     y = "total",
                     fill = "Group",
                     palette =c("#7A9DB3", "#C27C88")) +
  stat_compare_means(comparisons = my_comparisons, label = "p.signif") +
  theme_minimal() +
  labs(title = "", x = "", y = "") +
  theme(legend.title = element_blank(),
        panel.grid = element_blank(),
        axis.text = element_blank(),
        legend.position = "none")
all_dis

library(cowplot)
p1 <- insert_yaxis_grob(mutall,all_dis,grid::unit(0.8, "in"), position = "right")
ggdraw(p1)
ggsave(p1, filename = "03.mut_all.png", width = 7, height = 5,units = 'in',dpi = 300,bg = 'white')
ggsave(p1, filename = "03.mut_all.pdf", width = 7, height = 5)

## synonymous------
colnames(all.mut)
Synonymous <- ggplot(all.mut, aes(x = scores,y = Synonymous)) +
  geom_point(aes(x = scores,
                 y = Synonymous,
                 color = Group),
             all.mut) +
  stat_cor(method = "spearman") +
  scale_color_manual(values = c("#7A9DB3", "#C27C88"), name = "Group") +
  geom_smooth(method = "lm",
              se = T,
              color = "#C98C70",
              formula = 'y ~ x') +
  theme_bw() 
Synonymous
my_comparisons = list(c("High risk", "Low risk"))
colnames(all.mut)
Synonymous_dis <- ggboxplot(all.mut,
                            x = "Group",
                            y = "Synonymous",
                            fill = "Group",
                            palette =c("#7A9DB3", "#C27C88")) +
  stat_compare_means(comparisons = my_comparisons, label = "p.signif") +
  theme_minimal() +
  labs(title = "", x = "", y = "") +
  theme(legend.title = element_blank(),
        panel.grid = element_blank(),
        axis.text = element_blank(),
        legend.position = "none")
Synonymous_dis
p2 <- insert_yaxis_grob(Synonymous,Synonymous_dis,grid::unit(0.8, "in"), position = "right")
ggdraw(p2)
ggsave(p2, filename = "04.Synonymous.png", width = 7, height = 5,units = 'in',dpi = 300,bg = 'white')
ggsave(p2, filename = "04.Synonymous.pdf", width = 7, height = 5)

## Non-synonymous------
colnames(all.mut)
Non_Synonymous <- ggplot(all.mut, aes(x = scores,y = Non_synoymous)) +
  geom_point(aes(x = scores,
                 y = Non_synoymous,
                 color = Group),
             all.mut) +
  stat_cor(method = "spearman") +
  scale_color_manual(values = c("#7A9DB3", "#C27C88"), name = "Group") +
  geom_smooth(method = "lm",
              se = T,
              color = "#C98C70",
              formula = 'y ~ x') +
  theme_bw() 
Non_Synonymous
my_comparisons = list(c("High risk", "Low risk"))
colnames(all.mut)
Non_synoymous_dis <- ggboxplot(all.mut,
                               x = "Group",
                               y = "Non_synoymous",
                               fill = "Group",
                               palette =c("#7A9DB3", "#C27C88")) +
  stat_compare_means(comparisons = my_comparisons, label = "p.signif") +
  theme_minimal() +
  labs(title = "", x = "", y = "") +
  theme(legend.title = element_blank(),
        panel.grid = element_blank(),
        axis.text = element_blank(),
        legend.position = "none")
Non_synoymous_dis
p3 <- insert_yaxis_grob(Non_Synonymous,Non_synoymous_dis,grid::unit(0.8, "in"), position = "right")
ggdraw(p3)
ggsave(p3, filename = "05.Non_Synonymous.png", width = 7, height = 5,units = 'in',dpi = 300,bg = 'white')
ggsave(p3, filename = "05.Non_Synonymous.pdf", width = 7, height = 5)

gene <- gene$V1

maf_sample <- data.frame(barcode = maf@clinical.data$Tumor_Sample_Barcode)
maf_sample$sample <- stringr::str_sub(maf_sample$barcode, 1, 16)
maf_sample <- merge(maf_sample, score, by = "sample")
high <- subset(maf_sample, Group == "High risk")$barcode
low <- subset(maf_sample, Group == "Low risk")$barcode
maf_high <- subsetMaf(maf, tsb = high)
maf_low <- subsetMaf(maf, tsb = low)
pt.vs.rt <- mafCompare(m1 = maf_low, 
                       m2 = maf_high, 
                       m1Name = 'Low', 
                       m2Name = 'High', 
                       minMut = 1)
ptresult<-pt.vs.rt$results%>%subset(pval<0.05)
write.csv(ptresult,file = 'Compare.res.csv',row.names = F,quote = F)
pdf("06.Mutation_Compare.pdf", width = 8, height = 7)
forestPlot(mafCompareRes = pt.vs.rt, pVal = 0.05, color = c('royalblue', 'maroon'), geneFontSize = 0.8, titleSize = 1.2, lineWidth = 1.2)
dev.off()
png("06.Mutation_Compare.png", width = 8, height = 7, units = "in", res = 300)
forestPlot(mafCompareRes = pt.vs.rt, pVal = 0.05, color = c('royalblue', 'maroon'), geneFontSize = 0.8, titleSize = 1.2, lineWidth = 1.2)
dev.off()

