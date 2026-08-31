rm(list = ls())
setwd('/home/data/project/56.LZPJ-1003-6/')
file.dir = '20_TIDE'
if (! dir.exists(file.dir)){
  dir.create(file.dir)
}
setwd(file.dir)
##http://tide.dfci.harvard.edu/
dat.tcga<-read.csv("../00_rawdata/dat.tpm.tcga.csv", row.names = 1,check.names = F)
group <- read.delim2('../08_risk/risk.xls') %>% dplyr::select(c('id','riskScore'))
group$riskScore <- as.numeric(group$riskScore)
group$group <- ifelse(group$riskScore > median(group$riskScore),'High risk','Low risk')
tide_dat<-dat.tcga[,group$id]
tide_dat <- log2(tide_dat + 1)
rownmean <- apply(tide_dat,1,mean)
tide_dat2 <- sweep(tide_dat, 1, rownmean)
dim(tide_dat2)
write.table(tide_dat2,
            file ="tide_dat.txt",
            sep = "\t",
            quote = F,
            row.names = T)


tide_result <- read.csv("tide_results.csv",header = T)
colnames(tide_result)
tide_result2 <- subset(tide_result, select = c("Patient", "TIDE","Dysfunction","Exclusion","Responder"))
tide_plot_dat <- data.frame(Patient=group$id,
                            Score=group$riskScore,
                            group=group$group)
tide_plot_dat <- merge(tide_plot_dat, tide_result2, by = "Patient")
tide_plot_dat$risk_group <- factor(tide_plot_dat$group,
                                   level = c('High risk','Low risk'))

dim(tide_plot_dat)

colnames(tide_plot_dat)
p1<-ggplot(tide_plot_dat,aes(x=Score,y=TIDE))+geom_point(aes(x=Score,y=TIDE,color =group), size=2,alpha=0.9)+
  geom_smooth(method = 'lm', formula = y ~ x, se = T,color='black')+ stat_cor(data=tide_plot_dat, method = "spearman")+
  scale_fill_manual(values =c("black")) +
  theme_bw()+
  scale_color_manual(values = c("#E07B91","#7294D4"), name = "Score") +
  theme(axis.title = element_text(size = 20, face = "bold",color='black'),
        axis.text.x = element_text(size = 16, face = "bold",color='black'),
        axis.text.y = element_text(size = 16, face = "bold",color='black'),
        legend.text = element_text(size = 14, face = "bold",color='black'),
        legend.title= element_text(size =16, face = "bold",color='black'),
        legend.position = "bottom"
  )+
  labs(x="",y="TIDE score")+
  theme(panel.grid.major=element_blank(),panel.grid.minor=element_blank())
p1
library(ggsci)
my_comparisons = list( c("High risk", "Low risk"))
p2<-ggplot(tide_plot_dat, aes(x=group, y=TIDE,fill=group)) + 
  geom_boxplot()+
  stat_compare_means(comparisons = my_comparisons,
                     label = "p.signif",
                     method = "wilcox.test",
                     color='black',face = "bold")+
  scale_fill_npg()+
  scale_fill_manual(values=c("#E07B91","#7294D4")) + 
  labs(x = "", y = "", title = "") + 
  theme(panel.grid =element_blank()) +   
  theme(axis.text = element_blank()) +  
  theme(axis.ticks = element_blank())+
  theme(panel.background = element_blank())+
  guides(fill=F) 
p2
library(patchwork)
p<-p1+p2+plot_layout(widths = c(2, 0.3))
p
pdf('01.TIDE_boxplot.pdf',width=7,height=6)
print(p)
dev.off()

png('01.TIDE_boxplot.png',width=7,height=6,units='in',res=300)
print(p)
dev.off()

colnames(tide_plot_dat)
table(tide_plot_dat$Responder)

my_comparisons = list( c("True", "False"))
p2<-ggplot(tide_plot_dat, aes(x=Responder, y=Score,fill=Responder)) + 
  geom_boxplot()+
  stat_compare_means(comparisons = my_comparisons,
                     label = "p.signif",
                     method = "wilcox.test",
                     color='black',face = "bold")+
  scale_fill_npg()+
  scale_fill_manual(values=c("#E07B91","#7294D4")) + 
  # labs(x = "", y = "", title = "") + 
  theme_bw() +
  # geom_text(aes(label = B, vjust = 1.1, hjust = -0.5, angle = 45), show_guide = FALSE) + 
  theme(panel.grid =element_blank()) +   
  theme(axis.text = element_blank()) +  
  theme(axis.ticks = element_blank())+
  theme(panel.background = element_blank())#+
  # guides(fill=F) 
p2
pdf('02.Responder_boxplot.pdf',width=4,height=4)
print(p2)
dev.off()

png('02.Responder_boxplot.png',width=4,height=4,units='in',res=600)
print(p2)
dev.off()
