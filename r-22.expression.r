rm(list = ls())
setwd('/home/data/project/56.LZPJ-1003-6/')
file.dir = '22_expression'
if (! dir.exists(file.dir)){
  dir.create(file.dir)
}
setwd(file.dir)
library(tidyverse)
dat <- read.csv('../00_rawdata/dat.GSE9750.csv',row.names = 1,check.names = F)
group <- read.csv('../00_rawdata/group.GSE9750.csv')
table(group$group)
hubgene <- read.csv('../07_Lasso/lasso_genes.csv',header = F)
hub_exp<-dat[hubgene$V1,]
hub_exp2 <- as.data.frame(hub_exp) %>% na.omit()
hub_exp2$Symbol<-rownames(hub_exp2)
hub_exp2<-gather(hub_exp2,
                 key = sample,
                 value = expr,
                 -c("Symbol"))

## 样本分组
hub_exp2$Group<-ifelse(hub_exp2$sample%in%control.sample,'Normal','CC')

hub_exp2$Group <- factor(hub_exp2$Group,levels = c('Normal','CC'))
##分面图形
library(ggplot2)
library(tidyverse)
library(ggpubr)
library(ggsci)
library(rstatix)
stat.test<-hub_exp2%>%
  group_by(Symbol)%>%
  wilcox_test(expr ~ Group)%>%
  adjust_pvalue(method = 'fdr')
stat.test$p<-ifelse(stat.test$p<0.0001,"****",
                    ifelse(stat.test$p<0.001,"***",
                           ifelse(stat.test$p<0.01,"**",
                                  ifelse(stat.test$p<0.05,"*",'ns'))))
colnames(hub_exp2)
exp_plot <- ggplot(hub_exp2, aes(x = Group, y = expr, fill = Group)) + 
  geom_violin(trim = F, color = "black", aes(fill = Group)) +  # 绘制小提琴图并上色
  stat_boxplot(geom = "errorbar", 
               width = 0.1, 
               position = position_dodge(0.9)) + 
  geom_boxplot(width = 0.4, 
               position = position_dodge(0.9), 
               outlier.shape = NA, 
               fill = 'white') +  # 绘制箱线图，保持空白（无填充色）
  scale_fill_manual(values = c("#7A9DB3", '#C27C88'), name = "Group") + 
  scale_color_brewer(palette = 'Set2') + 
  labs(title = "", x = "", y = "Expression", size = 20) + 
  stat_compare_means(aes(group = Group, label = "p.format"), 
                     method = "wilcox.test", label = 'p.signif', label.x = 1.4) + 
  theme(plot.title = element_text(hjust = 0.5, colour = "black", face = "bold", size = 15), 
        axis.text.x = element_text(angle = 0, hjust = 0.5, colour = "black", face = "bold", size = 12), 
        axis.text.y = element_text(hjust = 0.5, colour = "black", face = "bold", size = 12), 
        axis.title.x = element_text(size = 16, face = "bold"), 
        axis.title.y = element_text(size = 16, face = "bold"), 
        legend.text = element_text(face = "bold", hjust = 0.5, colour = "black", size = 12), 
        legend.title = element_text(face = "bold", size = 12), 
        legend.position = "top", 
        panel.grid.major = element_blank(), 
        panel.grid.minor = element_blank()) + 
  guides(fill = 'none') + 
  facet_wrap(~Symbol,scales = 'free',nrow = 1)
exp_plot
ggsave('01.expression.pdf',exp_plot,width = 8,height = 4)
ggsave('01.expression.png',exp_plot,width = 8,height = 4,units = 'in',dpi = 300)
