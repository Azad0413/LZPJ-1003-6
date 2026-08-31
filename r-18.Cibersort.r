rm(list = ls())
setwd('/home/data/project/56.LZPJ-1003-6/')
file.dir = '18_Cibersort'
if (! dir.exists(file.dir)){
  dir.create(file.dir)
}
setwd(file.dir)
##Cibersort-----
dat <- read.csv('../00_rawdata/dat.fpkm.tcga.csv',row.names = 1,check.names = F)
group <- read.csv('../08_risk/risk.xls',sep = '\t') %>% dplyr::select(c('id','risk'))
group$risk <- ifelse(group$risk == 0,'High risk','Low risk')
colnames(group) <- c('sample','group')
dat <- dat[,group$sample]
library(tidyverse)
library(immunedeconv)
library(rstatix)
library(ggplot2)
library(ggpubr)
library(RColorBrewer)
# 运行CIBERSORT
set_cibersort_binary("/home/data/t210508/files/TIIC/CIBERSORT.R")
set_cibersort_mat("/home/data/t210508/files/TIIC/LM22.txt")
res.cibersort <- deconvolute(as.matrix(dat), method = 'cibersort')
save(file = 'cibersort.Rdata', res.cibersort)

# 定义颜色调色板
mypalette <- IOBR::palette4
# 绘制堆积条形图
plot_cibersort <- function(data, group) {
  data %>%
    gather(sample, fraction, -cell_type) %>%
    merge(group, by = 'sample') %>%
    ggplot(aes(x = sample, y = fraction, fill = cell_type)) +
    geom_bar(position = 'stack', stat = 'identity') +
    scale_y_continuous(expand = c(0, 0)) +
    theme_bw() +
    labs(x = '', y = 'Relative Percent', fill = '') +
    theme(axis.text.x = element_blank(),
          axis.ticks.x = element_blank(),
          legend.position = 'top') +
    scale_fill_manual(values = mypalette) +
    facet_grid(~group, scales = "free", space = "free")
}

# 保存堆积条形图
pdf('01.cibersort.box.pdf', width = 10, height = 8)
print(plot_cibersort(res.cibersort, group))
dev.off()

png('01.cibersort.box.png', width = 10, height = 8, units = 'in', res = 600)
print(plot_cibersort(res.cibersort, group))
dev.off()

# 过滤和重构CIBERSORT结果
res.cibersort2 <- res.cibersort %>% column_to_rownames(var = 'cell_type')
keep <- rowSums(res.cibersort2 > 0) >= floor(0.25 * ncol(res.cibersort2))
res.cibersort2 <- res.cibersort2[keep, ]

dat.cibersort <- res.cibersort2 %>%
  t %>% as.data.frame() %>%
  rownames_to_column(var = "sample")
dat.cibersort <- merge(group, dat.cibersort, by = "sample")
dat.cibersort2 <- gather(dat.cibersort, ImmuneCell, Score, -c("sample", "group"))

# 统计检验和保存结果
stat_cibersort <- dat.cibersort2 %>%
  group_by(ImmuneCell) %>%
  wilcox_test(Score ~ group) %>%
  adjust_pvalue(method = "BH") %>%
  add_significance("p")

write.csv(stat_cibersort, 'stat.cibersort.csv', row.names = TRUE)
DE.cibersort <- stat_cibersort %>% filter(p < 0.05)
##3
write.csv(stat_cibersort, 'res.wilcox.cibersort.csv', row.names = TRUE)

# 绘制小提琴图
violin.cibersort <- dat.cibersort2 %>% filter(ImmuneCell %in% DE.cibersort$ImmuneCell)
violin.cibersort$group <- factor(violin.cibersort$group, levels = c('Low risk', 'High risk'))
num_cells <- length(unique(violin.cibersort$ImmuneCell))
nrow_val <- ceiling(num_cells / 6)
cibersort_plot <- ggplot(violin.cibersort, aes(x = group, y = Score, fill = group)) +
  geom_violin(trim = FALSE, color = "black") +
  stat_boxplot(geom = "errorbar", width = 0.1, position = position_dodge(0.9)) +
  geom_boxplot(width = 0.2, position = position_dodge(0.9), outlier.shape = NA, fill = 'white') +
  scale_fill_manual(values = c("#7294D4", "#E07B91"), name = "Group") +
  labs(title = "Immune Cell", x = "", y = "Score") +
  stat_compare_means(label = "p.signif", method = 'kruskal.test', paired = FALSE, label.x = 1.5) +
  theme_bw() +
  theme(plot.title = element_text(hjust = 0.5, face = "bold", size = 18),
        axis.text.x = element_text(face = "bold", size = 10),
        axis.text.y = element_text(face = "bold", size = 12),
        axis.title.x = element_text(size = 16, face = "bold"),
        axis.title.y = element_text(size = 16, face = "bold"),
        legend.text = element_text(face = "bold", size = 12),
        legend.title = element_text(face = "bold", size = 12),
        legend.position = "top",
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank()) +
  facet_wrap(~ImmuneCell, scales = "free", nrow = nrow_val)
cibersort_plot
ggsave('02.cibersort.plot.pdf', plot = cibersort_plot, width = 8, height = nrow_val*3+2)
ggsave('02.cibersort.plot.png', plot = cibersort_plot, width = 8, height = nrow_val*3+2, dpi = 300)


#相关性-----
##关键基因和关键免疫细胞相关性---------
dessgsea <- res.cibersort2[which(rownames(res.cibersort2) %in% DE.cibersort$ImmuneCell),]
library(psych)
risk <- read.csv('../08_risk/risk.xls',sep = '\t')
x <-as.numeric(risk$riskScore)
y <- t(dessgsea) %>% as.data.frame()
library(psych)
d <- corr.test(y,x,use="complete",method = 'spearman')
r <- data.frame(d$r)
p <- data.frame(d$p)
correlation<-data.frame(rownames(p),r$d.r,p$d.p)
colnames(correlation) <- c("cell","Correlation","p.value")
write.csv(correlation,file = paste0('correlation.csv'),row.names = F,quote = F)
correlation<-correlation[correlation$p.value<0.05,]
correlation$sig[correlation$p.value>0.05] <- "ns"   
correlation$sig[correlation$p.value<0.05&correlation$p.value>0.01] <- "*"   
correlation$sig[correlation$p.value<0.01&correlation$p.value>0.001] <- "**"  
correlation$sig[correlation$p.value<0.001&correlation$p.value>0.0001] <- "***"   
correlation$sig[correlation$p.value<0.0001] <- "****"
correlation$'correlation'<-abs(correlation$Correlation)
library(ggpubr)
library("viridis")
#trace(ggdotchart,edit=T)
p0<-ggdotchart(correlation, x = "cell", y = "Correlation",
               
               dot.size ='correlation',
               color ='p.value',
               sorting = "descending",
               add = "segments",                             # 添加棒子
               rotate = TRUE,
               ggtheme = theme_pubr(),                        # 改变主题
               ylab="Correlation Coefficient (r)",
               xlab='',
               # dot.size = 6 ,
               title='riskScore'
               
)+scale_colour_gradient( high = "#4682B4",low = "#E05B5B")

p10<-p0+theme(legend.position = "right",
              panel.background = element_blank())+geom_hline(aes(yintercept=0),linetype="dashed",lwd = 0.2)+
  theme(axis.title.x =element_text(size=15,face = "bold"),
        axis.text.x =element_text(size=12,face = "bold"),
        axis.title.y =element_text(size=20, face = "bold"),
        axis.text.y=element_text(size=12,face = "bold"),
        plot.title=element_text(size=20,face = "bold",hjust=0.5),
        legend.text = element_text(size = 16,),
        legend.title = element_text(size = 18))+
  theme(panel.grid.major=element_blank(),panel.grid.minor=element_blank())

p10
ggsave(filename = '03.riskScore.correlation.pdf',p10,w=8,h=5)  
ggsave(filename = '03.riskScore.correlation.png',p10,w=8,h=5,dpi = 300)



##关键基因和关键免疫细胞相关性---------
library(ggcorrplot)
library(corrplot)
library(Hmisc)
hubgene <- read.csv('../07_Lasso/lasso_genes.csv',header = F)
hub.exp <- dat[hubgene$V1,]
detiics <- res.cibersort2[which(rownames(res.cibersort2) %in% stat_cibersort$ImmuneCell[which(stat_cibersort$p < 0.05)]),]
nc<-t(rbind(hub.exp,detiics))
m=rcorr(nc,type = 'spearman')$r[1:nrow(hub.exp),(ncol(nc)-length(rownames(detiics))+1):ncol(nc)]
m<-t(m)

p=rcorr(nc,type = 'spearman')$P[1:nrow(hub.exp),(ncol(nc)-length(rownames(detiics))+1):ncol(nc)]
p<-t(p)
library(reshape2)
correlation <- reshape2::melt(m)
colnames(correlation) <- c('Cell','Gene','correlation')
pvalue <- reshape2::melt(p)
correlation$pvalue <- pvalue$value
write.csv(correlation,file = 'correlation.csv',row.names = F)

library(ggplot2)
library(dplyr)

# 转换数据
corr_long <- reshape2::melt(t(m))
pval_long <- reshape2::melt(t(p))

colnames(corr_long) <- c("Gene", "Cell", "cor")
colnames(pval_long) <- c("Gene", "Cell", "pval")

df <- merge(corr_long, pval_long,
            by = c("Gene","Cell"))

# 显著性
df$sig <- case_when(
  df$pval < 0.0001 ~ "****",
  df$pval < 0.001  ~ "***",
  df$pval < 0.01   ~ "**",
  df$pval < 0.05   ~ "*",
  TRUE ~ "ns"
)

# 按相关性排序
df$Cell <- factor(df$Cell,
                  levels = rev(unique(df$Cell)))

# 颜色（自定义）
my.col <- c("#3C5488","#91D1C2","#F7F7F7",
            "#F39B7F","#DC0000")

# PDF
pdf("04.correlation_lollipop.pdf",
    width = 15,
    height = 5)

ggplot(df,
       aes(x = cor,
           y = Cell,
           color = cor)) +
  
  # 棒棒糖线
  geom_segment(aes(x = 0,
                   xend = cor,
                   y = Cell,
                   yend = Cell),
               linewidth = 1.2,
               alpha = 0.8) +
  
  # 圆点
  geom_point(aes(size = abs(cor)),
             shape = 16) +
  
  # 显著性
  geom_text(aes(x = 1.08,
                label = sig),
            size = 4.5,
            color = "black") +
  
  # 分面
  facet_wrap(~Gene,
             nrow = 1,
             scales = "free_y") +
  
  scale_color_gradientn(
    colors = my.col,
    limits = c(-1,1)
  ) +
  
  scale_size_continuous(
    range = c(3,8)
  ) +
  
  theme_bw() +
  
  theme(
    strip.background = element_rect(fill = "white"),
    strip.text = element_text(size = 12,
                              face = "bold"),
    
    axis.text.x = element_text(size = 10,
                               face = "bold"),
    
    axis.text.y = element_text(size = 10,
                               face = "bold"),
    
    axis.title = element_text(size = 12,
                              face = "bold"),
    
    panel.grid.major.y = element_blank(),
    
    panel.grid.minor = element_blank(),
    
    legend.position = "right"
  ) +
  
  labs(x = "Spearman correlation",
       y = NULL,
       color = "Correlation",
       size = "|Correlation|")

dev.off()



# PNG
png("04.correlation_lollipop.png",
    width = 15,
    height = 5,
    units = "in",
    res = 300,
    bg = "white")

ggplot(df,
       aes(x = cor,
           y = Cell,
           color = cor)) +
  
  geom_segment(aes(x = 0,
                   xend = cor,
                   y = Cell,
                   yend = Cell),
               linewidth = 1.2,
               alpha = 0.8) +
  
  geom_point(aes(size = abs(cor)),
             shape = 16) +
  
  geom_text(aes(x = 1.08,
                label = sig),
            size = 4.5,
            color = "black") +
  
  facet_wrap(~Gene,
             nrow = 1,
             scales = "free_y") +
  
  scale_color_gradientn(
    colors = my.col,
    limits = c(-1,1)
  ) +
  
  scale_size_continuous(
    range = c(3,8)
  ) +
  
  theme_bw() +
  
  theme(
    strip.background = element_rect(fill = "white"),
    
    strip.text = element_text(size = 12,
                              face = "bold"),
    
    axis.text.x = element_text(size = 10,
                               face = "bold"),
    
    axis.text.y = element_text(size = 10,
                               face = "bold"),
    
    axis.title = element_text(size = 12,
                              face = "bold"),
    
    panel.grid.major.y = element_blank(),
    
    panel.grid.minor = element_blank(),
    
    legend.position = "right"
  ) +
  
  labs(x = "Spearman correlation",
       y = NULL,
       color = "Correlation",
       size = "|Correlation|")

dev.off()

