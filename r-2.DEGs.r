rm(list = ls())
setwd('/home/data/project/56.LZPJ-1003-6/')
file.dir = '02_DEGs'
if (! dir.exists(file.dir)){
  dir.create(file.dir)
}
setwd(file.dir)

library(magrittr)
library(stringr)
library(limma)
df = read.csv('../00_rawdata/dat.GSE9750.csv',row.names = 1) 
df.group = read.csv('../00_rawdata/group.GSE9750.csv')
df = df[,df.group$sample]
table(df.group$group)
boxplot(df)
df.group$group <- ifelse(df.group$group == 'Normal','Normal','CC')

df.group$group = factor(df.group$group, levels = c("Normal", "CC"))
design.mat = cbind(Normal = ifelse(df.group$group == "Normal", 1, 0), 
                   CC = ifelse(df.group$group == "Normal", 0, 1))

contrast.mat = makeContrasts(contrasts="CC-Normal", levels=design.mat)
fit = lmFit(df, design.mat)
fit = contrasts.fit(fit, contrast.mat)
fit = eBayes(fit)
fit = topTable(fit, coef = 1, number = Inf, adjust.method = "fdr")
DEG=na.omit(fit)
logFC_cutoff <- 2
DEG$change = as.factor(
  ifelse(DEG$adj.P.Val <0.05 & abs(DEG$logFC) > logFC_cutoff,
         ifelse(DEG$logFC > logFC_cutoff ,'UP','DOWN'),'NOT')
)
sig_diff <- subset(DEG,
                   DEG$adj.P.Val < 0.05 & abs(DEG$logFC) > logFC_cutoff)

dim(DEG)
dim(sig_diff)
summary(sig_diff$change) 
write.csv(DEG,file = "DEG_all.csv",row.names = T)
write.csv(sig_diff,file = "DEG_sig.csv",row.names = T)


library(ggthemes)
library(RColorBrewer)
library(scales)
library(ggrepel)
library(ggplot2)
library(ggrepel)
library(ggthemes)

dat_rep <- DEG[rownames(DEG) %in%
                 rownames(rbind(
                   head(sig_diff[order(sig_diff$logFC, decreasing = TRUE),], 10),
                   head(sig_diff[order(sig_diff$logFC, decreasing = FALSE),], 10)
                 )),]

volcano_plot <- ggplot(DEG, aes(x = logFC, y = -log10(adj.P.Val), color = change)) +
  geom_point(size = 2.5, alpha = 0.6) +
  scale_color_manual(values = c("#7A9DB3", "gray80", "#C27C88")) +
  geom_vline(xintercept = c(-2, 2), linetype = "dashed", color = "black") +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "black") +
  geom_text_repel(data = dat_rep, aes(label = rownames(dat_rep)), 
                  size = 4, max.overlaps = 30,
                  box.padding = 0.5, point.padding = 0.4, 
                  segment.color = "gray30") +
  labs(x = "log2(Fold Change)", y = "-log10(adjusted P-value)",title = 'Differential Expression Volcano Plot:GSE9750') +
  theme_few(base_size = 14) +
  theme(legend.position = "top",
        legend.title = element_blank(),
        axis.text = element_text(color = "black"),
        axis.title = element_text(face = "bold"))

volcano_plot

ggsave('01.volcano.png', volcano_plot, width = 8, height = 6, units = 'in', dpi = 300)
ggsave('01.volcano.pdf', volcano_plot, width = 8, height = 6)

