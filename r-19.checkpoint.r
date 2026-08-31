rm(list = ls())
setwd('/home/data/project/56.LZPJ-1003-6/')
file.dir = '19_Checkpoint'
if (! dir.exists(file.dir)){
  dir.create(file.dir)
}
setwd(file.dir)
dat <- read.csv('../00_rawdata/dat.fpkm.tcga.csv',row.names = 1,check.names = F)
dat <- log2(dat + 1)
group <- read.csv('../12_clinical/clinical_risk.csv') 
dat <- dat[,group$id]
table(group$Group)
control.sample <- group$id[which(group$Group== 'Low risk')]
##抑制型和激活型免疫检查点------
checkpoint <- data.frame(symbol = c('ADORA2A','ARG1','BTLA','CD274','CD276','CTLA4','EDNRB','HAVCR2','IDO1','IL10','IL13','IL14','KIR2DL1','LAG3','PDCD1','SLAMF7','TGFB1','TIGIT','VEGFA','VEGFB','VTCN1',
                                    'BTN3A1','BTN3A2','CCL5','CD27','CD28','CD40','CD40LG','CD70','CD80','CX3CL1','CXCL10','CXCL9','ENTPD1','HMGB1','ICAM1','ICOS','ICOSLG','IFNA1','IFNA2','IFNG','IL12A',
                                    'IL1A','IL1B','IL2','IL2RA','ITGB2','SELP','TLR4','TNF','TNFRSF14','TNFRSF18','TNFRSF4','TNFRSF9','TNFSF4','TNFSF9'),
                         Type = c(rep('Inhibitory',21),rep('Stimulatory',35)))
write.csv(checkpoint,file = 'checkpoint.csv',row.names = F,quote = F)
check.dat <- dat[checkpoint$symbol,] %>% na.omit()
##加小提琴图
violin.dat <- check.dat %>% as.data.frame()
violin.dat$Symbol<-rownames(violin.dat)
violin.dat<-gather(violin.dat,
                   key = sample,
                   value = score,
                   -c("Symbol"))

## 样本分组
violin.dat$Group <- group$Group[match(violin.dat$sample,group$id)]
violin.dat$Group <- factor(violin.dat$Group,levels = c('Low risk','High risk'))
table(violin.dat$Group)
# 1. 合并 Type 信息
violin.dat <- left_join(violin.dat, checkpoint, by = c("Symbol" = "symbol"))

# 2. 分别进行检验
library(rstatix)

stat.inhibitory <- violin.dat %>%
  filter(Type == "Inhibitory") %>%
  group_by(Symbol) %>%
  wilcox_test(score ~ Group) %>%
  adjust_pvalue(method = "fdr") %>%
  mutate(Type = "Inhibitory")

stat.stimulatory <- violin.dat %>%
  filter(Type == "Stimulatory") %>%
  group_by(Symbol) %>%
  wilcox_test(score ~ Group) %>%
  adjust_pvalue(method = "fdr") %>%
  mutate(Type = "Stimulatory")

# 3. 合并检验结果
stat.all <- bind_rows(stat.inhibitory, stat.stimulatory)
write.csv(stat.all,file = 'res.checkpoint.wilcox.csv',row.names = F,quote = F)
# 4. 提取显著差异的基因
de.res <- stat.all %>% filter(p.adj < 0.05)
length(unique(de.res$Symbol))  # 显著的 Symbol 数目
table(de.res$Type)  # 各类型中显著的数量

# 5. 只保留显著的基因用于可视化
violin.plotdata <- violin.dat %>% filter(Symbol %in% de.res$Symbol)

# 6. 绘图：使用 facet_wrap 分面展示
p2 <- ggplot(violin.plotdata, aes(x = Symbol, y = score, fill = Group)) +
  stat_boxplot(geom = "errorbar", width = 0.15, position = position_dodge(0.75)) +
  geom_boxplot(width = 0.55, position = position_dodge(0.75), outlier.shape = NA,
               color = "black", linewidth = 0.4) +
  geom_jitter(shape = 21, size = 1.2, stroke = 0.2, color = "black",
              position = position_jitterdodge(jitter.width = 0.25, dodge.width = 0.75),
              alpha = 0.8) +
  stat_compare_means(aes(group = Group), label = "p.signif", hide.ns = TRUE, method = "wilcox.test") +
  scale_fill_manual(values = c("#7294D4", "#E07B91")) +
  labs(x = "", y = "Expression") +
  facet_wrap(~Type, scales = "free",nrow = 1) +  # 按类型分面展示
  theme_bw(base_size = 12) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, face = "bold", size = 10),
    axis.text.y = element_text(size = 11),
    axis.title.x = element_text(size = 14, face = "bold"),
    axis.title.y = element_text(size = 14, face = "bold"),
    legend.position = "top",
    legend.title = element_blank(),
    legend.text = element_text(face = "bold", size = 11),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    panel.border = element_rect(color = "black", size = 0.5)
  )

p2

# 7. 保存图像
ggsave("01.Checkpoint_SplitByType.pdf", p2, width = 9, height = 5)
ggsave("01.Checkpoint_SplitByType.png", p2, width = 9, height = 5, units = 'in', dpi = 300, bg = 'white')
