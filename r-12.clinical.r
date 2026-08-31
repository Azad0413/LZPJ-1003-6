rm(list = ls())
setwd('/home/data/project/56.LZPJ-1003-6/')
file.dir = '12_clinical'
if (! dir.exists(file.dir)){
  dir.create(file.dir)
}
setwd(file.dir)

library(readr)
group <- read.delim2('../08_risk/risk.xls')
survival<-read.csv('../00_rawdata/survival.tcga.csv')
phenotype<-read_tsv(file ='/home/data/t210508/files/database/TCGAphenotype/TCGA-CESC.clinical.tsv.gz')
train_phenotype<-data.frame(sample=phenotype$sample,
                            Age=phenotype$age_at_index.demographic,
                            # Gender=phenotype$gender.demographic,
                            # Grade=phenotype$tumor_grade.diagnoses,
                            Stage=phenotype$figo_stage.diagnoses,
                            T.stage=phenotype$ajcc_pathologic_t.diagnoses,
                            N.stage=phenotype$ajcc_pathologic_n.diagnoses,
                            M.stage=phenotype$ajcc_pathologic_m.diagnoses)

train_phenotype<-merge(train_phenotype,survival,by='sample')
train_phenotype2<-train_phenotype
train_phenotype2$OS<-as.numeric(train_phenotype2$OS)
train_phenotype2$OS.time<-as.numeric(train_phenotype2$OS.time)

table(train_phenotype2$T.stage)
train_phenotype2$T.stage<-gsub('a1','',train_phenotype2$T.stage)
train_phenotype2$T.stage<-gsub('a2','',train_phenotype2$T.stage)
train_phenotype2$T.stage<-gsub('a','',train_phenotype2$T.stage)
train_phenotype2$T.stage<-gsub('b1','',train_phenotype2$T.stage)
train_phenotype2$T.stage<-gsub('b2','',train_phenotype2$T.stage)
train_phenotype2$T.stage<-gsub('b','',train_phenotype2$T.stage)
train_phenotype2$T.stage<-gsub('Tis',NA,train_phenotype2$T.stage)
train_phenotype2$T.stage<-gsub('TX',NA,train_phenotype2$T.stage)

table(train_phenotype2$N.stage)
train_phenotype2$N.stage<-gsub('NX',NA,train_phenotype2$N.stage)

table(train_phenotype2$M.stage)
train_phenotype2$M.stage<-gsub('MX',NA,train_phenotype2$M.stage)

table(train_phenotype2$Stage)
train_phenotype2$Stage<-gsub('A','',train_phenotype2$Stage)
train_phenotype2$Stage<-gsub('B','',train_phenotype2$Stage)
train_phenotype2$Stage<-gsub('1','',train_phenotype2$Stage)
train_phenotype2$Stage<-gsub('2','',train_phenotype2$Stage)
train_phenotype2$Stage<-gsub('IV','4',train_phenotype2$Stage)
train_phenotype2$Stage<-gsub('III','3',train_phenotype2$Stage)
train_phenotype2$Stage<-gsub('II','2',train_phenotype2$Stage)
train_phenotype2$Stage<-gsub('I','1',train_phenotype2$Stage)

table(train_phenotype2$Age)
median(train_phenotype2$Age)
train_phenotype2$AgeGroup <- ifelse(train_phenotype2$Age>35,'>35','<=35')

table(train_phenotype2$AgeGroup)

library(tidyverse)
colnames(train_phenotype2)
colnames(train_phenotype2)[1]<-'id'
risk<-read.csv('../08_risk/risk.xls',sep = '\t')
sub_risk <- subset(risk, select = c(id, riskScore))
colnames(sub_risk) <- c('id','riskScore')
train_phenotype3 <- merge(sub_risk,
                          train_phenotype2,
                          by = "id")
train_phenotype3$Group<-ifelse(train_phenotype3$riskScore>median(train_phenotype3$riskScore),'High risk','Low risk')

write.csv(train_phenotype3,file = "clinical_risk.csv",row.names = F,quote = F)
train_phenotype3$Stage <- factor(train_phenotype3$Stage,levels = c('Stage 1','Stage 2','Stage 3','Stage 4'))
train_phenotype3$N.stage <- factor(train_phenotype3$N.stage,levels = c('N0','N1'))
train_phenotype3$T.stage <- factor(train_phenotype3$T.stage,levels = c('T1','T2','T3','T4'))
train_phenotype3$AgeGroup <- factor(train_phenotype3$AgeGroup,levels = c('<=35','>35'))
plot_feature_vs_riskscore <- function(feature, feature_name, data, risk_score_col = 'riskScore') {
  # 创建数据框
  feature_data <- data.frame(Score = data[[risk_score_col]],
                             feature = factor(data[[feature]])) %>% na.omit()
  
  # 根据组数选择检验方法
  test_method <- if (length(unique(feature_data$feature)) == 2) {
    "wilcox.test"  # 2组使用wilcoxon检验
  } else {
    "kruskal.test"  # 2组以上使用Kruskal-Wallis检验
  }
  
  # 绘制小提琴图与箱线图
  feature_plot <- ggplot(feature_data, aes(x = feature, y = Score, fill = feature)) + 
    geom_violin(trim = F, color = "black", aes(fill = feature)) +  # 绘制小提琴图并上色
    stat_boxplot(geom = "errorbar", 
                 width = 0.1, 
                 position = position_dodge(0.9)) + 
    geom_boxplot(width = 0.4, 
                 position = position_dodge(0.9), 
                 outlier.shape = NA, 
                 fill = 'white') +  # 绘制箱线图，保持空白（无填充色）
    scale_fill_manual(values = c("#7A9DB3", '#C27C88',"#E29E8A", '#B2A1A1'), name = "Group") + 
    scale_color_brewer(palette = 'Set2') + 
    labs(title = feature_name, x = "", y = "Risk score", size = 20) + 
    stat_compare_means(
      method = test_method,  # 直接通过 method 参数传递检验方法
      aes(group = feature, label = paste("p =", ..p.format..)),  # 显示p值
      label.x = 1.2, label.y = 2.2) +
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
    guides(fill = 'none') 
  
  return(feature_plot)
}
library(patchwork)
# 对多个临床特征进行分析
clinical_features <- c("AgeGroup", "T.stage", "N.stage", "M.stage")
clinical_plots <- lapply(clinical_features, function(feature) {
  plot_feature_vs_riskscore(feature = feature, feature_name = feature, data = train_phenotype3)
})

# 将所有图整合到一个页面
all_clinical_index <- wrap_plots(clinical_plots, ncol = 4) &
  theme_bw() &
  theme(legend.title = element_blank(),
        legend.position = "top",
        legend.text = element_text(face = "bold"),
        plot.title = element_text(hjust = 0.5, face = "bold"),
        panel.grid = element_blank(),
        axis.title = element_text(face = "bold"),
        axis.text = element_text(face = "bold", size = 12), 
        axis.text.x = element_text(angle = 45, hjust = 1, colour = "black", face = "bold", size = 12))
all_clinical_index
# 保存图像
ggsave(filename = '01.clinical.pdf', all_clinical_index, width = 10, height = 4)
ggsave(filename = '01.clinical.png', all_clinical_index, width = 10, height = 4, units = 'in', dpi = 600)


## 不同临床特征基因表达差异--------
dat <- read.csv('../00_rawdata/dat.fpkm.tcga.csv',row.names = 1,check.names = F)
hubgene <- read.csv('../07_Lasso/lasso_genes.csv',header = F)
hubdat <- dat[hubgene$V1,]
hubdat <- log2(hubdat + 1)
hubdat <- as.data.frame(t(hubdat))
hubdat$id <- rownames(hubdat)
train_phenotype3 <- merge(hubdat,train_phenotype3,by = 'id')
# 定义一个函数来绘制基因表达与临床特征的差异图
plot_feature_vs_gene_expression <- function(gene, gene_name, data, clinical_features) {
  feature_plots <- list()  # 用于存储不同临床特征的图形
  
  # 遍历每个临床特征
  for (feature in clinical_features) {
    # 创建数据框
    gene_data <- data.frame(Expression = data[[gene]],
                            feature = factor(data[[feature]])) %>% na.omit()
    
    # 根据组数选择检验方法
    test_method <- if (length(unique(gene_data$feature)) == 2) {
      "wilcox.test"  # 2组使用wilcoxon检验
    } else {
      "kruskal.test"  # 2组以上使用Kruskal-Wallis检验
    }
    
    # 绘制小提琴图与箱线图
    feature_plot <- ggplot(gene_data, aes(x = feature, y = Expression, fill = feature)) + 
      geom_violin(trim = F, color = "black", aes(fill = feature)) +  # 绘制小提琴图并上色
      stat_boxplot(geom = "errorbar", 
                   width = 0.1, 
                   position = position_dodge(0.9)) + 
      geom_boxplot(width = 0.4, 
                   position = position_dodge(0.9), 
                   outlier.shape = NA, 
                   fill = 'white') +  # 绘制箱线图，保持空白（无填充色）
      scale_fill_manual(values = c("#7A9DB3", '#C27C88',"#E29E8A", '#B2A1A1'), name = "Group") + 
      scale_color_brewer(palette = 'Set2') + 
      labs(title = paste(gene_name, "Expression -", feature), x = "", y = "Gene Expression") + 
      stat_compare_means(
        method = test_method,  # 直接通过 method 参数传递检验方法
        aes(group = feature, label = paste("p =", ..p.format..)),  # 显示p值
        label.x = 1.2, label.y = max(gene_data$Expression + 0.5)) +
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
      guides(fill = 'none') 
    
    feature_plots[[feature]] <- feature_plot  # 保存每个特征的图
  }
  
  # 整合所有临床特征的图到一张图中
  all_feature_plot <- wrap_plots(feature_plots, ncol = 4) &
    theme_bw() &
    theme(legend.title = element_blank(),
          legend.position = "top",
          legend.text = element_text(face = "bold"),
          plot.title = element_text(hjust = 0.5, face = "bold"),
          panel.grid = element_blank(),
          axis.title = element_text(face = "bold"),
          axis.text = element_text(face = "bold", size = 12), 
          axis.text.x = element_text(angle = 45, hjust = 1, colour = "black", face = "bold", size = 12))
  
  return(all_feature_plot)
}

# 对每个基因生成图形
genes <- colnames(hubdat)[-ncol(hubdat)]  # 获取基因列名
clinical_features <- c("AgeGroup", "T.stage", "N.stage", "M.stage")
gene_plots <- list()

for (gene in genes) {
  gene_plot <- plot_feature_vs_gene_expression(gene = gene, 
                                               gene_name = gene, 
                                               data = train_phenotype3, 
                                               clinical_features = clinical_features)
  gene_plots[[gene]] <- gene_plot
}
# 保存每个基因的图，文件从 02 开始编号
start_index <- 2  # 起始序号

for (i in seq_along(genes)) {
  gene <- genes[i]
  index <- sprintf("%02d", start_index + i - 1)  # 格式化序号，补零
  ggsave(filename = paste0(index, '_gene_expression_vs_clinical_', gene, '.pdf'), 
         plot = gene_plots[[gene]], width = 14, height = 5)
  ggsave(filename = paste0(index, '_gene_expression_vs_clinical_', gene, '.png'), 
         plot = gene_plots[[gene]], width = 14, height = 5, units = 'in', dpi = 600)
}

