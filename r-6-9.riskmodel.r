rm(list = ls())
setwd('/home/data/project/56.LZPJ-1003-6/')
file.dir = '06_unicox'
if (! dir.exists(file.dir)){
  dir.create(file.dir)
}
setwd(file.dir)

library(readxl)
library(readr)
library(tidyverse)
survival<-read.csv('../00_rawdata/survival.tcga.csv')
dat.tcga<-read.csv("../00_rawdata/dat.fpkm.tcga.csv", row.names = 1,check.names = F)
range(dat.tcga)
dat.tcga <- log2(dat.tcga + 1)
library(caret)
set.seed(315)      
folds <- createFolds(y=survival$OS ,k=10)   ###分成10份

##训练集
fpkms_test <- dat.tcga[,c(folds[[1]],folds[[2]],folds[[3]])]    
fpkms_train <- dat.tcga[,-c(folds[[1]],folds[[2]],folds[[3]])]  
write.csv(fpkms_test,file = '../00_rawdata/tcga_test.csv')
write.csv(fpkms_train,file = '../00_rawdata/tcga_train.csv')

survival_test<-survival[which(survival$sample %in% colnames(fpkms_test)),]

survival_train<-survival[which(survival$sample %in% colnames(fpkms_train)),]

hubgene<-read.csv('../03_candigene/candigene.csv')
train_dat<-t(fpkms_train)
train_dat<-as.data.frame(train_dat)
train_dat<-train_dat[,colnames(train_dat)%in%hubgene$symbol,]
train_dat$sample<-rownames(train_dat)
train_dat<-merge(survival_train,train_dat,by='sample')
train_dat<-column_to_rownames(train_dat,var = 'sample')
train_data<-train_dat
### 单因素cox
library(survival)
library(survminer)
colnames_sum <- colnames(train_data)
colnames_sum <- gsub("-","_",colnames_sum)
colnames_sum <- gsub(" ","_",colnames_sum)
colnames(train_data) <- colnames_sum

covariates <- colnames_sum[-which(colnames_sum %in% c("OS", "OS.time"))]
univ_formulas <- sapply(covariates,
                        function(x) as.formula(paste("Surv(OS.time, OS)~", x))) 
univ_models <- lapply(univ_formulas,
                      function(x) {coxph(x, data = train_data)})

univ_cox_zph <- lapply(univ_models,
                       function(x) {
                         y <- cox.zph(x)
                         #获取p值
                         p<-y$table[-nrow(y$table),][3]
                         chisq <- y$table[-nrow(y$table),][1]
                         df <- y$table[-nrow(y$table),][2]
                         res<-c(chisq,df,p)
                         names(res)<-c("chisq","df","p")
                         return(res)
                       })
univ_cox_zph <- t(as.data.frame(univ_cox_zph, check.names = FALSE))
univ_cox_zph <- as.data.frame(univ_cox_zph)
univ_cox_zph <- rownames(univ_cox_zph)[univ_cox_zph$p>0.05]

univ_results <- lapply(univ_models,
                       function(x){ 
                         x <- summary(x)
                         #获取p值
                         p.value<-signif(x$wald["pvalue"], digits=3)
                         #获取HR
                         HR <-signif(x$coef[2], digits=3);
                         #获取95%置信区间
                         HR.confint.lower <- signif(x$conf.int[,"lower .95"],3)
                         HR.confint.upper <- signif(x$conf.int[,"upper .95"],3)
                         HR <- paste0(HR, " (", 
                                      HR.confint.lower, "-", 
                                      HR.confint.upper, ")")
                         res<-c(p.value,HR)
                         names(res)<-c("p.value","HR (95% CI for HR)")
                         return(res)
                       })

res_mod <- t(as.data.frame(univ_results, check.names = FALSE))
res_mod <- as.data.frame(res_mod)

res_results_0.05 <- res_mod[which(as.numeric(res_mod$p.value) < 0.05),]
res_results_0.05 <- na.omit(res_results_0.05)
write.table(res_results_0.05,
            file = "univariate_cox_result_0.05.xls",
            quote = F,
            sep = '\t',
            row.names = T)
dim(res_results_0.05)
library(tidyr)
res_results_0.05_2 <- separate(res_results_0.05, "HR (95% CI for HR)",
                               into = c("HR", "HR.95L", "HR.95H"),
                               sep = " ")
res_results_0.05_2 <- separate(res_results_0.05_2, "HR.95L",
                               into = c("HR.95L", "HR.95H"),
                               sep = "\\-")
res_results_0.05_2$HR.95L <- gsub("\\(", "", res_results_0.05_2$HR.95L)
res_results_0.05_2$HR.95H <- gsub("\\)", "", res_results_0.05_2$HR.95H)

res_results_0.05_2[,1:ncol(res_results_0.05_2)] <- as.numeric(unlist(res_results_0.05_2[,1:ncol(res_results_0.05_2)]))
res_results_0.05_2 <- res_results_0.05_2[order(res_results_0.05_2$HR),]
library(forestplot)
library(grid)

# 格式化HR字符串
hz <- paste0(
  sprintf("%.2f", res_results_0.05_2$HR), " (",
  sprintf("%.2f", res_results_0.05_2$HR.95L), "-",
  sprintf("%.2f", res_results_0.05_2$HR.95H), ")"
)

# 表格文本
tabletext <- cbind(
  c("Gene", rownames(res_results_0.05_2)),
  c("p value", ifelse(res_results_0.05_2$p.value < 0.001, "<0.001", sprintf("%.3f", res_results_0.05_2$p.value))),
  c("Hazard Ratio (95% CI)", hz)
)
# 构造 horizontal 分界线
line_list <- list(
  "1" = gpar(lwd = 1.5, col = "black")
)
line_list[[as.character(nrow(res_results_0.05_2) + 2)]] <- gpar(lwd = 1.5, col = "black")
pdf(file = "01.univariate_cox_forest.pdf", height = 4, width = 8, onefile = F)
forestplot(
  labeltext = tabletext,
  mean = c(NA, res_results_0.05_2$HR),
  lower = c(NA, res_results_0.05_2$HR.95L),
  upper = c(NA, res_results_0.05_2$HR.95H),
  is.summary = c(TRUE, rep(FALSE, nrow(res_results_0.05_2))),
  boxsize = 0.2,
  graph.pos = 3,
  graphwidth = unit(0.35, "npc"),
  lineheight = unit(0.7, "cm"),
  col = fpColors(box = "#C27C88", line = "#7A9DB3", zero = "gray50"),
  zero = 1,
  lwd.ci = 2.5,
  ci.vertices = TRUE,
  ci.vertices.height = 0.08,
  xticks = c(seq(0,2,0.5)),
  lwd.xaxis = 1,
  colgap = unit(6, "mm"),
  txt_gp = fpTxtGp(
    label = gpar(fontfamily = "", cex = 1),
    ticks = gpar(cex = 0.8, fontface = "bold"),
    xlab = gpar(cex = 1, fontface = "bold")
  ),
  xlab = "Hazard Ratio",
  grid = TRUE,
  hrzl_lines = line_list
)
dev.off()

png(file = "01.univariate_cox_forest.png", height = 4, width = 8, units = 'in',res = 300,bg = 'white')
forestplot(
  labeltext = tabletext,
  mean = c(NA, res_results_0.05_2$HR),
  lower = c(NA, res_results_0.05_2$HR.95L),
  upper = c(NA, res_results_0.05_2$HR.95H),
  is.summary = c(TRUE, rep(FALSE, nrow(res_results_0.05_2))),
  boxsize = 0.2,
  graph.pos = 3,
  graphwidth = unit(0.35, "npc"),
  lineheight = unit(0.7, "cm"),
  col = fpColors(box = "#C27C88", line = "#7A9DB3", zero = "gray50"),
  zero = 1,
  lwd.ci = 2.5,
  ci.vertices = TRUE,
  ci.vertices.height = 0.08,
  xticks = c(seq(0,1,0.5)),
  lwd.xaxis = 1,
  colgap = unit(6, "mm"),
  txt_gp = fpTxtGp(
    label = gpar(fontfamily = "", cex = 1),
    ticks = gpar(cex = 0.8, fontface = "bold"),
    xlab = gpar(cex = 1, fontface = "bold")
  ),
  xlab = "Hazard Ratio",
  grid = TRUE,
  hrzl_lines = line_list
)
dev.off()

## 04-2 Lasso回归-----
setwd("/home/data/project/56.LZPJ-1003-6/")
if (! dir.exists("./07_Lasso")){
  dir.create("./07_Lasso")
}
setwd("./07_Lasso")
library(glmnet)
library(reshape2)
library(IOBR)
x_all <- subset(train_data, select = -c(OS, OS.time))
x_all <- x_all[,rownames(res_results_0.05)]
y_all <- subset(train_data, select = c(OS, OS.time))

# 拟合模型
fit <- glmnet(as.matrix(x_all), Surv(y_all$OS.time,y_all$OS), 
              family = "cox") 
set.seed(123)
#
{
  cvfit = cv.glmnet(as.matrix(x_all),
                    Surv(y_all$OS.time,y_all$OS),nfold=10,
                    family = "cox") 
  cv_data <- data.frame(
    log_lambda = log(cvfit$lambda),
    cvm = cvfit$cvm,
    cvup = cvfit$cvup,
    cvlo = cvfit$cvlo
  )
  # 提取最小 lambda 对应的 log 值和误差值
  lambda_min_log <- log(cvfit$lambda.min)
  lambda_min_cvm <- cvfit$cvm[which(cvfit$lambda == cvfit$lambda.min)]
  
  # 绘图
  cv_plot <- ggplot(cv_data, aes(x = log_lambda, y = cvm)) +
    geom_errorbar(aes(ymin = cvlo, ymax = cvup), width = 0.2, color = "grey50") +
    geom_point(size = 2, color = "#104680") +
    geom_vline(xintercept = lambda_min_log, linetype = "dashed", color = "#ba2f7b") +
    geom_vline(xintercept = log(cvfit$lambda.1se), linetype = "dashed", color = "#0f59a4") +
    # 添加注释文字（横向偏移一点点，防止重叠）
    annotate("text",
             x = lambda_min_log + 0.2,
             y = lambda_min_cvm,
             label = paste0("Min lambda:\n", cvfit$lambda.min),
             hjust = 0,
             vjust = -0.5,
             size = 4,
             color = "#ba2f7b") +
    labs(title = "LASSO Cross Validation Curve",
         x = "log(Lambda)",
         y = "Mean Cross-Validated Error") +
    theme_minimal(base_size = 14)
  cv_plot
  ggsave("01.lasso.CV.png", cv_plot, width = 7, height = 6, dpi = 300,bg = 'white')
  ggsave("01.lasso.CV.pdf", cv_plot, width = 7, height = 6)
  
  library(broom)
  
  # 提取系数矩阵
  df_coef <- as.data.frame(as.matrix(cvfit$glmnet.fit$beta))
  df_coef$gene <- rownames(df_coef)
  
  # 变长格式 + 添加 Lambda
  df_long <- melt(df_coef, id.vars = "gene", variable.name = "Lambda_Index", value.name = "Coefficient")
  df_long$Lambda <- rep(log(cvfit$glmnet.fit$lambda), each = nrow(df_coef))
  
  beta_min <- as.matrix(coef(cvfit, s = "lambda.min"))
  
  # 转换成数据框并过滤非零系数
  beta_df <- data.frame(
    gene = rownames(beta_min),
    coef = as.numeric(beta_min)
  )
  beta_df <- beta_df[beta_df$coef != 0, ]
  
  # 添加文本标签列（基因名 + 系数）
  beta_df$label <- round(beta_df$coef, 8)
  cols <- palettes(category = "random", 22, show_col = F)
  # 画图
  coef_plot <- ggplot(df_long, aes(x = Lambda, y = Coefficient, color = gene)) +
    geom_line(size = 1) +
    geom_vline(xintercept = log(cvfit$lambda.min), linetype = "dashed", color = "red") +
    geom_point(data = beta_df, aes(x = log(cvfit$lambda.min), y = coef, color = gene),
               size = 2, inherit.aes = FALSE) +
    geom_text(data = beta_df, aes(x = log(cvfit$lambda.min), y = coef, label = label),
              hjust = -0.3, vjust = 0.3, size = 3.5, inherit.aes = F) +
    labs(title = "LASSO Coefficient Paths by Gene",
         x = "log(Lambda)",
         y = "Coefficient") +
    scale_color_manual(values = cols) +
    theme_minimal(base_size = 14) +
    theme(legend.position = "right") +
    guides(color = guide_legend(ncol = 1))
  coef_plot
  ggsave("02.lasso.Coef.png", coef_plot, width = 7, height =5, dpi = 300,units = 'in',bg = 'white')
  ggsave("02.lasso.Coef.pdf", coef_plot, width = 7, height = 5)
  
  coef.min = coef(cvfit, s = "lambda.min")  ## lambda.min & lambda.1se 取一个
  # coef.min = coef(cvfit, s = "lambda.1se")  ## lambda.min & lambda.1se 取一个
  cvfit$lambda.min
  # 找出那些回归系数没有被惩罚为0的
  active.min = which(coef.min@i != 0)
  
  coef.min
  
  # 提取基因名称
  lasso_geneids <- coef.min@Dimnames[[1]][coef.min@i+1]
  lasso_geneids
}

write(lasso_geneids, "lasso_genes.csv")

str(beta_df)
cols
p <- ggplot(beta_df, aes(x = reorder(gene, coef), y = coef, fill = coef > 0)) +
  geom_col(width = 0.6) +
  coord_flip() +  # 横向展示更清晰
  scale_fill_manual(values = c("TRUE" = "#b5aa0f", "FALSE" = "#7ba39d")) +
  geom_text(aes(label = round(coef, 3))) +
  labs(x = "Gene", y = "Coefficient", title = "Gene Coefficient") +
  theme_bw() +
  theme(legend.position = "none")
p
ggsave("03.Coef.Bar.png", p, width = 5, height =3, dpi = 300,units = 'in',bg = 'white')
ggsave("03.Coef.Bar.pdf", p, width = 5, height =3)

# 05 风险模型的构建与验证------
setwd("/home/data/project/56.LZPJ-1003-6/")
if (! dir.exists("./08_risk")){
  dir.create("./08_risk")
}
setwd("./08_risk")
riskScore=predict(cvfit,newx = as.matrix(x_all),s=cvfit$lambda.min)
coef.min
riskScore<-as.numeric(riskScore)
class(riskScore)
coxGene=lasso_geneids
outCol=c("OS","OS.time",coxGene)
risk=as.vector(ifelse(riskScore>median(riskScore),0,1))
risk <- as.data.frame(c(cbind(id=rownames(cbind(train_data[,outCol],
                                                riskScore,
                                                risk)),
                              cbind(train_data[,outCol],
                                    riskScore,
                                    risk))))

write.table(risk,file = 'risk.xls',quote = F,row.names = F,sep = '\t')

library(ggplot2)
library(ggthemes)
# 柔和色调整
color_risk <- c("High Risk" = "#C49A9A", "Low Risk" = "#8FAFC4")

risk_dis <- ggplot(risk, aes(x = reorder(id, riskScore),
                             y = riskScore,
                             color = factor(risk, levels = c(0, 1), labels = c("High Risk", "Low Risk")))) +
  geom_point(size = 1.5, alpha = 0.7) +
  scale_color_manual(values = color_risk) + 
  scale_x_discrete(breaks = risk[order(risk$riskScore), ]$id[c(seq(1, 531, 50))],
                   labels = c(seq(0, 530, 50)),
                   expand = c(0.01, 0)) +
  geom_vline(xintercept = nrow(risk[risk$risk == 1, ]) + 0.5, linetype = 2, color = "gray40") +
  geom_hline(yintercept = median(risk$riskScore), linetype = 2, color = "gray40") +
  labs(x = "Patients (increasing score)",
       y = "Risk Score",
       title = "Train Cohort: Risk Score Distribution") +
  theme_bw(base_size = 12) +
  theme(
    plot.title = element_text(size = 16, face = "bold", hjust = 0.5),
    axis.text.x = element_text(angle = 0, size = 10),
    axis.text.y = element_text(size = 10),
    axis.title = element_text(size = 12),
    legend.title = element_blank(),
    legend.position = c(0.02, 0.95),
    legend.justification = c(0, 1),
    legend.background = element_rect(fill = alpha("white", 0.8), color = NA),
    panel.grid.minor = element_blank()
  )
risk_dis
ggsave("01.Train_Risk_Score_Distribution.pdf", risk_dis, width = 7, height = 5)
ggsave("01.Train_Risk_Score_Distribution.png", risk_dis, width = 7, height = 5, units = "in", dpi = 300)

color_os <- c("Dead" = "#C27C88", "Alive" = "#7A9DB3")

surv_stat <- ggplot(risk, aes(x = reorder(id, riskScore),
                              y = OS.time / 365,
                              color = factor(OS, levels = c(0, 1), labels = c("Alive", "Dead")))) +
  geom_point(size = 1.5, alpha = 0.7) +
  scale_color_manual(values = color_os) +
  scale_x_discrete(breaks = risk[order(risk$riskScore), ]$id[c(seq(1, 531, 50))],
                   labels = c(seq(0, 530, 50)),
                   expand = c(0.01, 0)) +
  ylim(0, 30) +
  geom_vline(xintercept = nrow(risk[risk$risk == 1, ]) + 0.5, linetype = 2, color = "gray40") +
  labs(x = "Patients (increasing risk score)",
       y = "Survival Time (Years)",
       title = "Train Cohort: OS State Distribution") +
  theme_bw(base_size = 12) +
  theme(
    plot.title = element_text(size = 16, face = "bold", hjust = 0.5),
    axis.text.x = element_text(angle = 0, size = 10),
    axis.text.y = element_text(size = 10),
    axis.title = element_text(size = 12),
    legend.title = element_blank(),
    legend.position = c(0.02, 0.95),
    legend.justification = c(0, 1),
    legend.background = element_rect(fill = alpha("white", 0.8), color = NA),
    panel.grid.minor = element_blank()
  )
surv_stat
ggsave("02.Train_survival_state_Distribution.pdf", surv_stat, width = 7, height = 5)
ggsave("02.Train_survival_state_Distribution.png", surv_stat, width = 7, height = 5, units = "in", dpi = 300)


## 05-2 KM曲线和ROC曲线------
kmfit<-survfit(Surv(OS.time, OS) ~ risk, data =  risk)
train_survival_median <- ggsurvplot(kmfit,
                                    pval = TRUE, 
                                    conf.int = T,
                                    legend.labs=c("High risk","Low risk" ),
                                    legend.title="Risk score",
                                    title="Train Cohort: KM Survival by Risk Group",
                                    font.main = c(15,"bold"),
                                    risk.table = TRUE, 
                                    risk.table.col = "strata", 
                                    linetype = "strata", 
                                    surv.median.line = "hv", 
                                    ggtheme = theme_bw(), 
                                    palette = c("#C27C88","#7A9DB3"))
train_survival_median
pdf(file = '03.Train_KM.pdf',width = 8,height = 6,onefile = F)
print(train_survival_median)
dev.off()
png(file = '03.Train_KM.png',width = 8,height = 6,units = 'in',res = 300)
print(train_survival_median)
dev.off()

library(timeROC)
result_timeROC <- timeROC(
  T = risk$OS.time,
  delta = risk$OS,
  marker = risk$riskScore,
  cause = 1,
  times = c(365, 1095,1825),
  iid = TRUE
)
df_timeROC <- data.frame(
  FP = c(result_timeROC$FP[,1], result_timeROC$FP[,2], result_timeROC$FP[,3]),
  TP = c(result_timeROC$TP[,1], result_timeROC$TP[,2], result_timeROC$TP[,3]),
  Time = factor(rep(c("1 years", "3 years", "5 years"), 
                    each = length(result_timeROC$FP[,1])))
)

# 提取 AUC 值（保留两位小数）
auc_vals <- round(result_timeROC$AUC, 2)

library(ggplot2)

# 自定义颜色
time_colors <- c("1 years"="#C27C88", "3 years"="#7A9DB3", "5 years"="#E29E8A")
# 绘制 ROC 曲线图
p <- ggplot(df_timeROC, aes(x = FP, y = TP, color = Time)) +
  geom_line(size = 1) +
  scale_color_manual(values = time_colors) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "grey") +
  labs(title = "Train Cohort: Time-dependent ROC Curve",
       x = "False Positive Rate", y = "True Positive Rate") +
  theme_bw(base_size = 14) +
  annotate("text", x=0.55, y=c(rev(seq(0.1,0.3,0.1))),
           label = paste0("AUC of ", names(time_colors), " = ", format(auc_vals, nsmall = 2)),
           hjust = 0)

p

ggsave('04.Train_ROC.png', p,width = 6, height = 5,units = 'in',dpi = 300,bg = 'white')
ggsave('04.Train_ROC.pdf', p,width = 6, height = 5)

### 表达热图----------
library(pheatmap)
library(ggplot2)
library(RColorBrewer)
library(gplots)
mul.dat<-dat.tcga[lasso_geneids,]
group_rt<-data.frame(sample=risk$id,group=risk$riskScore)
group_rt$group<-ifelse(group_rt$group>median(group_rt$group),'High risk','Low risk')
group_rt<-group_rt[order(group_rt$group),]
rt<-mul.dat[,group_rt$sample]
group_rt<-group_rt$group%>%as.data.frame()
colnames(group_rt)<-'group'
rownames(group_rt)<-colnames(rt)
x<-log2(rt+1)
ann_colors<-list(
  group = c('Low risk'="#7A9DB3",'High risk'="#C27C88"))
library(pheatmap)
pdf('05.heatmap.pdf',w=7,h=3)
pheatmap(mat=x,
         annotation_col = group_rt,
         color=colorRampPalette(c("#7A9DB3", "#F5F5F5", "#C27C88"))(50),
         #       annotation_row = annotation_raw,
         scale = "row",
         annotation_colors = ann_colors,
         fontsize = 12,
         show_colnames = F,
         cluster_cols = F,
         cluster_rows = T,
         annotation_names_row = F)
dev.off()
png('05.heatmap.png',w=7,h=3,units = 'in',res = 300,bg = 'white')
pheatmap(mat=x,
         annotation_col = group_rt,
         color=colorRampPalette(c("#7A9DB3", "#F5F5F5", "#C27C88"))(50),
         #       annotation_row = annotation_raw,
         scale = "row",
         annotation_colors = ann_colors,
         fontsize = 12,
         show_colnames = F,
         cluster_cols = F,
         cluster_rows = T,
         annotation_names_row = F)
dev.off()

## 05-3 三分组数据库验证（KM，年ROC）---------
setwd("/home/data/project/56.LZPJ-1003-6/")
if (! dir.exists("./09_Validation")){
  dir.create("./09_Validation")
}
setwd("./09_Validation")

dat.va <- fpkms_test
survival.va <- survival_test
range(dat.va)

test_data<-t(dat.va[,survival.va$sample])%>%as.data.frame() 
test_data$sample<-rownames(test_data)
test_data<-merge(survival.va,test_data,by='sample')
test_data<-column_to_rownames(test_data,var='sample')
lasso_geneids
allgene <- data.frame(colnames(test_data))
lasso_geneids%in%colnames(test_data)
test_data2<-test_data[,lasso_geneids] %>%na.omit()
test_data <- test_data[rownames(test_data)%in%rownames(test_data2),]
risk_out<-data.frame(test_data2)
risk_out$risk_out<-NA
risk_out$riskScore_out<-NA
cnt<-1

coef.min<-coef.min[lasso_geneids,]

while (cnt < length(rownames(test_data2))+1) {
  risk_out$riskScore_out[cnt]<-sum(coef.min*test_data2[cnt,])
  cnt = cnt + 1
}

dim(test_data2)
cnt<-1
while (cnt < length(rownames(test_data2))+1) {
  risk_out$risk_out[cnt]=as.vector(ifelse(risk_out$riskScore_out[cnt]>median(risk_out$riskScore_out),0,1))
  cnt = cnt + 1
}
riskScore_out<-as.numeric(risk_out$riskScore_out)

risk_out=as.vector(ifelse(riskScore_out>median(riskScore_out),0,1))
risk_out <- as.data.frame(c(cbind(id=rownames(cbind(test_data[,outCol],
                                                    riskScore_out,
                                                    risk_out)),
                                  cbind(test_data[,outCol],
                                        riskScore_out,
                                        risk_out))))
write.table(risk_out,file = 'risk_out.xls',quote = F,row.names = F,sep = '\t')

library(ggplot2)
library(ggthemes)
median(riskScore_out)
table(risk_out$risk_out)
risk_dis_out <- ggplot(risk_out, aes(x = reorder(id, riskScore_out),
                                  y = riskScore_out,
                                  color = factor(risk_out, levels = c(0, 1), labels = c("High Risk", "Low Risk")))) +
  geom_point(size = 1.5, alpha = 0.7) +
  scale_color_manual(values = color_risk) + 
  scale_x_discrete(breaks = risk_out[order(risk_out$riskScore_out), ]$id[c(seq(1,301,20))],
                   labels = c(seq(0, 300, 20)),
                   expand = c(0.01, 0)) +
  geom_vline(xintercept = nrow(risk_out[risk_out$risk_out == 1, ]) + 0.5, linetype = 2, color = "gray40") +
  geom_hline(yintercept = median(risk_out$riskScore_out), linetype = 2, color = "gray40") +
  labs(x = "Patients (increasing score)",
       y = "Risk Score",
       title = "Validation Cohort:Risk Score Distribution") +
  theme_bw(base_size = 12) +
  theme(
    plot.title = element_text(size = 16, face = "bold", hjust = 0.5),
    axis.text.x = element_text(angle = 0, size = 10),
    axis.text.y = element_text(size = 10),
    axis.title = element_text(size = 12),
    legend.title = element_blank(),
    legend.position = c(0.02, 0.95),
    legend.justification = c(0, 1),
    legend.background = element_rect(fill = alpha("white", 0.8), color = NA),
    panel.grid.minor = element_blank()
  )
risk_dis_out
ggsave(filename = '01.Test_Risk_Score_Distribution.pdf',risk_dis_out,w=7,h=5)
ggsave(filename = '01.Test_Risk_Score_Distribution.png',risk_dis_out,w=7,h=5,units = 'in',dpi = 300)
surv_stat_out <- color_os <- c("Dead" = "#C27C88", "Alive" = "#7A9DB3")

surv_stat_out <- ggplot(risk_out, aes(x = reorder(id, riskScore_out),
                              y = OS.time / 365,
                              color = factor(OS, levels = c(0, 1), labels = c("Alive", "Dead")))) +
  geom_point(size = 1.5, alpha = 0.7) +
  scale_color_manual(values = color_os) +
  scale_x_discrete(breaks = risk_out[order(risk_out$riskScore_out), ]$id[c(seq(1,301,20))],
                   labels = c(seq(0, 300, 20)),
                   expand = c(0.01, 0)) +
  ylim(0, 30) +
  geom_vline(xintercept = nrow(risk_out[risk_out$risk_out == 1, ]) + 0.5, linetype = 2, color = "gray40") +
  labs(x = "Patients (increasing risk score)",
       y = "Survival Time (Years)",
       title = "Validation Cohort: OS State Distribution") +
  theme_bw(base_size = 12) +
  theme(
    plot.title = element_text(size = 16, face = "bold", hjust = 0.5),
    axis.text.x = element_text(angle = 0, size = 10),
    axis.text.y = element_text(size = 10),
    axis.title = element_text(size = 12),
    legend.title = element_blank(),
    legend.position = c(0.02, 0.95),
    legend.justification = c(0, 1),
    legend.background = element_rect(fill = alpha("white", 0.8), color = NA),
    panel.grid.minor = element_blank()
  )
surv_stat_out
ggsave(filename = '02.Test_survival_state_Distribution.pdf',surv_stat_out,w=7,h=5)
ggsave(filename = '02.Test_survival_state_Distribution.png',surv_stat_out,w=7,h=5,units = 'in',dpi = 600)

kmfit_out <- survfit(Surv(OS.time, OS) ~ risk_out, data =  risk_out)
surv_pvalue(kmfit_out,method = 'Gehan-Breslow')
verify_survival_median <- ggsurvplot(kmfit_out,
                                     pval = TRUE, 
                                     conf.int = T,
                                     legend.labs=c("High risk","Low risk" ),
                                     legend.title="Risk score",
                                     title="Validation Cohort: KM Survival by Risk Group",
                                     font.main = c(15,"bold"),
                                     risk.table = TRUE, 
                                     risk.table.col = "strata", 
                                     linetype = "strata", 
                                     surv.median.line = "hv", 
                                     ggtheme = theme_bw(), 
                                     palette = c("#C27C88","#7A9DB3"))

verify_survival_median
pdf(file = '03.Test_KM.pdf',width = 8,height = 6,onefile = F)
print(verify_survival_median)
dev.off()
png(file = '03.Test_KM.png',width = 8,height = 6,units = 'in',res = 300)
print(verify_survival_median)
dev.off()


library(timeROC)
result_timeROC <- timeROC(
  T = risk_out$OS.time,
  delta = risk_out$OS,
  marker = risk_out$riskScore,
  cause = 1,
  times = c(365, 1095,1825),
  iid = TRUE
)

df_timeROC <- data.frame(
  FP = c(result_timeROC$FP[,1], result_timeROC$FP[,2], result_timeROC$FP[,3]),
  TP = c(result_timeROC$TP[,1], result_timeROC$TP[,2], result_timeROC$TP[,3]),
  Time = factor(rep(c("1 years", "3 years", "5 years"), 
                    each = length(result_timeROC$FP[,1])))
)

auc_vals <- round(result_timeROC$AUC, 2)

library(ggplot2)

# 自定义颜色
time_colors <- c("1 years"="#C27C88", "3 years"="#7A9DB3", "5 years"="#E29E8A")
# 绘制 ROC 曲线图
p <- ggplot(df_timeROC, aes(x = FP, y = TP, color = Time)) +
  geom_line(size = 1) +
  scale_color_manual(values = time_colors) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "grey") +
  labs(title = "Validation Cohort:Time-dependent ROC Curve",
       x = "False Positive Rate", y = "True Positive Rate") +
  theme_bw(base_size = 12) +
  annotate("text", x=0.55, y=c(rev(seq(0.1,0.3,0.1))),
           label = paste0("AUC of ", names(time_colors), " = ", format(auc_vals, nsmall = 2)),
           hjust = 0)

p

ggsave('04.Test_ROC.png', p,width = 6, height = 5,units = 'in',dpi = 300,bg = 'white')
ggsave('04.Test_ROC.pdf', p,width = 6, height = 5)


### 热图--------
library(pheatmap)
library(ggplot2)
library(RColorBrewer)
library(gplots)
mul.va<-dat.va[lasso_geneids,]
group_rt<-data.frame(sample=risk_out$id,group=risk_out$riskScore_out)
group_rt$group<-ifelse(group_rt$group>median(group_rt$group),'High risk','Low risk')
group_rt<-group_rt[order(group_rt$group),]
rt<-mul.va[,group_rt$sample]
group_rt<-group_rt$group%>%as.data.frame()
colnames(group_rt)<-'group'
rownames(group_rt)<-colnames(rt)
x<-scale(rt)
# x<-log2(rt+0.01)
#x<-t(scale(t(heat)))
ann_colors<-list(
  group = c('Low risk'="#7A9DB3",'High risk'="#C27C88"))
#annotation_raw<-data.frame(row.names = rownames(heat),
#                           Change=factor(rep(c('Down','Up'),c(10,10))))
library(pheatmap)
pdf('05.heatmap.pdf',w=7,h=3)
pheatmap(mat=x,
         annotation_col = group_rt,
         color=colorRampPalette(c("#7A9DB3", "#F5F5F5", "#C27C88"))(50),
         #       annotation_row = annotation_raw,
         scale = "row",
         annotation_colors = ann_colors,
         fontsize = 12,
         show_colnames = F,
         cluster_cols = F,
         cluster_rows = T,
         annotation_names_row = F)
dev.off()
png('05.heatmap.png',w=7,h=3,units = 'in',res = 300,bg = 'white')
pheatmap(mat=x,
         annotation_col = group_rt,
         color=colorRampPalette(c("#7A9DB3", "#F5F5F5", "#C27C88"))(50),
         #       annotation_row = annotation_raw,
         scale = "row",
         annotation_colors = ann_colors,
         fontsize = 12,
         show_colnames = F,
         cluster_cols = F,
         cluster_rows = T,
         annotation_names_row = F)
dev.off()

## 05-3 全部数据库验证（KM，年ROC）---------
setwd("/home/data/project/56.LZPJ-1003-6/")
if (! dir.exists("./10_Validation_All")){
  dir.create("./10_Validation_All")
}
setwd("./10_Validation_All")

dat.va <- dat.tcga
survival.va <- survival
test_data<-t(dat.va[,survival.va$sample])%>%as.data.frame() 
test_data$sample<-rownames(test_data)
test_data<-merge(survival.va,test_data,by='sample')
test_data<-column_to_rownames(test_data,var='sample')
lasso_geneids
allgene <- data.frame(colnames(test_data))
lasso_geneids%in%colnames(test_data)
test_data2<-test_data[,lasso_geneids] %>%na.omit()
test_data <- test_data[rownames(test_data)%in%rownames(test_data2),]
risk_out<-data.frame(test_data2)
risk_out$risk_out<-NA
risk_out$riskScore_out<-NA
cnt<-1

coef.min<-coef.min[lasso_geneids,]

while (cnt < length(rownames(test_data2))+1) {
  risk_out$riskScore_out[cnt]<-sum(coef.min*test_data2[cnt,])
  cnt = cnt + 1
}

dim(test_data2)
cnt<-1
while (cnt < length(rownames(test_data2))+1) {
  risk_out$risk_out[cnt]=as.vector(ifelse(risk_out$riskScore_out[cnt]>median(risk_out$riskScore_out),0,1))
  cnt = cnt + 1
}
riskScore_out<-as.numeric(risk_out$riskScore_out)

risk_out=as.vector(ifelse(riskScore_out>median(riskScore_out),0,1))
risk_out <- as.data.frame(c(cbind(id=rownames(cbind(test_data[,outCol],
                                                    riskScore_out,
                                                    risk_out)),
                                  cbind(test_data[,outCol],
                                        riskScore_out,
                                        risk_out))))
write.table(risk_out,file = 'risk_out.xls',quote = F,row.names = F,sep = '\t')

library(ggplot2)
library(ggthemes)
median(riskScore_out)
table(risk_out$risk_out)
risk_dis_out <- ggplot(risk_out, aes(x = reorder(id, riskScore_out),
                                     y = riskScore_out,
                                     color = factor(risk_out, levels = c(0, 1), labels = c("High Risk", "Low Risk")))) +
  geom_point(size = 1.5, alpha = 0.7) +
  scale_color_manual(values = color_risk) + 
  scale_x_discrete(breaks = risk_out[order(risk_out$riskScore_out), ]$id[c(seq(1,301,40))],
                   labels = c(seq(0, 300, 40)),
                   expand = c(0.01, 0)) +
  geom_vline(xintercept = nrow(risk_out[risk_out$risk_out == 1, ]) + 0.5, linetype = 2, color = "gray40") +
  geom_hline(yintercept = median(risk_out$riskScore_out), linetype = 2, color = "gray40") +
  labs(x = "Patients (increasing score)",
       y = "Risk Score",
       title = "Validation Cohort:Risk Score Distribution") +
  theme_bw(base_size = 12) +
  theme(
    plot.title = element_text(size = 16, face = "bold", hjust = 0.5),
    axis.text.x = element_text(angle = 0, size = 10),
    axis.text.y = element_text(size = 10),
    axis.title = element_text(size = 12),
    legend.title = element_blank(),
    legend.position = c(0.02, 0.95),
    legend.justification = c(0, 1),
    legend.background = element_rect(fill = alpha("white", 0.8), color = NA),
    panel.grid.minor = element_blank()
  )
risk_dis_out
ggsave(filename = '01.Test_Risk_Score_Distribution.pdf',risk_dis_out,w=7,h=5)
ggsave(filename = '01.Test_Risk_Score_Distribution.png',risk_dis_out,w=7,h=5,units = 'in',dpi = 300)
surv_stat_out <- color_os <- c("Dead" = "#C27C88", "Alive" = "#7A9DB3")

surv_stat_out <- ggplot(risk_out, aes(x = reorder(id, riskScore_out),
                                      y = OS.time / 365,
                                      color = factor(OS, levels = c(0, 1), labels = c("Alive", "Dead")))) +
  geom_point(size = 1.5, alpha = 0.7) +
  scale_color_manual(values = color_os) +
  scale_x_discrete(breaks = risk_out[order(risk_out$riskScore_out), ]$id[c(seq(1,301,40))],
                   labels = c(seq(0, 300, 40)),
                   expand = c(0.01, 0)) +
  ylim(0, 30) +
  geom_vline(xintercept = nrow(risk_out[risk_out$risk_out == 1, ]) + 0.5, linetype = 2, color = "gray40") +
  labs(x = "Patients (increasing risk score)",
       y = "Survival Time (Years)",
       title = "Validation Cohort: OS State Distribution") +
  theme_bw(base_size = 12) +
  theme(
    plot.title = element_text(size = 16, face = "bold", hjust = 0.5),
    axis.text.x = element_text(angle = 0, size = 10),
    axis.text.y = element_text(size = 10),
    axis.title = element_text(size = 12),
    legend.title = element_blank(),
    legend.position = c(0.02, 0.95),
    legend.justification = c(0, 1),
    legend.background = element_rect(fill = alpha("white", 0.8), color = NA),
    panel.grid.minor = element_blank()
  )
surv_stat_out
ggsave(filename = '02.Test_survival_state_Distribution.pdf',surv_stat_out,w=7,h=5)
ggsave(filename = '02.Test_survival_state_Distribution.png',surv_stat_out,w=7,h=5,units = 'in',dpi = 600)

kmfit_out <- survfit(Surv(OS.time, OS) ~ risk_out, data =  risk_out)
surv_pvalue(kmfit_out,method = 'Gehan-Breslow')
verify_survival_median <- ggsurvplot(kmfit_out,
                                     pval = TRUE, 
                                     conf.int = T,
                                     legend.labs=c("High risk","Low risk" ),
                                     legend.title="Risk score",
                                     title="Validation Cohort: KM Survival by Risk Group",
                                     font.main = c(15,"bold"),
                                     risk.table = TRUE, 
                                     risk.table.col = "strata", 
                                     linetype = "strata", 
                                     surv.median.line = "hv", 
                                     ggtheme = theme_bw(), 
                                     palette = c("#C27C88","#7A9DB3"))

verify_survival_median
pdf(file = '03.Test_KM.pdf',width = 8,height = 6,onefile = F)
print(verify_survival_median)
dev.off()
png(file = '03.Test_KM.png',width = 8,height = 6,units = 'in',res = 300)
print(verify_survival_median)
dev.off()


library(timeROC)
result_timeROC <- timeROC(
  T = risk_out$OS.time,
  delta = risk_out$OS,
  marker = risk_out$riskScore,
  cause = 1,
  times = c(365, 1095,1825),
  iid = TRUE
)

df_timeROC <- data.frame(
  FP = c(result_timeROC$FP[,1], result_timeROC$FP[,2], result_timeROC$FP[,3]),
  TP = c(result_timeROC$TP[,1], result_timeROC$TP[,2], result_timeROC$TP[,3]),
  Time = factor(rep(c("1 years", "3 years", "5 years"), 
                    each = length(result_timeROC$FP[,1])))
)

auc_vals <- round(result_timeROC$AUC, 2)

library(ggplot2)

# 自定义颜色
time_colors <- c("1 years"="#C27C88", "3 years"="#7A9DB3", "5 years"="#E29E8A")
# 绘制 ROC 曲线图
p <- ggplot(df_timeROC, aes(x = FP, y = TP, color = Time)) +
  geom_line(size = 1) +
  scale_color_manual(values = time_colors) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "grey") +
  labs(title = "Validation Cohort:Time-dependent ROC Curve",
       x = "False Positive Rate", y = "True Positive Rate") +
  theme_bw(base_size = 14) +
  annotate("text", x=0.55, y=c(rev(seq(0.1,0.3,0.1))),
           label = paste0("AUC of ", names(time_colors), " = ", format(auc_vals, nsmall = 2)),
           hjust = 0)

p

ggsave('04.Test_ROC.png', p,width = 6, height = 5,units = 'in',dpi = 300,bg = 'white')
ggsave('04.Test_ROC.pdf', p,width = 6, height = 5)


### 热图--------
library(pheatmap)
library(ggplot2)
library(RColorBrewer)
library(gplots)
mul.va<-dat.va[lasso_geneids,]
group_rt<-data.frame(sample=risk_out$id,group=risk_out$riskScore_out)
group_rt$group<-ifelse(group_rt$group>median(group_rt$group),'High risk','Low risk')
group_rt<-group_rt[order(group_rt$group),]
rt<-mul.va[,group_rt$sample]
group_rt<-group_rt$group%>%as.data.frame()
colnames(group_rt)<-'group'
rownames(group_rt)<-colnames(rt)
x<-scale(rt)
ann_colors<-list(
  group = c('Low risk'="#7A9DB3",'High risk'="#C27C88"))
library(pheatmap)
pdf('05.heatmap.pdf',w=7,h=3)
pheatmap(mat=x,
         annotation_col = group_rt,
         color=colorRampPalette(c("#7A9DB3", "#F5F5F5", "#C27C88"))(50),
         #       annotation_row = annotation_raw,
         scale = "row",
         annotation_colors = ann_colors,
         fontsize = 12,
         show_colnames = F,
         cluster_cols = F,
         cluster_rows = T,
         annotation_names_row = F)
dev.off()
png('05.heatmap.png',w=7,h=3,units = 'in',res = 300,bg = 'white')
pheatmap(mat=x,
         annotation_col = group_rt,
         color=colorRampPalette(c("#7A9DB3", "#F5F5F5", "#C27C88"))(50),
         #       annotation_row = annotation_raw,
         scale = "row",
         annotation_colors = ann_colors,
         fontsize = 12,
         show_colnames = F,
         cluster_cols = F,
         cluster_rows = T,
         annotation_names_row = F)
dev.off()

## 05-4 DFS验证（KM，年ROC）---------
setwd("/home/data/project/56.LZPJ-1003-6/")
if (! dir.exists("./11_External_Test")){
  dir.create("./11_External_Test")
}
setwd("./11_External_Test")

dat.va <- read.csv('../00_rawdata/dat.GSE44001.csv',row.names = 1)
survival.va <- read.csv('../00_rawdata/survival.GSE44001.csv')
colnames(survival.va)[2:3] <- c('DFS','DFS.time')
write.csv(survival.va,file = '../00_rawdata/survival.GSE44001.csv',row.names = F)
test_data<-t(dat.va[,survival.va$sample])%>%as.data.frame() 
test_data$sample<-rownames(test_data)
test_data<-merge(survival.va,test_data,by='sample')
test_data<-column_to_rownames(test_data,var='sample')
## LASSO------
lasso_geneids
allgene <- data.frame(colnames(test_data))
lasso_geneids%in%colnames(test_data)
test_data2<-test_data[,lasso_geneids] %>%na.omit()
test_data <- test_data[rownames(test_data)%in%rownames(test_data2),]
risk_out<-data.frame(test_data2)
risk_out$risk_out<-NA
risk_out$riskScore_out<-NA
cnt<-1

coef.min<-coef.min[lasso_geneids,]

while (cnt < length(rownames(test_data2))+1) {
  risk_out$riskScore_out[cnt]<-sum(coef.min*test_data2[cnt,])
  cnt = cnt + 1
}

dim(test_data2)
cnt<-1
while (cnt < length(rownames(test_data2))+1) {
  risk_out$risk_out[cnt]=as.vector(ifelse(risk_out$riskScore_out[cnt]>median(risk_out$riskScore_out),0,1))
  cnt = cnt + 1
}
riskScore_out<-as.numeric(risk_out$riskScore_out)
outCol=c("DFS","DFS.time",coxGene)
risk_out=as.vector(ifelse(riskScore_out>median(riskScore_out),0,1))
risk_out <- as.data.frame(c(cbind(id=rownames(cbind(test_data[,outCol],
                                                    riskScore_out,
                                                    risk_out)),
                                  cbind(test_data[,outCol],
                                        riskScore_out,
                                        risk_out))))
write.table(risk_out,file = 'risk_out.xls',quote = F,row.names = F,sep = '\t')

library(ggplot2)
library(ggthemes)
median(riskScore_out)
table(risk_out$risk_out)
risk_dis_out <- ggplot(risk_out, aes(x = reorder(id, riskScore_out),
                                     y = riskScore_out,
                                     color = factor(risk_out, levels = c(0, 1), labels = c("High Risk", "Low Risk")))) +
  geom_point(size = 1.5, alpha = 0.7) +
  scale_color_manual(values = color_risk) + 
  scale_x_discrete(breaks = risk_out[order(risk_out$riskScore_out), ]$id[c(seq(1,301,40))],
                   labels = c(seq(0, 300, 40)),
                   expand = c(0.01, 0)) +
  geom_vline(xintercept = nrow(risk_out[risk_out$risk_out == 1, ]) + 0.5, linetype = 2, color = "gray40") +
  geom_hline(yintercept = median(risk_out$riskScore_out), linetype = 2, color = "gray40") +
  labs(x = "Patients (increasing score)",
       y = "Risk Score",
       title = "Validation Cohort:DFS Risk Score Distribution") +
  theme_bw(base_size = 12) +
  theme(
    plot.title = element_text(size = 16, face = "bold", hjust = 0.5),
    axis.text.x = element_text(angle = 0, size = 10),
    axis.text.y = element_text(size = 10),
    axis.title = element_text(size = 12),
    legend.title = element_blank(),
    legend.position = c(0.02, 0.95),
    legend.justification = c(0, 1),
    legend.background = element_rect(fill = alpha("white", 0.8), color = NA),
    panel.grid.minor = element_blank()
  )
risk_dis_out
ggsave(filename = '01.Test_Risk_Score_Distribution.pdf',risk_dis_out,w=7,h=5)
ggsave(filename = '01.Test_Risk_Score_Distribution.png',risk_dis_out,w=7,h=5,units = 'in',dpi = 300)

surv_stat_out <- color_os <- c("Relapsed" = "#C27C88", "Disease-Free" = "#7A9DB3")

surv_stat_out <- ggplot(risk_out, aes(x = reorder(id, riskScore_out),
                                      y = DFS.time / 365,
                                      color = factor(DFS, levels = c(0, 1), labels = c("Disease-Free", "Relapsed")))) +
  geom_point(size = 1.5, alpha = 0.7) +
  scale_color_manual(values = color_os) +
  scale_x_discrete(breaks = risk_out[order(risk_out$riskScore_out), ]$id[c(seq(1,301,40))],
                   labels = c(seq(0, 300, 40)),
                   expand = c(0.01, 0)) +
  ylim(0, 15) +
  geom_vline(xintercept = nrow(risk_out[risk_out$risk_out == 1, ]) + 0.5, linetype = 2, color = "gray40") +
  labs(x = "Patients (increasing risk score)",
       y = "Disease-Free Survival Time(Years)",
       title = "Validation Cohort: DFS State Distribution") +
  theme_bw(base_size = 12) +
  theme(
    plot.title = element_text(size = 16, face = "bold", hjust = 0.5),
    axis.text.x = element_text(angle = 0, size = 10),
    axis.text.y = element_text(size = 10),
    axis.title = element_text(size = 12),
    legend.title = element_blank(),
    legend.position = c(0.02, 0.95),
    legend.justification = c(0, 1),
    legend.background = element_rect(fill = alpha("white", 0.8), color = NA),
    panel.grid.minor = element_blank()
  )
surv_stat_out
ggsave(filename = '02.Test_survival_state_Distribution.pdf',surv_stat_out,w=7,h=5)
ggsave(filename = '02.Test_survival_state_Distribution.png',surv_stat_out,w=7,h=5,units = 'in',dpi = 600)

kmfit_out <- survfit(Surv(DFS.time, DFS) ~ risk_out, data =  risk_out)
pvalue <- round(surv_pvalue(kmfit_out,method = 'FH')$pval,digits = 3)

verify_survival_median <- ggsurvplot(kmfit_out,
                                     pval = pvalue, 
                                     conf.int = T,
                                     legend.labs=c("High risk","Low risk" ),
                                     legend.title="Risk score",
                                     title="Validation Cohort: KM DFS by Risk Group",
                                     font.main = c(15,"bold"),
                                     risk.table = TRUE, 
                                     risk.table.col = "strata", 
                                     linetype = "strata", 
                                     surv.median.line = "hv", 
                                     ggtheme = theme_bw(), 
                                     palette = c("#C27C88","#7A9DB3"),,ylab = 'DFS: Disease-Free Survival')

verify_survival_median
pdf(file = '03.Test_KM.pdf',width = 8,height = 6,onefile = F)
print(verify_survival_median)
dev.off()
png(file = '03.Test_KM.png',width = 8,height = 6,units = 'in',res = 300)
print(verify_survival_median)
dev.off()


library(timeROC)
result_timeROC <- timeROC(
  T = risk_out$DFS.time,
  delta = risk_out$DFS,
  marker = risk_out$riskScore,
  cause = 1,
  times = c(365, 1095,1825),
  iid = TRUE
)
df_timeROC <- data.frame(
  FP = c(result_timeROC$FP[,1], result_timeROC$FP[,2], result_timeROC$FP[,3]),
  TP = c(result_timeROC$TP[,1], result_timeROC$TP[,2], result_timeROC$TP[,3]),
  Time = factor(rep(c("1 years", "3 years", "5 years"), 
                    each = length(result_timeROC$FP[,1])))
)

auc_vals <- round(result_timeROC$AUC, 2)

library(ggplot2)

time_colors <- c("1 years"="#C27C88", "3 years"="#7A9DB3", "5 years"="#E29E8A")
# 绘制 ROC 曲线图
p <- ggplot(df_timeROC, aes(x = FP, y = TP, color = Time)) +
  geom_line(size = 1) +
  scale_color_manual(values = time_colors) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "grey") +
  labs(title = "Validation Cohort:Time-dependent ROC Curve",
       x = "False Positive Rate", y = "True Positive Rate") +
  theme_bw(base_size = 14) +
  annotate("text", x=0.55, y=c(rev(seq(0.1,0.3,0.1))),
           label = paste0("AUC of ", names(time_colors), " = ", format(auc_vals, nsmall = 2)),
           hjust = 0)

p

ggsave('04.Test_ROC.png', p,width = 6, height = 5,units = 'in',dpi = 300,bg = 'white')
ggsave('04.Test_ROC.pdf', p,width = 6, height = 5)


### 热图--------
library(pheatmap)
library(ggplot2)
library(RColorBrewer)
library(gplots)
mul.va<-dat.va[lasso_geneids,]
group_rt<-data.frame(sample=risk_out$id,group=risk_out$riskScore_out)
group_rt$group<-ifelse(group_rt$group>median(group_rt$group),'High risk','Low risk')
group_rt<-group_rt[order(group_rt$group),]
rt<-mul.va[,group_rt$sample]
group_rt<-group_rt$group%>%as.data.frame()
colnames(group_rt)<-'group'
rownames(group_rt)<-colnames(rt)
x<-log2(rt+0.01)
ann_colors<-list(
  group = c('Low risk'="#7A9DB3",'High risk'="#C27C88"))
library(pheatmap)
pdf('05.heatmap.pdf',w=7,h=3)
pheatmap(mat=x,
         annotation_col = group_rt,
         color=colorRampPalette(c("#7A9DB3", "#F5F5F5", "#C27C88"))(50),
         #       annotation_row = annotation_raw,
         scale = "row",
         annotation_colors = ann_colors,
         fontsize = 12,
         show_colnames = F,
         cluster_cols = F,
         cluster_rows = T,
         annotation_names_row = F)
dev.off()
png('05.heatmap.png',w=7,h=3,units = 'in',res = 300,bg = 'white')
pheatmap(mat=x,
         annotation_col = group_rt,
         color=colorRampPalette(c("#7A9DB3", "#F5F5F5", "#C27C88"))(50),
         #       annotation_row = annotation_raw,
         scale = "row",
         annotation_colors = ann_colors,
         fontsize = 12,
         show_colnames = F,
         cluster_cols = F,
         cluster_rows = T,
         annotation_names_row = F)
dev.off()
