rm(list = ls())
setwd("/home/data/project/56.LZPJ-1003-6/")
if (! dir.exists("./13_progmodel")){
  dir.create("./13_progmodel")
}
setwd("./13_progmodel")

train_phenotype <- read.csv('../12_clinical/clinical_risk.csv') 

train_phenotype$OS<-as.numeric(train_phenotype$OS)
train_phenotype$OS.time<-as.numeric(train_phenotype$OS.time)
train_phenotype2<-train_phenotype
colnames(train_phenotype2)

table(train_phenotype2$T.stage)
train_phenotype2$T.stage <- gsub('T','',train_phenotype2$T.stage)

table(train_phenotype2$N.stage)
train_phenotype2$N.stage <- gsub('N','',train_phenotype2$N.stage)

table(train_phenotype2$M.stage)
train_phenotype2$M.stage <- gsub('M','',train_phenotype2$M.stage)

table(train_phenotype2$AgeGroup)
train_phenotype2$AgeGroup<-ifelse(train_phenotype2$AgeGroup=='>35','1','0')

colnames(train_phenotype2)
train_risk_clinical <- train_phenotype2
dim(train_risk_clinical)
colnames_train <- colnames(train_risk_clinical)
covariates_train <- colnames_train[-which(colnames_train %in% c("OS", "OS.time"))]

train_risk_clinical$T.stage <- factor(train_risk_clinical$T.stage)
library(survival)

res.risk = coxph(Surv(time = OS.time, event = OS) ~ riskScore, data = train_risk_clinical) %>% summary
res.risk = c(res.risk$conf.int[-2], res.risk$coefficients[5])

res.age = coxph(Surv(time = OS.time, event = OS) ~ Age, data = train_risk_clinical) %>% summary
res.age = c(res.age$conf.int[-2], res.age$coefficients[5])

res.tstage = coxph(Surv(time = OS.time, event = OS) ~ T.stage, data = train_risk_clinical) %>% summary
res.tstage = cbind(res.tstage$conf.int[,-2], res.tstage$coefficients[,5])

res.nstage = coxph(Surv(time = OS.time, event = OS) ~ N.stage, data = train_risk_clinical) %>% summary
res.nstage = c(res.nstage$conf.int[-2], res.nstage$coefficients[5])

res.mstage = coxph(Surv(time = OS.time, event = OS) ~ M.stage, data = train_risk_clinical) %>% summary
res.mstage = c(res.mstage$conf.int[-2], res.mstage$coefficients[5])

res.ref = c(1,1,1,NA)
res = rbind(res.risk,res.age,res.ref,res.tstage,res.nstage,res.mstage) %>% as.data.frame()
rownames(res)
res$Indicators = c("riskScore","Age",'T1(Reference)','T2','T3','T4','N1 vs.N0','M1 vs.M0')
colnames(res) = c("hr","low","up","pv","Indicator")
res$p = signif(res$pv, 2) %>% paste0("p = ", .)
res$p[is.na(res$pv)] = NA
res$Indicator = factor(res$Indicator, levels = rev(res$Indicator))
rownames(res) <- res$Indicator
res2 <- data.frame(p.value=res$pv,
                   HR=res$hr,
                   HR.95L=res$low,
                   HR.95H=res$up,
                   Indicator=res$Indicator)
rownames(res2) <- res2$Indicator
write.table(res2, file = "univariate_cox_prog_forest.xls", sep = "\t", quote = F)
res2 <- subset(res2, select = -c(Indicator))
library(tidyr)
# 格式化HR字符串
hz <- paste0(
  sprintf("%.2f", res2$HR), " (",
  sprintf("%.2f", res2$HR.95L), "-",
  sprintf("%.2f", res2$HR.95H), ")"
)
hz[3] <- NA
# 表格文本
tabletext <- cbind(
  c("Gene", rownames(res2)),
  c("p value", ifelse(res2$p.value < 0.001, "<0.001", sprintf("%.3f", res2$p.value))),
  c("Hazard Ratio (95% CI)", hz)
)
# 构造 horizontal 分界线
line_list <- list(
  "1" = gpar(lwd = 1.5, col = "black")
)
line_list[[as.character(nrow(res2) + 2)]] <- gpar(lwd = 1.5, col = "black")

library(forestplot)
pdf(file = '01.uncoxforest.pdf',height = 5, width = 12, onefile = F)
forestplot(
  labeltext = tabletext,
  mean = c(NA, res2$HR),
  lower = c(NA, res2$HR.95L),
  upper = c(NA, res2$HR.95H),
  # is.summary = c(TRUE, rep(FALSE, nrow(res2))),
  is.summary = c(TRUE,FALSE,FALSE,TRUE,FALSE,FALSE,FALSE,rep(FALSE,10)),
  boxsize = 0.2,
  graph.pos = 3,
  graphwidth = unit(0.35, "npc"),
  lineheight = unit(0.7, "cm"),
  col = fpColors(box = "#C27C88", line = "#7A9DB3", zero = "gray50"),
  zero = 1,
  lwd.ci = 2.5,
  ci.vertices = TRUE,
  ci.vertices.height = 0.08,
  xticks = c(seq(0,22,5)),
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

png(file = '01.uncoxforest.png',height = 5, width = 12,units = 'in',res = 600)
forestplot(
  labeltext = tabletext,
  mean = c(NA, res2$HR),
  lower = c(NA, res2$HR.95L),
  upper = c(NA, res2$HR.95H),
  # is.summary = c(TRUE, rep(FALSE, nrow(res2))),
  is.summary = c(TRUE,FALSE,FALSE,TRUE,FALSE,FALSE,rep(FALSE,10)),
  boxsize = 0.2,
  graph.pos = 3,
  graphwidth = unit(0.35, "npc"),
  lineheight = unit(0.7, "cm"),
  col = fpColors(box = "#C27C88", line = "#7A9DB3", zero = "gray50"),
  zero = 1,
  lwd.ci = 2.5,
  ci.vertices = TRUE,
  ci.vertices.height = 0.08,
  xticks = c(seq(0,22,5)),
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

## 07-2 多因素Cox----------
cox_more <- coxph(Surv(time = OS.time, event = OS) ~ riskScore+T.stage+N.stage, data = train_risk_clinical)
cox_zph <- cox.zph(cox_more)
cox_table <- cox_zph$table[-nrow(cox_zph$table),]      #PH假定检验
res.mul = coxph(Surv(time = OS.time, event = OS) ~ riskScore+T.stage+N.stage, data = train_risk_clinical)%>% summary
res.mul = cbind(res.mul$conf.int[,-2], res.mul$coefficients[,5]) %>% as.data.frame()
rownames(res.mul)

res.mul = rbind(res.mul[c(1),],res.ref,res.mul[c(2:5),])
res.mul$Indicators = c("riskScore",'T1(Reference)','T2','T3','T4','N1 vs.N0')
colnames(res.mul) = c("hr","low","up","pv","Indicator")
res.mul$p = signif(res.mul$pv, 2) %>% paste0("p = ", .)
res.mul$p[is.na(res.mul$pv)] = NA
res.mul$Indicator = factor(res.mul$Indicator, levels = rev(res.mul$Indicator))
rownames(res.mul) <- res.mul$Indicator

multi_res <- data.frame(p.value=res.mul$pv,
                        HR=res.mul$hr,
                        HR.95L=res.mul$low,
                        HR.95H=res.mul$up,
                        Indicator=res.mul$Indicator)
rownames(multi_res) <- multi_res$Indicator
multi_res
write.csv(multi_res,
          file = "multivariate_cox_prog_result.csv",
          quote = F,
          row.names = T)
multi_res <- subset(multi_res, select = -c(Indicator))

hz <- paste0(
  sprintf("%.2f", multi_res$HR), " (",
  sprintf("%.2f", multi_res$HR.95L), "-",
  sprintf("%.2f", multi_res$HR.95H), ")"
)
hz[2] <- NA
# 表格文本
tabletext <- cbind(
  c("Gene", rownames(multi_res)),
  c("p value", ifelse(multi_res$p.value < 0.001, "<0.001", sprintf("%.3f", multi_res$p.value))),
  c("Hazard Ratio (95% CI)", hz)
)
# 构造 horizontal 分界线
line_list <- list(
  "1" = gpar(lwd = 1.5, col = "black")
)
line_list[[as.character(nrow(multi_res) + 2)]] <- gpar(lwd = 1.5, col = "black")

pdf(file = '02.mulcoxforest.pdf',height = 4, width = 12, onefile = F)
forestplot(
  labeltext = tabletext,
  mean = c(NA, multi_res$HR),
  lower = c(NA, multi_res$HR.95L),
  upper = c(NA, multi_res$HR.95H),
  # is.summary = c(TRUE, rep(FALSE, nrow(multi_res))),
  is.summary = c(TRUE,FALSE,TRUE,FALSE,FALSE,FALSE,FALSE,rep(FALSE,10)),
  boxsize = 0.2,
  graph.pos = 3,
  graphwidth = unit(0.35, "npc"),
  lineheight = unit(0.7, "cm"),
  col = fpColors(box = "#C27C88", line = "#7A9DB3", zero = "gray50"),
  zero = 1,
  lwd.ci = 2.5,
  ci.vertices = TRUE,
  ci.vertices.height = 0.08,
  xticks = c(seq(0,250,20)),
  lwd.xaxis = 1,
  colgap = unit(6, "mm"),
  txt_gp = fpTxtGp(
    label = gpar(fontfamily = "", cex = 1),
    ticks = gpar(cex = 0.8, fontface = "bold"),
    xlab = gpar(cex = 1, fontface = "bold")
  ),
  xlab = "Hazard Ratio",
  grid = TRUE,
  hrzl_lines = line_list,
  title = "Multivariate"
)
dev.off()

png(file = '02.mulcoxforest.png',height = 4, width = 12,units = 'in',res = 600)
forestplot(
  labeltext = tabletext,
  mean = c(NA, multi_res$HR),
  lower = c(NA, multi_res$HR.95L),
  upper = c(NA, multi_res$HR.95H),
  # is.summary = c(TRUE, rep(FALSE, nrow(multi_res))),
  is.summary = c(TRUE,FALSE,TRUE,FALSE,FALSE,FALSE,FALSE,rep(FALSE,10)),
  boxsize = 0.2,
  graph.pos = 3,
  graphwidth = unit(0.35, "npc"),
  lineheight = unit(0.7, "cm"),
  col = fpColors(box = "#C27C88", line = "#7A9DB3", zero = "gray50"),
  zero = 1,
  lwd.ci = 2.5,
  ci.vertices = TRUE,
  ci.vertices.height = 0.08,
  xticks = c(seq(0,250,20)),
  lwd.xaxis = 1,
  colgap = unit(6, "mm"),
  txt_gp = fpTxtGp(
    label = gpar(fontfamily = "", cex = 1),
    ticks = gpar(cex = 0.8, fontface = "bold"),
    xlab = gpar(cex = 1, fontface = "bold")
  ),
  xlab = "Hazard Ratio",
  grid = TRUE,
  hrzl_lines = line_list,
  title = "Multivariate"
)
dev.off()
##07-3 构建COX模型，绘制列线图---------
multi_cov<-c('riskScore','T.stage','N.stage')
cox_data_prog <- as.formula(paste0('Surv(OS.time, OS)~',
                                   paste(multi_cov,
                                         sep = '',
                                         collapse = '+')))


cox_more_prog <- coxph(cox_data_prog,
                       data = as.data.frame(train_risk_clinical))

# Nomogram
library(rms)
ddist <- datadist(train_risk_clinical)
options(datadist='ddist')

# 构建COX模型，绘制列线图
# train_risk_clinical$Age <- ifelse(train_risk_clinical$Age==1,'>60','<=60')
res.cox <- psm(cox_data_prog,
               data = train_risk_clinical, dist = 'lognormal')

surv <- Survival(res.cox) # 构建生存概率函数
function(x) surv(365, x) # 1年事件发生概率
function(x) surv(1095, x) # 2年事件发生概率
function(x) surv(1825, x) # 3年事件发生概率
# function(x) surv(2555, x) # 7年事件发生概率
nom.cox <- nomogram(res.cox,
                    fun = list(function(x) surv(365, x),
                               function(x) surv(1095, x),
                               function(x) surv(1825, x)),
                    funlabel=c("1-year Survival Probability", "3-year Survival Probability", "5-year Survival Probability"),
                    maxscale = 10,
                    fun.at = c(0.01,seq(0.1,0.9,by=0.2),0.95,0.99),
                    lp=F)
plot(nom.cox, cex.axis  = 1.5, cex.var = 1.7)
png(filename = "03.nomogram_line_points.png", height = 8, width = 17,units = 'in',res = 600)
plot(nom.cox, cex.axis  = 1.5, cex.var = 1.7)
dev.off()
pdf(file = "03.nomogram_line_points.pdf", height = 8, width = 17)
plot(nom.cox, cex.axis  = 1.5, cex.var = 1.7)
dev.off()
##07-4 构建校准曲线---------
coxm_1 <- cph(cox_data_prog,
              data=train_risk_clinical,
              surv=T,
              x=T,
              y=T,
              time.inc = 365*1)
cal_1<-calibrate(coxm_1,u=365*1,cmethod='KM',m=50,B=20)

##绘制3年生存期校曲线
##time.in 和 u 要是一样的，都是要评价的时间节点
coxm_3 <- cph(cox_data_prog,
              data=train_risk_clinical,
              surv=T,
              x=T,y=T,
              time.inc = 3*365)
cal_3 <-calibrate(coxm_3,u=3*365,cmethod='KM',m=50,B=20)

coxm_5 <- cph(cox_data_prog,
              data=train_risk_clinical,
              surv=T,
              x=T,y=T,
              time.inc = 5*365)
cal_5 <-calibrate(coxm_5,u=5*365,cmethod='KM',m=30,B=20)
pdf(file = '04.calibrate.pdf',w=8,h=7)
par(mar=c(7,4,4,3),cex=1.5)
plot(cal_1,
     subtitles = F,
     lwd=2,lty=1, ##设置线条形状和尺寸
     errbar.col=c(rgb(0,118,192,maxColorValue = 255)), ##设置一个颜色
     xlab='Nomogram-Predicted Probability of 1-5 year Survival Probability',#便签
     ylab='Actual 1-5 year Survival Probability',#标签
     col="#C27C88",#设置一个颜色
     xlim = c(0,1),ylim = c(0,1)) ##x轴和y轴范围
plot(cal_3,
     add = T,
     subtitles = F,
     lwd=2,lty=1,  ##设置线条宽度和线条类型
     errbar.col=c(rgb(0,118,192,maxColorValue = 255)), ##设置一个颜色
     xlab='Nomogram-Predicted Probability of 1-5 year Survival Probability',#便签
     ylab='Actual 1-5 year Survival Probability',#标签
     col="#7A9DB3",#设置一个颜色
     xlim = c(0,1),ylim = c(0,1)) ##x轴和y轴范围
plot(cal_5,
     add = T,
     subtitles = F,
     lwd=2,lty=1, ##设置线条形状和尺寸
     errbar.col=c(rgb(0,118,192,maxColorValue = 255)), ##设置一个颜色
     xlab='Nomogram-Predicted Probability of 1-5 year Survival Probability',#便签
     ylab='Actual 1-5 year Survival Probability',#标签
     col="#E29E8A",#设置一个颜色
     xlim = c(0,1),ylim = c(0,1)) ##x轴和y轴范围

#加上图例
legend("bottomright", legend=c("1-year", "3-year", "5-year"), 
       col=c("#C27C88", "#7A9DB3", "#E29E8A"), 
       lwd=2)
#调整对角线
abline(0,1,lty=5,lwd=2,col="grey")
dev.off()

png(file = '04.calibrate.png',w=8,h=7,units = 'in',res = 600)
par(mar=c(7,4,4,3),cex=1.5)
plot(cal_1,
     subtitles = F,
     lwd=2,lty=1, ##设置线条形状和尺寸
     errbar.col=c(rgb(0,118,192,maxColorValue = 255)), ##设置一个颜色
     xlab='Nomogram-Predicted Probability of 1-5 year Survival Probability',#便签
     ylab='Actual 1-5 year Survival Probability',#标签
     col="#C27C88",#设置一个颜色
     xlim = c(0,1),ylim = c(0,1)) ##x轴和y轴范围
plot(cal_3,
     add = T,
     subtitles = F,
     lwd=2,lty=1,  ##设置线条宽度和线条类型
     errbar.col=c(rgb(0,118,192,maxColorValue = 255)), ##设置一个颜色
     xlab='Nomogram-Predicted Probability of 1-5 year Survival Probability',#便签
     ylab='Actual 1-5 year Survival Probability',#标签
     col="#7A9DB3",#设置一个颜色
     xlim = c(0,1),ylim = c(0,1)) ##x轴和y轴范围
plot(cal_5,
     add = T,
     subtitles = F,
     lwd=2,lty=1, ##设置线条形状和尺寸
     errbar.col=c(rgb(0,118,192,maxColorValue = 255)), ##设置一个颜色
     xlab='Nomogram-Predicted Probability of 1-5 year Survival Probability',#便签
     ylab='Actual 1-5 year Survival Probability',#标签
     col="#E29E8A",#设置一个颜色
     xlim = c(0,1),ylim = c(0,1)) ##x轴和y轴范围

#加上图例
legend("bottomright", legend=c("1-year", "3-year", "5-year"), 
       col=c("#C27C88", "#7A9DB3", "#E29E8A"), 
       lwd=2)
#调整对角线
abline(0,1,lty=5,lwd=2,col="grey")
dev.off()


##roc
res.mul = coxph(Surv(time = OS.time, event = OS)~ riskScore +T.stage, data = train_risk_clinical)
train_risk_clinical$riskScore_prog = predict(res.mul, newdata = train_risk_clinical, type = "lp")
train_risk_clinical$risk_prog = ifelse(train_risk_clinical$riskScore_prog > median(train_risk_clinical$riskScore_prog, na.rm = T), "low", "high")
train_risk_clinical$risk_prog = factor(train_risk_clinical$risk_prog, levels = c("high", "low"), labels = c("High risk", "Low risk"))
train_risk_clinical2 <- train_risk_clinical
# train_risk_clinical2$Age <- factor(ifelse(train_risk_clinical2$Age=='>60',1,0),levels = c(0,1))
library(timeROC)
# 确保 OS.time 是单位为“天”，risk_out 包含 OS、OS.time 和 riskScore 三列
result_timeROC <- timeROC(
  T = train_risk_clinical$OS.time,
  delta = train_risk_clinical$OS,
  marker = train_risk_clinical$riskScore,
  cause = 1,
  times = c(365, 1095,1825),
  iid = TRUE
)

# 提取不同时间点的 ROC 曲线数据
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
  labs(title = "Prognostic Model: Time-dependent ROC Curve",
       x = "False Positive Rate", y = "True Positive Rate") +
  theme_bw(base_size = 12) +
  annotate("text", x=0.55, y=c(rev(seq(0.1,0.3,0.1))),
           label = paste0("AUC of ", names(time_colors), " = ", format(auc_vals, nsmall = 2)),
           hjust = 0)

p

ggsave('04.PM_ROC.png', p,width = 6, height = 5,units = 'in',dpi = 300,bg = 'white')
ggsave('04.PM_ROC.pdf', p,width = 6, height = 5)
