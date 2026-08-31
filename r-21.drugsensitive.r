rm(list = ls())
setwd('/home/data/project/56.LZPJ-1003-6/')
file.dir = '21_DrugSensitive'
if (! dir.exists(file.dir)){
  dir.create(file.dir)
}
setwd(file.dir)
dat <- read.csv('../00_rawdata/dat.fpkm.tcga.csv',row.names = 1,check.names = F)
dat <- log2(dat + 1)
group <- read.delim2('../08_risk/risk.xls') %>% dplyr::select(c('id','riskScore'))
str(group)
group$riskScore <- as.numeric(group$riskScore) 
group$group <- ifelse(group$riskScore > median(group$riskScore),'High risk','Low risk')
colnames(group) <- c('sample','riskScore','group')
dat <- dat[,group$sample]
case.sample <- group$sample[which(group$group=='High risk')]
control.sample <- group$sample[which(group$group=='Low risk')]
library(oncoPredict)
library(data.table)
library(gtools)
library(reshape2)
library(ggpubr)
library(reshape2)
library(ggpubr)
th=theme(axis.text.x = element_text(angle = 45,vjust = 0.5))
dir='../../../files/IC50/DataFiles/Training Data/'
GDSC1_Expr = readRDS(file=file.path(dir,'GDSC1_Expr (RMA Normalized and Log Transformed).rds'))
GDSC1_Res = readRDS(file = file.path(dir,"GDSC1_Res.rds"))
GDSC1_Res <- exp(GDSC1_Res) 
alldrug <- data.frame(colnames(GDSC1_Res))
model_expr <- dat[,group$sample]
testExpr<- as.matrix(model_expr)
dim(testExpr)  

calcPhenotype(trainingExprData = GDSC1_Expr,
              trainingPtype = GDSC1_Res,
              testExprData = testExpr,
              batchCorrect = 'eb',  #   "eb" for ComBat  
              powerTransformPhenotype = TRUE,
              removeLowVaryingGenes = 0.2,
              minNumSamples = 5, 
              printOutput = TRUE, 
              removeLowVaringGenesFrom = 'rawData' )
result <- read.csv('calcPhenotype_Output/DrugPredictions.csv',row.names = 1)

gdsc.pred.auc <- t(result)
top.risk <- case.sample
bot.risk <- control.sample
gdsc.log2fc <- c()
##low/high

for (i in 1:nrow(gdsc.pred.auc)) { 
  d <- rownames(gdsc.pred.auc)[i] 
  a <- mean(as.numeric(gdsc.pred.auc[d,top.risk])) 
  b <- mean(as.numeric(gdsc.pred.auc[d,bot.risk])) 
  fc <- b/a  
  log2fc <- log2(fc)
  names(log2fc) <- d  
  gdsc.log2fc <- c(gdsc.log2fc,log2fc)}
gdscfc <- as.data.frame(gdsc.log2fc)
write.csv(gdscfc,file = 'gdscLog2FC.csv',row.names = T)
candidate.gdsc <- gdsc.log2fc[abs(gdsc.log2fc) > 0.3] # 这里我调整了阈值，控制结果数目
##54
gdsc.cor <- gdsc.cor.p <- c()
for (i in 1:nrow(gdsc.pred.auc)) { 
  d <- rownames(gdsc.pred.auc)[i] 
  a <- as.numeric(gdsc.pred.auc[d,group$sample])
  b <- as.numeric(group$riskScore)  
  r <- cor.test(a,b,method = "spearman")$estimate; names(r) <- d 
  p <- cor.test(a,b,method = "spearman")$p.value; names(p) <- d 
  gdsc.cor <- c(gdsc.cor,r) 
  gdsc.cor.p <- c(gdsc.cor.p,p)}
gdsc.cor.p <- gdsc.cor.p + 1e-10
correlation <- data.frame(gdsc.cor,gdsc.cor.p)
write.csv(correlation,file = 'correlation.gdsc.csv',row.names = T)
candidate.gdsc2 <- gdsc.cor[abs(gdsc.cor)  > 0.3]  
gdsc.candidate <- intersect(names(candidate.gdsc),names(candidate.gdsc2))
write.csv(gdsc.candidate,file = 'gdsc.candiate.csv',row.names = F)

#绘制相关性棒棒糖图# 设置颜色
darkblue <- "#0772B9"
lightblue <- "#48C8EF"
cor.data <- data.frame(drug = gdsc.candidate,
                       r = gdsc.cor[gdsc.candidate],
                       p = -log10(gdsc.cor.p[gdsc.candidate]))
p1 <- ggplot(data = cor.data,aes(r,forcats::fct_reorder(drug,r,.desc = T))) +
  geom_segment(aes(xend=0,yend=drug),linetype = 2) +
  geom_point(aes(size=p),col = darkblue) +  scale_size_continuous(range =c(2,8)) +
  theme_classic() +  
  labs(x = "Correlation coefficient", y = "", 
       size = bquote("-log"[10]~"("~italic(P)~"-value)")) + 
  theme(legend.position = "bottom",  
        axis.line.y = element_blank())
p1
gdsc.boxdata <- NULL
for (d in gdsc.candidate) { 
  a <- log2(as.numeric(gdsc.pred.auc[d,top.risk]) +1)
  b <- log2(as.numeric(gdsc.pred.auc[d,bot.risk]) +1)
  p <- wilcox.test(a,b)$p.value  
  s <- as.character(cut(p,c(0,0.001,0.01,0.05,1),labels = c("***","**","*","")))  
  gdsc.boxdata <- rbind.data.frame(gdsc.boxdata, 
                                   data.frame(drug = d,  
                                              auc = c(a,b),     
                                              p = p,             
                                              s = s,             
                                              group = rep(c("High risk","Low risk"),
                                                          c(length(top.risk),length(bot.risk))), 
                                              stringsAsFactors = F),                                
                                   stringsAsFactors = F)
}
#绘制显著差异箱线图
gdsc.boxdata$group <- factor(gdsc.boxdata$group,levels = c('Low risk','High risk'))
p3 <- ggplot(gdsc.boxdata, aes(drug, auc, fill=group)) + 
  geom_boxplot(aes(col = group),outlier.shape = NA) + 
  geom_text(aes(drug, y=max(auc)),               
            label=gdsc.boxdata$s,        
            data=gdsc.boxdata,            
            inherit.aes=F) + 
  scale_fill_manual(values = c(darkblue, lightblue)) + 
  scale_color_manual(values = c(darkblue, lightblue)) +  
  xlab(NULL) + ylab("Estimated AUC value") +
  theme_classic() +  
  theme(axis.text.x = element_text(angle = 75, hjust = 0.5,vjust = 0.5,size = 10),  
        legend.position = "bottom",    
        legend.title = element_blank())
dat <- ggplot_build(p3)$data[[1]]
p3 <- p3 + geom_segment(data=dat, aes(x=xmin, xend=xmax, y=middle, yend=middle),
                        color="white", inherit.aes = F)  
p3


#进行拼图
library(cowplot)
p5 <- plot_grid(p1, p3, labels=c("A","B"),    
                ncol=2,      
                rel_widths = c(2, 3)) #左右两列的宽度比例#保存图片 
p5
ggsave(p5,filename = "01.drug.pdf",width = 15,height = 7)
ggsave(p5,filename = "01.drug.png",width = 15,height = 7,units = 'in',dpi = 300,bg = 'white')






