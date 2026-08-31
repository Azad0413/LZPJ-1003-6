rm(list = ls())
setwd("/home/data/project/56.LZPJ-1003-6/")
file.dir = '24_Disease'
if (! dir.exists(file.dir)){
  dir.create(file.dir)
}
setwd(file.dir)

gene <- read.csv('../07_Lasso/lasso_genes.csv',header = F)
load('../00_rawdata/output_pancancer_xena/TCGA_pancancer_mrna_clin.rdata')
colnames(tcga_mrna_clin)
phenotype <- cbind(tcga_mrna_clin[,c(1:34)],tcga_mrna_clin[,gene$V1])
# colnames(phenotype)[c(4,5,7,10)] <- c('Age','Gender','Stage','Grade')
write.csv(phenotype,file = 'phenotype.csv')
clinical <- phenotype

survival <- clinical[,c('sample_id','project','OS','OS.time',gene$V1)]%>%as.data.frame()%>%column_to_rownames(var='sample_id')
library(tidyverse)
survival <- clinical[,c('sample_id','project','OS','OS.time',gene$V1)]%>%as.data.frame() %>%
  # 这个分组你可以任意指定，并不一定要tumor、normal
  mutate(sample_type=ifelse(as.numeric(substr(.$sample_id,14,15))<10,"tumor","normal"))
survival <- survival[which(survival$sample_type == 'tumor'),]

project <- c('BRCA','OV','UCEC','UCS')
# project <- unique(survival$project)
table(survival$project)
##PART A 单因素cox---------
library(survival)
library(survminer)
covariates <- gene$V1  # 包含3个基因：SERPINB4, GLTP, HLF


uncox.res <- list()

for (i in seq_along(project)) {
  cox.dat <- survival[survival$project == project[i], ]
  
  univ_formulas <- sapply(covariates, function(x) as.formula(paste("Surv(OS.time, OS) ~", x)))
  
  univ_models <- lapply(univ_formulas, function(x) try(coxph(x, data = cox.dat), silent = TRUE))
  
  univ_results <- lapply(univ_models, function(model){
    if (inherits(model, "try-error")) {
      return(c("p.value" = NA, "HR (95% CI for HR)" = NA))
    }
    
    s <- summary(model)
    # p.value <- signif(s$wald["pvalue"], digits = 3)
    p.value <- signif(s$wald["pvalue"][[1]], digits = 3)
    HR <- signif(s$coef[2], digits = 4)
    HR.confint.lower <- signif(s$conf.int[,"lower .95"], 4)
    HR.confint.upper <- signif(s$conf.int[,"upper .95"], 4)
    HR.text <- paste0(HR, " (", HR.confint.lower, "-", HR.confint.upper, ")")
    
    res <- c("p.value" = p.value, "HR (95% CI for HR)" = HR.text)
    return(res)
  })
  res_mod <- as.data.frame(do.call(rbind, univ_results), check.names = FALSE)
  res_mod$gene <- covariates
  res_mod$project <- project[i]
  res_mod <- res_mod[, c("project", "gene", "p.value", "HR (95% CI for HR)")]
  
  uncox.res[[i]] <- res_mod
}

# 合并所有癌种的结果
result.all <- do.call(rbind, uncox.res)

# 保存
write.csv(result.all, file = "uncox.result.all.genes.csv", row.names = FALSE)

library(dplyr)
library(tidyr)
library(ggplot2)

# 拆分 HR 区间信息
result.plot <- result.all %>%
  separate(`HR (95% CI for HR)`, into = c("HR", "CI"), sep = " ", remove = FALSE) %>%
  separate(CI, into = c("lower", "upper"), sep = "-", remove = TRUE) %>%
  mutate(
    HR = as.numeric(HR),
    lower = as.numeric(gsub("\\(", "", lower)),
    upper = as.numeric(gsub("\\)", "", upper)),
    p.value = as.numeric(p.value),
    project_gene = paste(project, gene, sep = "_")
  )

library(forestplot)
library(grid)

# 格式化HR字符串
hz <- paste0(
  sprintf("%.2f", result.plot$HR), " (",
  sprintf("%.2f", result.plot$lower), "-",
  sprintf("%.2f", result.plot$upper), ")"
)

# 表格文本
tabletext <- cbind(
  c('Porject',result.plot$project),
  c("Gene", result.plot$gene),
  c("p value", ifelse(result.plot$p.value < 0.001, "<0.001", sprintf("%.3f", result.plot$p.value))),
  c("Hazard Ratio (95% CI)", hz)
)
# 构造 horizontal 分界线
line_list <- list(
  "1" = gpar(lwd = 1.5, col = "black")
)
line_list[[as.character(nrow(result.plot) + 2)]] <- gpar(lwd = 1.5, col = "black")
tabletext[,1][c(3,4,6,7,9,10,12,13)] <- NA
pdf(file = "01.univariate_cox_forest.pdf", height = 5, width = 8, onefile = F)
forestplot(
  labeltext = tabletext,
  mean = c(NA, result.plot$HR),
  lower = c(NA, result.plot$lower),
  upper = c(NA, result.plot$upper),
  is.summary = c(TRUE, rep(FALSE, nrow(result.plot))),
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

png(file = "01.univariate_cox_forest.png", height = 5, width = 8, units = 'in',res = 300,bg = 'white')
forestplot(
  labeltext = tabletext,
  mean = c(NA, result.plot$HR),
  lower = c(NA, result.plot$lower),
  upper = c(NA, result.plot$upper),
  is.summary = c(TRUE, rep(FALSE, nrow(result.plot))),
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

