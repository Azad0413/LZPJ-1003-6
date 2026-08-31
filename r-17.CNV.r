rm(list = ls())
setwd('/home/data/project/56.LZPJ-1003-6/')
file.dir = '17_CNV'
if (! dir.exists(file.dir)){
  dir.create(file.dir)
}
setwd(file.dir)

##PART B 基因组特征景观 gistic------

options(stringsAsFactors = F)
options(scipen = 200)
## 数据下载和整理
library(SummarizedExperiment)
library(TCGAbiolinks)
query <- GDCquery(
  project = "TCGA-CESC",
  data.category = "Copy Number Variation",
  data.type = "Masked Copy Number Segment")

GDCdownload(query)  # 下载
GDCdownload(query, method = "api")

CESC_CNV_download <- GDCprepare(query = query, save = TRUE, save.filename = "CESC_CNV_download.rda")

#读取rda文件
A=load("CESC_CNV_download.rda")
tumorCNV <- eval(parse(text = A))
colnames(tumorCNV)
tumorCNV=tumorCNV[,c('Sample','Chromosome','Start','End','Num_Probes','Segment_Mean')]
colnames(tumorCNV) <- c('Sample','Chromosome','Start Position','End Position','Num markers','Seg.CN')
tumorCNV$Sample <- substr(tumorCNV$Sample,1,16)

risk <- read.delim2('../08_risk/risk.xls')%>%select(c('id','risk'))
High.sample <- risk$id[which(risk$risk==0)]
Low.sample <- risk$id[which(risk$risk==1)]
high.cnv <- tumorCNV[tumorCNV$Sample%in%High.sample,]
low.cnv <- tumorCNV[tumorCNV$Sample%in%Low.sample,]

##marker file下载和处理
# If you are using Masked Copy Number Segment for GISTIC analysis, please only keep probesets with freqcnv =FALSE”
marker.file <- read.delim2('snp6.na35.remap.hg38.subset.txt.gz')
##提取freqcnv=FALSE的数据，并整理成标准格式
marker.file <- marker.file[which(marker.file$freqcnv=='FALSE'),]
colnames(marker.file)
marker.file <- marker.file[,c('probeid','chr','pos')]
colnames(marker.file) <- c('Marker Name','Chromosome','Marker Position')
write.table(marker.file,file = 'marker_file.txt',sep = '\t',quote = F,row.names = F)

##检查数据
# 读取你的 segmentation 文件
df <- high.cnv

# 确保数据格式正确
df$`Start Position` <- as.numeric(df$`Start Position`)
df$`End Position` <- as.numeric(df$`End Position`)

library(dplyr)
# 确保按样本和染色体排序
df <- df %>%
  arrange(Sample, Chromosome, `Start Position`, `End Position`)
# 标记是否有重叠（对每个 Sample + Chromosome 分组）
df <- df %>%
  group_by(Sample, Chromosome) %>%
  mutate(prev_end = lag(`End Position`),
         overlap = !is.na(prev_end) & `Start Position` < prev_end) %>%
  ungroup()
# 查看有重叠的行
overlapping_rows <- df %>% filter(overlap)
cat("有重叠的行数：", nrow(overlapping_rows), "\n")

# 查看有重叠的样本
overlapping_samples <- unique(overlapping_rows$Sample)
cat("有重叠的样本数：", length(overlapping_samples), "\n")
df_clean <- df %>% filter(!Sample %in% overlapping_samples)
high.cnv <- high.cnv[which(high.cnv$Sample %in% df_clean$Sample),]
write.table(high.cnv,file = 'Segmentation_High.txt',sep = '\t',quote = F,row.names = F)


df <- low.cnv

# 确保数据格式正确
df$`Start Position` <- as.numeric(df$`Start Position`)
df$`End Position` <- as.numeric(df$`End Position`)

library(dplyr)
# 确保按样本和染色体排序
df <- df %>%
  arrange(Sample, Chromosome, `Start Position`, `End Position`)
# 标记是否有重叠（对每个 Sample + Chromosome 分组）
df <- df %>%
  group_by(Sample, Chromosome) %>%
  mutate(prev_end = lag(`End Position`),
         overlap = !is.na(prev_end) & `Start Position` < prev_end) %>%
  ungroup()
# 查看有重叠的行
overlapping_rows <- df %>% filter(overlap)
cat("有重叠的行数：", nrow(overlapping_rows), "\n")

# 查看有重叠的样本
overlapping_samples <- unique(overlapping_rows$Sample)
cat("有重叠的样本数：", length(overlapping_samples), "\n")
df_clean <- df %>% filter(!Sample %in% overlapping_samples)
low.cnv <- low.cnv[which(low.cnv$Sample %in% df_clean$Sample),]

write.table(low.cnv,file = 'Segmentation_Low.txt',sep = '\t',quote = F,row.names = F)

#BiocManager::install('BSgenome.Hsapiens.UCSC.hg38')
library(BSgenome.Hsapiens.UCSC.hg38) # 加载R包
df <- data.frame(chromName = seqnames(BSgenome.Hsapiens.UCSC.hg38), # 染色体名字
                 chromlength = seqlengths(BSgenome.Hsapiens.UCSC.hg38)# 每条染色体长度
)
df$chromNum <- 1:length(df$chromName) # 染色体名字纯数字版，为了和scores.gistic里面的对应

# 我们用的原始CNV文件是没有性染色体信息的
df <- df[1:22,] # 只要前22条染色体信息
df
str(df)
# 小发现，在用cumsum前要把int变成numeric
df$chromlengthCumsum <- cumsum(as.numeric(df$chromlength)) # 染色体累加长度

# 得到每条染色体从0开始的起始坐标
df$chormStartPosFrom0 <- c(0,df$chromlengthCumsum[-nrow(df)])

# 计算每条染色体中间位置坐标，用来最后加文字
tmp_middle <- diff(c(0,df$chromlengthCumsum)) / 2
df$chromMidelePosFrom0 <- df$chormStartPosFrom0 + tmp_middle

df
###HIGH RISK------
scores <- read.table("High/scores.gistic",sep="\t",header=T,stringsAsFactors = F)

head(scores)

chromID <- scores$Chromosome

scores$StartPos <- scores$Start + df$chormStartPosFrom0[chromID]
scores$EndPos <- scores$End + df$chormStartPosFrom0[chromID]
range(scores$frequency)
## [1] 0.010204 0.816327
scores[scores$Type == "Del", "frequency"] <- scores[scores$Type == "Del", "frequency"] * -1

range(scores$frequency)

library(ggplot2)
library(ggsci)
df$ypos <- rep(c(0.2,0.25),11)
high.plot <- ggplot(scores, aes(StartPos, frequency))+
  geom_area(aes(group=Type, fill=Type))+
  scale_fill_lancet(guide=guide_legend(reverse = T),name="Type")+
  geom_vline(data = df ,mapping=aes(xintercept=chromlengthCumsum),linetype=2)+
  geom_text(data = df,aes(x=chromMidelePosFrom0,y=ypos,label=chromName))+
  scale_x_continuous(expand = c(0,-1000),limits = c(0,2.9e9),name = NULL,labels = NULL)+
  ylim(-0.6,0.9)+scale_fill_manual(values = c('#134857','#bf3553'))+
  theme_minimal()+
  labs(title = "High risk",y='Frequency')+
  theme(legend.position = "top",
        axis.text.y = element_text(color = "black",size = 14),
        axis.title.y = element_text(color = "black",size = 16),
        title = element_text(size = 15)
  )

high.plot
ggsave(high.plot,filename = '01.High.GISTIC.pdf',w=14,h=6)
ggsave(high.plot,filename = '01.High.GISTIC.png',w=14,h=6,units = 'in',dpi = 300,bg = 'white')

###LOW RISK------
scores <- read.table("Low/scores.gistic",sep="\t",header=T,stringsAsFactors = F)

head(scores)

chromID <- scores$Chromosome

scores$StartPos <- scores$Start + df$chormStartPosFrom0[chromID]
scores$EndPos <- scores$End + df$chormStartPosFrom0[chromID]
range(scores$frequency)

scores[scores$Type == "Del", "frequency"] <- scores[scores$Type == "Del", "frequency"] * -1

range(scores$frequency)
library(ggplot2)
library(ggsci)
df$ypos <- rep(c(0.2,0.25),11)
low.plot <- ggplot(scores, aes(StartPos, frequency))+
  geom_area(aes(group=Type, fill=Type))+
  scale_fill_lancet(guide=guide_legend(reverse = T),name="Type")+
  geom_vline(data = df ,mapping=aes(xintercept=chromlengthCumsum),linetype=2)+
  geom_text(data = df,aes(x=chromMidelePosFrom0,y=ypos,label=chromName))+
  scale_x_continuous(expand = c(0,-1000),limits = c(0,2.9e9),name = NULL,labels = NULL)+
  ylim(-0.7,1)+scale_fill_manual(values = c('#134857','#bf3553'))+
  theme_minimal()+
  labs(title = "Low risk",y='Frequency')+
  theme(legend.position = "top",
        axis.text.y = element_text(color = "black",size = 14),
        axis.title.y = element_text(color = "black",size = 16),
        title = element_text(size = 15)
  )

low.plot
ggsave(low.plot,filename = '02.Low.GISTIC.pdf',w=14,h=6)
ggsave(low.plot,filename = '02.Low.GISTIC.png',w=14,h=6,units = 'in',dpi = 300,bg = 'white')

