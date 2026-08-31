rm(list = ls())
setwd('/home/data/project/56.LZPJ-1003-6/')
file.dir = '03_candigene'
if (! dir.exists(file.dir)){
  dir.create(file.dir)
}
setwd(file.dir)

deg <- read.csv('../02_DEGs/DEG_sig.csv',row.names = 1)
wgcna <- read.csv('../01_WGCNA/all.module.genes.csv')
table(wgcna$Module)
wgcna <- subset(wgcna,Module %in% c('blue','pink','salmon'))

candi <- data.frame(symbol = intersect(rownames(deg),wgcna$Gene))
write.csv(candi,file = 'candigene.csv',row.names = F,quote = F)

library(ggvenn)
mydata<-list('DEGs'=rownames(deg),'Zinc Homeostasis' = wgcna$Gene)
venn_plot <- ggvenn(mydata, c('DEGs','Zinc Homeostasis'),
                    fill_color = c("#7A9DB3", '#C27C88'),
                    show_percentage = F,
                    stroke_alpha = 0.5,
                    stroke_size = 0.3,
                    text_size = 4,
                    set_name_size = 5,
                    stroke_color = "black",
                    stroke_linetype = "solid",
                    set_name_color = c("#7A9DB3", '#C27C88'),
                    text_color = 'black')

print(venn_plot)
# 保存为 PDF
pdf('01.venn.pdf', w = 6, h = 6)
print(venn_plot)
dev.off()

png('01.venn.png',w=6,h=6,units = 'in',res = 300,bg = 'white')
print(venn_plot)
dev.off()

