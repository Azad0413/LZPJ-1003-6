rm(list = ls())
setwd('/home/data/project/56.LZPJ-1003-6/')
file.dir = '05_enrichment'
if (! dir.exists(file.dir)){
  dir.create(file.dir)
}
setwd(file.dir)
library(clusterProfiler)
library(org.Hs.eg.db)
library(ggplot2)
library(enrichplot)
library(GOplot)
candi <- read.csv('../03_candigene/candigene.csv')
gene_transform <- bitr(candi$symbol,
                       fromType = "SYMBOL",
                       toType = c("ENTREZID",'ENSEMBL'),
                       OrgDb = "org.Hs.eg.db")
ego <- enrichGO(gene = gene_transform$ENTREZID,
                OrgDb = org.Hs.eg.db,
                keyType = "ENTREZID",
                ont = "ALL",
                pAdjustMethod = "BH",
                pvalueCutoff = 0.05,
                qvalueCutoff = 1,
                readable = TRUE)
write.csv(ego,file = "GO.csv",row.names = F)
library(enrichplot)
library(clusterProfiler)
library(ggplot2)
library(dplyr)

df <- as.data.frame(ego)  # 转换为数据框
df_plot <- df %>% 
  arrange(p.adjust) %>% 
  group_by(ONTOLOGY) %>% 
  slice_head(n = 5) %>% 
  ungroup()

# 自定义颜色
ontology_colors <- c("CC" = "#A6C1D9", "BP" = "#88A97A", "MF" = "#C98C70")

# 绘图
p <- ggplot(df_plot, aes(x = -log10(p.adjust), y = reorder(Description, -p.adjust))) +
  geom_point(aes(size = Count, color = ONTOLOGY), alpha = 0.8) +
  scale_color_manual(values = ontology_colors) +
  scale_size_continuous(range = c(3, 10)) +
  labs(
    x = "-log10(p.adjust)",
    y = NULL,
    title = "GO Enrichment",
    color = "Ontology",
    size = "Gene Count"
  ) +
  theme_bw(base_size = 14) +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold"),
    axis.text = element_text(face = "bold"),
    legend.title = element_text(face = "bold")
  )
p
# 
ggsave('01.GO_dot.png',p,width =8,height = 6,units = 'in',dpi = 300,bg = 'white')
ggsave('01.GO_dot.pdf',p,width =8,height = 6)
upsetplot(ego)
## KEGG富集分析（气泡图）
kk <- enrichKEGG(gene = gene_transform$ENTREZID,
                 keyType = "kegg",
                 organism = "hsa",
                 pAdjustMethod = "BH",
                 pvalueCutoff = 0.05,
                 qvalueCutoff = 1,minGSSize = 1)
kk <- setReadable(kk, OrgDb = org.Hs.eg.db, keyType="ENTREZID")
res <- kk@result
write.csv(kk@result,file = "KEGG.csv",row.names = F)

kk_dot <- dotplot(kk, showCategory=15,label_format = 50,color = "p.adjust")+
  scale_fill_gradient(high = "#C98C70", low = "#5D80AE")+ ggtitle(label = 'KEGG Enrichment')+
  theme_bw(base_size = 14) +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold"),
    axis.text = element_text(face = "bold"),
    legend.title = element_text(face = "bold")
  )
kk_dot

ggsave('02.KEGG_dot.png',kk_dot,width =7,height = 4,units = 'in',dpi = 300)
ggsave('02.KEGG_dot.pdf',kk_dot,width =7,height = 4)


