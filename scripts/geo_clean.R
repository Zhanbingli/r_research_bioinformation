# 设定文件路径
file_path <- "GSE114564/GSE114564_Liver_Cancer_FPKM.txt.gz"

# 读取数据，假设第一列是基因标识，后面每列是一个样本
fpkm <- read.delim(file_path, header = TRUE, row.names = 1, check.names = FALSE)
raw_df <- read.delim(
  file = file_path,
  header = TRUE,
  check.names = FALSE,
  stringsAsFactors = FALSE
)
dim(raw_df)
head(raw_df)
# 统计重复的基因 ID
table(raw_df[[1]])
dup_ids <- names(table(raw_df[[1]]))[table(raw_df[[1]]) > 1]
length(dup_ids)  # 有多少个基因 ID 是重复的

# 示例：只打印前 10 个重复的 ID
head(dup_ids, 10)
# 1. 加载 limma
library(limma)

# 2. 准备表达矩阵和基因 ID 向量
expr_mat <- as.matrix(raw_df[, -1, drop=FALSE])  # 除去第一列，转成矩阵
gene_ids  <- raw_df[[1]]                         # 第一列基因 ID

# 3. 调用 avereps：按 gene_ids 对相同基因行取均值
expr_collapsed <- avereps(expr_mat, ID = gene_ids)

# 4. 查看结果
dim(expr_collapsed)     # 行数应等于唯一的 gene_ids 数量
head(expr_collapsed[, 1:5])
# 假设 expr_collapsed 是你去重后的矩阵，行为基因，列为样本
dim(expr_collapsed)

# 只保留 FPKM ≥ 1 的基因在 ≥50% 样本中
keep <- rowSums(expr_collapsed >= 1) >= (ncol(expr_collapsed) * 0.5)
expr_filt <- expr_collapsed[keep, ]
dim(expr_filt)
#log2转换，使其接近正太分布
log2_fpkm <- log2(expr_filt + 1)
# 箱线图
boxplot(log2_fpkm, las=2, cex.axis=0.7,
        main="log2(FPKM+1) 分布（样本）")

# 密度图
library(ggplot2)
df_melt <- reshape2::melt(log2_fpkm)
ggplot(df_melt, aes(x=value, color=Var2)) +
  geom_density() +
  labs(title="密度分布", x="log2(FPKM+1)", y="密度") +
  theme(legend.position="none")
#pca
pca <- prcomp(t(log2_fpkm), scale.=TRUE)
plot(pca$x[,1:2], 
     xlab="PC1", ylab="PC2",
     main="PCA: 样本投影")

#读取样本信息
# 读入 clinical_data

sample_info <- readRDS("data_clean/clinical_cleaned.rds")

# 查看前几行
head(sample_info)
all(sample_info$sample_id %in% colnames(expr_filt))
# 如果返回 FALSE，就需要检查样本名字是否完全一致（大小写、下划线等）
# 按表达矩阵的列名顺序将 sample_info 排序
sample_info <- sample_info[ match(colnames(expr_filt), sample_info$sample_id), ]
rownames(sample_info) <- sample_info$sample_id
# 把 Group 转成 factor
sample_info$group <- factor(sample_info$group)

# 构建设计矩阵
design <- model.matrix(~ group, data = sample_info)
colnames(design)
# 通常会得到 (Intercept) 和 GroupTumor 这样的列名
head(design)

#差异分析
library(edgeR)
library(limma)

# 4.1 构建 DGEList 并标准化
dge <- DGEList(counts = expr_filt)
dge <- calcNormFactors(dge)

# 4.2 voom 变换
design <- model.matrix(~ group, data = sample_info)
v <- voom(dge, design = design, plot = TRUE)

# 4.3 拟合 & 统计检验
fit <- lmFit(v, design)
fit <- eBayes(fit)
res <- topTable(fit, coef=2, number=Inf, adjust.method="BH")
head(res)
# 4.4 查看显著基因
sig <- res[res$adj.P.Val < 0.05 & abs(res$logFC) > 1, ]
head(sig)
bms1p8 <- "BMS1P8"
bms1p8 %in% rownames(sig)
#差异基因注解
library(biomaRt)
mart <- useMart(
  biomart = "ensembl",
  dataset = "hsapiens_gene_ensembl",
  host    = "https://asia.ensembl.org"
)
mart <- useMart("ensembl", dataset="hsapiens_gene_ensembl")
anno <- getBM(
  attributes = c("ensembl_gene_id","hgnc_symbol","entrezgene_id"),
  filters    = "ensembl_gene_id",
  values     = rownames(sig),
  mart       = mart
)
head(anno)
sig_annot <- merge(sig, anno, by.x="row.names", by.y="ensembl_gene_id")
head(sig_annot)
#功能富集
library(clusterProfiler)
gene_symbols <- rownames(sig)
head(gene_symbols)
gene_df <- bitr(
  gene_symbols,
  fromType = "SYMBOL",
  toType   = "ENTREZID",
  OrgDb     = org.Hs.eg.db
)
head(gene_df)

BiocManager::install("org.Hs.eg.db")

library(org.Hs.eg.db)

# pull out the ENTREZID column (not SYMBOL!)
de_entrez <- gene_df$ENTREZID

# drop any NAs (genes that didn’t map)
de_entrez <- de_entrez[!is.na(de_entrez)]
head(de_entrez)
# run GO on true Entrez IDs
library(clusterProfiler)
ego <- enrichGO(
  gene          = de_entrez,
  OrgDb         = org.Hs.eg.db,
  keyType       = "ENTREZID",
  ont           = "BP",
  pAdjustMethod = "BH",
  qvalueCutoff  = 0.05
)

barplot(ego, showCategory=20, title="GO BP 富集")
#可视化
sig_df <- res %>% 
  mutate(SYMBOL = rownames(.))

# 2) map SYMBOL → ENTREZID
gene_df <- bitr(
  sig_df$SYMBOL,
  fromType = "SYMBOL",
  toType   = "ENTREZID",
  OrgDb     = org.Hs.eg.db
)

# 3) left‐join so we keep all 1935 rows
sig_annot <- sig_df %>% 
  left_join(gene_df, by = "SYMBOL")

# check dimensions
dim(sig_annot)
library(EnhancedVolcano)

EnhancedVolcano(
  sig_annot,
  lab     = sig_annot$SYMBOL,   # length = nrow(sig_annot)
  x       = "logFC",
  y       = "P.Value",
  pCutoff = 0.05,
  FCcutoff= 1
)
#去重和并通路
ego2 <- simplify(ego, cutoff = 0.6, by = "p.adjust", select_fun = min)
#挑选前10基因
top_ego  <- ego2[order(ego2$p.adjust), ][1:10, ]
head(top_ego)
write.csv(top_ego, "results/top10_GO.csv", row.names = FALSE)
#可视化
library(enrichplot)

ego2@result <- ego2@result %>%
  arrange(p.adjust) %>%
  slice(1:10)

# now ego2 is still an enrichResult, but with only 10 terms
pdf("figures/dotplot_top10_GO.pdf", 6,4)
dotplot(ego2,
        font.size = 10)
dev.off()

# 1. (Optional) drop rows with missing ENTREZID
clean   <- sig_annot %>% filter(!is.na(ENTREZID))
clean <- sig_annot %>% filter(!is.na(SYMBOL))

# 2. (Optional) if there are duplicates, keep the first occurrence
clean   <- clean %>% distinct(ENTREZID, .keep_all = TRUE)
clean <- clean |> distinct(SYMBOL, .keep_all = TRUE)
# 3. build your named vector in one step
geneList <- setNames(clean$logFC, clean$SYMBOL)

# 4. (Optional) sort by decreasing logFC, so the biggest changes come first
geneList <- sort(geneList, decreasing = TRUE)

# 1) Create the cnetplot and assign to an object
p <- cnetplot(
  ego2,
  showCategory = 10,
  foldChange   = geneList,
  # repel labels to avoid overlap (optional)
  repel        = TRUE
) +
  scale_color_gradient2(
    low      = "blue",
    mid      = "white",
    high     = "red",
    midpoint = 0
  ) +
  theme_minimal(base_size = 12)

# 2) Save it to file
ggsave(
  filename = "figures/cnetplot_top10.png",
  plot     = p,        # <- specify the plot object
  dpi      = 300,
  width    = 8,
  height   = 6
)

cnetplot(ego2, showCategory = 10, foldChange = geneList) +
  ggplot2::ggsave("figures/cnetplot_top10.png", dpi = 300, width = 8, height = 6)

library(GOSemSim)
ego2@result <- ego2@result %>%
  arrange(p.adjust) %>%
  slice(1:10)
class(ego2)


sim <- pairwise_termsim(ego2)        # 语义相似度矩阵
head(sim)
# 检查包版本
packageVersion("enrichplot")
packageVersion("clusterProfiler")

# 检查sim对象的类型
class(sim)
head(sim)
emapplot(sim, showCategory = 10, layout = "kk")
## Manual：看图，给 2‒3 个簇起名字，例如 “Complement / Humoral Immunity”
## 从 top10 富集里抽所有基因
ego2
hub_pool <- unique(unlist(strsplit(ego2@result$geneID, "/")))
head(hub_pool）#通路富集的基因

deg <- sig_annot$ENTREZID[sig_annot$adj.P.Val < 0.05 & abs(sig_annot$logFC) > 1]
head(deg)   #差异表达的基因
seed_path <- top_ego$geneID
seed <- intersect(deg, top_ego$geneID)       # 你的 10–20 个 hub
head(seed)
count(seed_path)
sdb <- STRINGdb$new(version = "12", species = 9606,
                    score_threshold = 400)

mapped <- sdb$map(data.frame(ENTREZID = seed_path),
                  "ENTREZID", removeUnmappedRows = TRUE)

## 导出与 Cytoscape 对接
ppi   <- sdb$get_interactions(mapped$STRING_id)
write.table(ppi, "results/STRING_ppi.txt",
            sep = "\t", quote = FALSE, row.names = FALSE)
head(ppi)
## 用 STRINGdb 查询
BiocManager::install("STRINGdb")
library(STRINGdb)

## 1. 只保留最想看的“核心基因”

ppi  <- string_db$get_interactions(seed)

## 2. 去掉重复行
ppi  <- unique(ppi)

## 3. 提高置信度
ppi  <- subset(ppi, combined_score >= 700)

## 4. (可选) 把 ENSP 转回 SYMBOL，便于 Cytoscape 标签
ens2sym <- string_db$get_aliases(ppi$from)
ppi$gene_from <- ens2sym[ match(ppi$from, ens2sym$protein_external_id), "alias" ]
ppi$gene_to   <- ens2sym[ match(ppi$to,   ens2sym$protein_external_id), "alias" ]

write.table(ppi, "results/STRING_ppi_filtered.txt",
            sep = "\t", quote = FALSE, row.names = FALSE)