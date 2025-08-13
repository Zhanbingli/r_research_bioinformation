## =========================
## TCGA-LIHC 表达矩阵一键分析
## 假设文件: tcga_lihc_ltpm.rds  (log2-TPM)
## 主要依赖: data.table, dplyr, ggplot2, limma, fgsea, msigdbr, uwot
## =========================

## ---- 0) 准备环境与函数 ----
pkgs <- c("data.table","dplyr","ggplot2","ggrepel","matrixStats",
          "limma","fgsea","msigdbr","uwot","stringr","readr")
new  <- pkgs[!pkgs %in% installed.packages()[,"Package"]]
if(length(new)) install.packages(new, dependencies = TRUE)
invisible(lapply(pkgs, library, character.only = TRUE))

dir.create("lihc_out", showWarnings = FALSE)

msg <- function(...) cat(format(Sys.time(), "%H:%M:%S"), "-", sprintf(...), "\n")

## 解析 TCGA 样本条形码的 sample type：
## TCGA-AB-1234-01A... -> 01=Primary Tumor; 11=Solid Tissue Normal
tcga_sample_type <- function(barcode){
  # 允许输入: "TCGA-XX-XXXX-01A-..." 或 "TCGA-XX-XXXX-01"
  code <- NA_character_
  s <- strsplit(barcode, "-|\\.")[[1]]
  if(length(s) >= 4){
    # 第四段前两字符通常是 type code
    code <- substr(s[4], 1, 2)
  } else if(length(s) == 3) {
    # 有些只有三段，第三段前两位也可能是 type code
    code <- substr(s[3], 1, 2)
  }
  dplyr::case_when(
    code %in% c("01","02","03","05","06","07","08","09","10") ~ "Tumor",
    code %in% c("11","12","13","14","15","16","17","18","20") ~ "Normal",
    TRUE ~ "Unknown"
  )
}

## ---- 1) 读取表达矩阵 ----
msg("Loading RDS ...")
expr <- readRDS("data_clean/tcga_lihc_ltpm.rds")
se <- readRDS("data_raw/tcga_lihc_fpkm.rds")
stopifnot(inherits(se, "SummarizedExperiment"))

if (all(rownames(expr) == as.character(1:nrow(expr)))) {
  message("ltpm 行名丢失，已用 se$rownames 进行补回")
  rownames(expr) <- rownames(se)            # **关键一步**
}
if (grepl("^ENSG", rownames(expr)[1])) {
  if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
  for (pkg in c("AnnotationDbi","org.Hs.eg.db")) {
    if (!requireNamespace(pkg, quietly = TRUE)) BiocManager::install(pkg, ask = FALSE)
  }
  library(AnnotationDbi); library(org.Hs.eg.db)
  ensg <- sub("\\..*$","", rownames(expr))
  map  <- AnnotationDbi::select(org.Hs.eg.db, keys=unique(ensg),
                                keytype="ENSEMBL", columns="SYMBOL")
  sym  <- map$SYMBOL[ match(ensg, map$ENSEMBL) ]
  keep <- !is.na(sym) & sym != ""
  expr <- expr[keep, , drop = FALSE]
  sym  <- sym[keep]
  
  ## 对同名基因保留“最有代表”的一行（方差最大）
  rv   <- matrixStats::rowVars(expr)
  o    <- order(sym)                # 先按符号分组排序
  symO <- sym[o]; rvO <- rv[o]; exprO <- expr[o, , drop = FALSE]
  take <- tapply(seq_along(symO), symO, function(ix) ix[ which.max(rvO[ix]) ])
  expr <- exprO[ unlist(take), , drop = FALSE ]
  rownames(expr) <- names(take)
}
# 允许是 data.frame/matrix/data.table；确保 matrix，行名=基因，列名=样本
if(is.data.frame(expr)) expr <- as.data.frame(expr, check.names = FALSE)
if(inherits(expr, "data.table")) expr <- as.data.frame(expr)
expr <- as.matrix(expr)

# 自动判断 rows/cols 是否为基因
# 经验：基因数通常 >> 样本数；行名更像符号（字母多）
guess_gene_by_rows <- nrow(expr) >= ncol(expr)
if(!guess_gene_by_rows){
  msg("Detected genes likely in columns; transposing to genes x samples ...")
  expr <- t(expr)
}

# 检查行名/列名
if(is.null(rownames(expr))) stop("表达矩阵缺少行名（基因名）。")
if(is.null(colnames(expr))) stop("表达矩阵缺少列名（样本名）。")

# 去重复基因：对重复基因取平均
dup <- duplicated(rownames(expr))
if(any(dup)){
  msg("Found duplicated genes -> collapsing by mean ...")
  expr <- rowsum(expr, group = rownames(expr), reorder = FALSE) / 
    as.numeric(table(rownames(expr)))
}

## ---- 2) 基本质控与变换 ----
# 判断是否已经 log 化（ltpm 通常已 log2）
mx <- max(expr, na.rm = TRUE)
if(mx > 50){
  msg("Values look like raw TPM; applying log2(TPM+1).")
  expr <- log2(expr + 1)
} else {
  msg("Values look already log-like (e.g., log2 TPM).")
}

# 去除几乎不变的基因（低变异过滤）
rv <- matrixStats::rowVars(expr)
keep <- rv > quantile(rv, 0.2, na.rm = TRUE)   # 保留变异度排名前80%的基因
expr_f <- expr[keep, , drop = FALSE]
msg("Kept %d/%d genes after low-variance filtering.", nrow(expr_f), nrow(expr))

## ---- 3) 样本注释：Tumor / Normal 自动识别 ----
sample_type <- sapply(colnames(expr_f), tcga_sample_type)
meta <- data.frame(
  sample = colnames(expr_f),
  type   = factor(sample_type, levels = c("Tumor","Normal","Unknown")),
  stringsAsFactors = FALSE
)
table_type <- table(meta$type)
msg("Sample type counts: %s", paste(names(table_type), as.integer(table_type), collapse = " | "))

## ---- 4) PCA 可视化（按样本类型着色） ----
msg("Running PCA ...")
# 基因标准化（Z-score across samples）提升可视化稳定性
expr_z <- t(scale(t(expr_f)))  # 对每个基因按样本做 z-score
expr_z[is.na(expr_z)] <- 0

pca <- prcomp(t(expr_z), center = TRUE, scale. = FALSE)
pca_df <- data.frame(pca$x[,1:3], meta)

# 贡献度
pv <- (pca$sdev^2)/sum(pca$sdev^2)
pct <- round(100*pv[1:3], 1)

p <- ggplot(pca_df, aes(PC1, PC2, color = type, label = sample)) +
  geom_point(size = 2, alpha = 0.9) +
  ggrepel::geom_text_repel(data = subset(pca_df, type=="Unknown"),
                           size = 2, max.overlaps = 30) +
  labs(title = "TCGA-LIHC PCA",
       x = paste0("PC1 (", pct[1], "%)"),
       y = paste0("PC2 (", pct[2], "%)")) +
  theme_bw(base_size = 12)
ggsave("lihc_out/pca_pc1_pc2.png", p, width = 6, height = 5, dpi = 150)

# PC3 辅助图
p3 <- ggplot(pca_df, aes(PC1, PC3, color = type)) +
  geom_point(size = 2, alpha = 0.9) +
  labs(title = "TCGA-LIHC PCA (PC1 vs PC3)",
       x = paste0("PC1 (", pct[1], "%)"),
       y = paste0("PC3 (", pct[3], "%)")) +
  theme_bw(base_size = 12)
ggsave("lihc_out/pca_pc1_pc3.png", p3, width = 6, height = 5, dpi = 150)

## ---- 5) UMAP（非线性嵌入） ----
set.seed(1)
install.packages("uwot")
library(uwot)
um <- uwot::umap(t(expr_z), n_neighbors = 15, min_dist = 0.3, metric = "cosine")
um_df <- data.frame(UMAP1 = um[,1], UMAP2 = um[,2], meta)
pu <- ggplot(um_df, aes(UMAP1, UMAP2, color = type)) +
  geom_point(size = 2, alpha = 0.9) +
  theme_bw(base_size = 12) +
  labs(title = "TCGA-LIHC UMAP")
ggsave("lihc_out/umap.png", pu, width = 6, height = 5, dpi = 150)

## ---- 6) 差异表达（仅当 Tumor/Normal 同时存在） ----
has_two <- all(c("Tumor","Normal") %in% meta$type)
de_res <- NULL
## ---- 6) 差异表达（仅当 Tumor/Normal 同时存在；去掉 Unknown） ----
de_res <- NULL

# 仅保留 Tumor 与 Normal 样本，去掉 Unknown
keep_de <- meta$type %in% c("Tumor","Normal")
expr_de <- expr_f[, keep_de, drop = FALSE]
meta_de <- droplevels(meta[keep_de, , drop = FALSE])

if (length(unique(meta_de$type)) == 2 && all(table(meta_de$type) >= 2)) {
  msg("Running limma-trend (log2-TPM) Tumor vs Normal ...")
  
  # 0+编码：每一类一列，更直观地写对比
  design <- model.matrix(~ 0 + type, data = meta_de)
  colnames(design) <- levels(meta_de$type)  # 直接得到 "Tumor" "Normal"
  
  # 保险：检查设计矩阵是否满秩
  stopifnot(qr(design)$rank == ncol(design))
  
  fit  <- limma::lmFit(expr_de, design)
  cont <- limma::makeContrasts(Tumor_vs_Normal = Tumor - Normal, levels = design)
  fit2 <- limma::contrasts.fit(fit, cont)
  fit2 <- limma::eBayes(fit2, trend = TRUE, robust = TRUE)  # robust 更抗异常
  
  tt <- limma::topTable(fit2, number = Inf, sort.by = "P")
  
  # ==== 方式 A：显式调用 dplyr::select（避免冲突）====
  if (requireNamespace("dplyr", quietly = TRUE) && requireNamespace("tibble", quietly = TRUE)) {
    de_res <- tibble::rownames_to_column(tt, var = "gene") |>
      dplyr::select(gene, logFC, AveExpr, t, P.Value, adj.P.Val, B)
  } else {
    # ==== 方式 B：纯基 R，稳定不受冲突影响 ====
    de_res <- cbind(gene = rownames(tt),
                    tt[, c("logFC","AveExpr","t","P.Value","adj.P.Val","B"), drop = FALSE])
    rownames(de_res) <- NULL
  }
  
  # 去掉可能的 NA 行（极少见，通常来自奇异样本）
  de_res <- stats::na.omit(de_res)
  
  data.table::fwrite(de_res, "lihc_out/DE_limmatrend_Tumor_vs_Normal.csv")
  
  # 火山图（阈值可按项目调整）
  de_res$threshold <- with(de_res, ifelse(adj.P.Val < 0.05 & abs(logFC) >= 1, "sig", "ns"))
  pv <- ggplot(de_res, aes(x = logFC, y = -log10(P.Value), color = threshold)) +
    geom_point(alpha = 0.6, size = 1.3) +
    theme_bw(base_size = 12) +
    labs(title = "Volcano: Tumor vs Normal (limma-trend)",
         x = "log2 Fold Change", y = "-log10(P-value)")
  ggsave("lihc_out/volcano_limma_trend.png", pv, width = 6, height = 5, dpi = 150)
  
} else {
  msg("Skip DE: 需要同时存在 Tumor 与 Normal，且每组≥2个样本。当前分布：%s",
      paste(names(table(meta$type)), as.integer(table(meta$type)), collapse = " | "))
}
top_to_label <- head(de_res[order(de_res$adj.P.Val), c("gene","logFC","P.Value")], 10)
pv + ggrepel::geom_text_repel(
  data = top_to_label,
  aes(x = logFC, y = -log10(P.Value), label = gene),
  size = 3, max.overlaps = 30
)
ggsave("lihc_out/volcano_labeled.png", width = 6, height = 5, dpi = 150)

## --- 工具：Ensembl -> SYMBOL（HGNC） ---
if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
for (pkg in c("AnnotationDbi","org.Hs.eg.db")) {
  if (!requireNamespace(pkg, quietly = TRUE)) BiocManager::install(pkg, ask = FALSE)
}
library(AnnotationDbi); library(org.Hs.eg.db)

map_to_symbol <- function(gids) {
  ensg <- sub("\\..*$","", gids)  # 去版本号
  m <- AnnotationDbi::select(org.Hs.eg.db, keys=unique(ensg),
                             keytype="ENSEMBL", columns="SYMBOL")
  sym <- m$SYMBOL[ match(ensg, m$ENSEMBL) ]
  sym
}

## --- 构造 ranks（优先用 limma 的 t 值；否则用 PC1 loadings） ---
if (!is.null(de_res)) {
  de_res$SYMBOL <- map_to_symbol(de_res$gene)
  keep <- !is.na(de_res$SYMBOL) & de_res$SYMBOL != ""
  # 按同一符号聚合（取中位数更稳）
  ranks <- tapply(de_res$t[keep], de_res$SYMBOL[keep], median)
} else {
  # 无分组时，用 PCA 的载荷；注意也要映射到 SYMBOL
  rot <- pca$rotation
  sym <- map_to_symbol(rownames(rot))
  keep <- !is.na(sym) & sym != ""
  ranks <- tapply(rot[keep, 1], sym[keep], median)
}

# 清理 + 统一大写（提升与 MSigDB 的匹配率）
ranks <- ranks[!is.na(ranks)]
names(ranks) <- toupper(names(ranks))
# 降序
ranks <- sort(ranks, decreasing = TRUE)

## ---- 7) GSEA（Hallmark 基因集，GMT 离线稳健版） ----

msg("Preparing ranking for GSEA ...")

# 1) ranks（首选 limma 的 t；否则 PC1 loadings）
if (!is.null(de_res)) {
  ranks <- de_res$t; names(ranks) <- de_res$gene
} else {
  rot <- pca$rotation   # 直接复用上一步 PCA 的 rotation
  ranks <- rot[, 1]; names(ranks) <- rownames(rot)
}

# 去 NA、按同名聚合（中位数）、降序
ranks <- ranks[!is.na(ranks)]
ranks <- sort(tapply(ranks, names(ranks), median), decreasing = TRUE)

# 2) Hallmark GMT
gmt_file <- "h.all.v2023.2.Hs.symbols.gmt"
if (!file.exists(gmt_file)) {
  options(timeout = 600)
  url <- "https://data.broadinstitute.org/gsea-msigdb/msigdb/release/2023.2.Hs/h.all.v2023.2.Hs.symbols.gmt"
  msg("Downloading Hallmark GMT from Broad ...")
  download.file(url, destfile = gmt_file, mode = "wb", quiet = TRUE)
}
library(fgsea)
path_list <- fgsea::gmtPathways(gmt_file)

# 统一大小写，提升匹配率
names(ranks) <- toupper(names(ranks))
path_list_uc <- lapply(path_list, toupper)

# 3) 交集 + 自适应 scoreType + Multilevel
genes_use <- intersect(names(ranks), unique(unlist(path_list_uc)))
ranks_use <- sort(ranks[genes_use], decreasing = TRUE)
score_type <- if (min(ranks_use, na.rm = TRUE) > 0) "pos" else "std"

fg <- fgsea::fgsea(pathways = path_list_uc,
                   stats    = ranks_use,
                   minSize  = 10, maxSize = 500,
                   scoreType = score_type)    # 没有 nperm -> Multilevel

if (nrow(fg) == 0) {  # 交集偏小时放宽
  msg("No pathways at minSize=10; retry with minSize=5 ...")
  fg <- fgsea::fgsea(pathways = path_list_uc,
                     stats    = ranks_use,
                     minSize  = 5,  maxSize = 500,
                     scoreType = score_type)
}

fg <- fg[order(fg$padj, -abs(fg$NES)), ]

# 4) 导出与出图
data.table::fwrite(fg, "lihc_out/GSEA_fgsea_hallmark.csv")

if (nrow(fg) > 0) {
  library(ggplot2)
  topN <- head(fg, 20)
  p <- ggplot(topN, aes(reorder(pathway, NES), NES, fill = padj < 0.05)) +
    geom_col() + coord_flip() + theme_bw(base_size = 12) +
    labs(title = sprintf("GSEA (Hallmark, %s)", toupper(score_type)), x = NULL, y = "NES")
  ggsave("lihc_out/gsea_hallmark_top20.png", p, width = 7, height = 6, dpi = 150)
} else {
  msg("GSEA 仍为空：请检查基因名是否为 HGNC 符号，或使用更宽的集合（KEGG/REACTOME）并降低 minSize。")
}


## ---- 8) 输出 PCA 载荷/得分、变量重要度 ----
# PCA 载荷（变量对每个 PC 的权重）
loadings <- pca$rotation
scores   <- pca$x
data.table::fwrite(data.frame(gene = rownames(loadings), loadings),
                   "lihc_out/PCA_loadings.csv")
data.table::fwrite(data.frame(sample = rownames(scores), scores),
                   "lihc_out/PCA_scores.csv")

# 变量重要度（按 PC1 绝对载荷排序）
imp <- sort(abs(loadings[,1]), decreasing = TRUE)
imp_df <- data.frame(gene = names(imp), abs_loading_PC1 = as.numeric(imp))
data.table::fwrite(head(imp_df, 200), "lihc_out/TopGenes_PC1_absloadings.csv")

## ---- 9) 会话信息以便复现 ----
sink("lihc_out/sessionInfo.txt"); print(sessionInfo()); sink()
msg("Done. All outputs written to lihc_out/")
