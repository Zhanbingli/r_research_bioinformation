## =========================================================
## TCGA-LIHC 批量清洗脚本：FPKM/ltpm -> 统一为 TPM 与 ltpm
## 产出：清洗后的矩阵、元数据、QC 图、PCA
## =========================================================

## ---- 0) 依赖安装 ----
base_pkgs <- c("data.table","dplyr","ggplot2","ggrepel","stringr","matrixStats")
new <- base_pkgs[!base_pkgs %in% installed.packages()[,"Package"]]
if(length(new)) install.packages(new, dependencies = TRUE)
invisible(lapply(base_pkgs, library, character.only = TRUE))

## Bioconductor 注释包（用于 Ensembl -> SYMBOL 映射）
if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
if (!requireNamespace("AnnotationDbi", quietly = TRUE)) BiocManager::install("AnnotationDbi")
if (!requireNamespace("org.Hs.eg.db", quietly = TRUE)) BiocManager::install("org.Hs.eg.db")
library(AnnotationDbi)
library(org.Hs.eg.db)

## ---- 1) 输入输出路径 ----
input_dir  <- "~/research_pt/data_raw"         # 按需改成你的文件夹路径，例如 "/path/to/your/folder"
output_dir <- "data_clean/lihc_clean"
dir.create(output_dir, showWarnings = FALSE)

msg <- function(...) cat(format(Sys.time(), "%H:%M:%S"), "-", sprintf(...), "\n")

## ---- 2) 工具函数 ----

## 2.1 方向纠正：确保 行=基因、列=样本
orient_genes_by_rows <- function(mat){
  stopifnot(!is.null(rownames(mat)), !is.null(colnames(mat)))
  if(nrow(mat) >= ncol(mat)) return(mat)
  message("Detected genes likely in columns; transposing...")
  t(mat)
}

## 2.2 去掉 Ensembl 版本号（ENSGxxxx.xx -> ENSGxxxx）
strip_ens_version <- function(x){
  sub("\\..*$", "", x)
}

## 2.3 Ensembl -> SYMBOL 映射；如果本身就是 SYMBOL，则尽量原样保留
ens_to_symbol <- function(genes){
  ensg <- strip_ens_version(genes)
  map <- AnnotationDbi::select(org.Hs.eg.db,
                               keys = unique(ensg),
                               keytype = "ENSEMBL",
                               columns = c("SYMBOL"))
  key2sym <- setNames(map$SYMBOL, map$ENSEMBL)
  sym <- key2sym[ensg]
  # 若没映射到，且原名看起来像 symbol（全大写、含“-”等），则保留原名
  keep_orig <- ifelse(is.na(sym) & grepl("^[A-Za-z0-9\\-\\.]+$", genes), genes, sym)
  keep_orig
}
## 2.4 去重复基因：对相同 SYMBOL 选择代表行（行均值最大，或方差最大）
dedup_by_symbol <- function(mat, symbols, method = c("rowMeans","rowVars")){
  method <- match.arg(method)
  stopifnot(length(symbols) == nrow(mat))
  df <- data.frame(idx = seq_len(nrow(mat)), symbol = symbols, stringsAsFactors = FALSE)
  df <- df[!is.na(df$symbol) & df$symbol != "", ]
  # 计算评分
  if (method == "rowMeans"){
    score <- rowMeans(mat[df$idx, , drop = FALSE], na.rm = TRUE)
  } else {
    score <- matrixStats::rowVars(mat[df$idx, , drop = FALSE], na.rm = TRUE)
  }
  df$score <- score
  # 每个 symbol 取 score 最高的那一行
  best_idx <- df %>% group_by(symbol) %>% slice_max(order_by = score, n = 1, with_ties = FALSE) %>% pull(idx)
  mat_best <- mat[best_idx, , drop = FALSE]
  rownames(mat_best) <- symbols[best_idx]
  mat_best
}

## 2.5 FPKM -> TPM（按列归一化到 1e6）
fpkm_to_tpm <- function(mat_fpkm){
  cs <- colSums(mat_fpkm, na.rm = TRUE)
  cs[cs == 0] <- 1
  sweep(mat_fpkm, 2, cs/1e6, `/`)
}

## 2.6 过滤：保留在至少 prop 样本中 TPM >= tpm_min 的基因；可选再做低方差过滤
filter_by_tpm_and_var <- function(mat_tpm, tpm_min = 1, prop = 0.2, var_quantile = 0.1){
  keep1 <- rowMeans(mat_tpm >= tpm_min, na.rm = TRUE) >= prop
  mat1 <- mat_tpm[keep1, , drop = FALSE]
  if(nrow(mat1) == 0) return(mat1)
  rv <- matrixStats::rowVars(mat1)
  keep2 <- rv > quantile(rv, var_quantile, na.rm = TRUE)
  mat1[keep2, , drop = FALSE]
}

## 2.7 解析 TCGA 条形码得到样本类型
tcga_sample_type <- function(barcode){
  s <- strsplit(barcode, "-|\\.")[[1]]
  code <- NA_character_
  if(length(s) >= 4) code <- substr(s[4], 1, 2)
  else if(length(s) == 3) code <- substr(s[3], 1, 2)
  dplyr::case_when(
    code %in% c("01","02","03","05","06","07","08","09","10") ~ "Tumor",
    code %in% c("11","12","13","14","15","16","17","18","20") ~ "Normal",
    TRUE ~ "Unknown"
  )
}

## 2.8 基础 QC 图：密度 + 箱线
qc_density_boxplot <- function(mat, prefix){
  df <- as.data.frame(mat)
  df$gene <- rownames(mat)
  long <- tidyr::pivot_longer(df, -gene, names_to = "sample", values_to = "value")
  p1 <- ggplot(long, aes(value, group = sample)) +
    geom_density(alpha = 0.3) + theme_bw(base_size = 12) +
    labs(title = paste0(prefix, " - Density"), x = "expression value", y = "Density")
  ggsave(file.path(output_dir, paste0(prefix, "_density.png")), p1, width = 7, height = 5, dpi = 150)
  p2 <- ggplot(long, aes(sample, value)) +
    geom_boxplot(outlier.size = 0.5) + theme_bw(base_size = 12) +
    theme(axis.text.x = element_blank()) +
    labs(title = paste0(prefix, " - Boxplot"), x = "Sample", y = "expression value")
  ggsave(file.path(output_dir, paste0(prefix, "_boxplot.png")), p2, width = 8, height = 5, dpi = 150)
}

## 2.9 PCA（快速版）
quick_pca <- function(mat, meta_df, prefix){
  z <- t(scale(t(mat))) ; z[is.na(z)] <- 0
  pca <- prcomp(t(z), center = TRUE, scale. = FALSE)
  pv <- (pca$sdev^2)/sum(pca$sdev^2)
  pct <- round(100*pv[1:2],1)
  scores <- data.frame(pca$x[,1:2], sample = colnames(mat))
  df <- dplyr::left_join(scores, meta_df, by = "sample")
  p <- ggplot(df, aes(PC1, PC2, color = type)) +
    geom_point(size = 2, alpha = 0.9) +
    labs(title = paste0(prefix, " PCA"),
         x = paste0("PC1 (", pct[1], "%)"),
         y = paste0("PC2 (", pct[2], "%)")) +
    theme_bw(base_size = 12)
  ggsave(file.path(output_dir, paste0(prefix, "_PCA.png")), p, width = 6, height = 5, dpi = 150)
  data.table::fwrite(df, file.path(output_dir, paste0(prefix, "_PCA_scores.csv")))
}
## ---- 稳健读取 RDS：自动识别 SummarizedExperiment / 矩阵 ----
read_expr_rds <- function(path_rds){
  x <- readRDS(path_rds)
  if (inherits(x, "SummarizedExperiment")) {
    # 选择 assay：优先 TPM/FPKM/CPM/COUNTS
    an <- SummarizedExperiment::assayNames(x)
    pick <- c(grep("TPM", an, ignore.case = TRUE, value = TRUE),
              grep("FPKM", an, ignore.case = TRUE, value = TRUE),
              grep("CPM", an, ignore.case = TRUE, value = TRUE),
              grep("COUNT", an, ignore.case = TRUE, value = TRUE),
              an)[1]
    if (is.na(pick)) stop("该 SE 没有可识别的 assay。")
    mat <- as.matrix(SummarizedExperiment::assay(x, i = pick))
    rn  <- rownames(x)
    cn  <- colnames(x)
    attr(mat, "assay_name") <- pick
    rownames(mat) <- rn; colnames(mat) <- cn
    return(mat)
  } else if (is.matrix(x)) {
    return(x)
  } else if (is.data.frame(x)) {
    return(as.matrix(x))
  } else {
    stop("不支持的 RDS 对象类型：", class(x)[1])
  }
}

## ---- 3) 读取所有 .rds 并按类型处理 ----
## ---- 3) 读取所有 .rds 并按类型处理 ----
files <- list.files(input_dir, pattern = "\\.rds$", full.names = TRUE)
if (length(files) == 0) stop("未在目录中找到 .rds 文件。")

all_outputs <- list()

for (f in files) {
  msg("Loading: %s", basename(f))
  
  ## ✅ 用稳健读取函数（会自动从 SummarizedExperiment 提取 assay 并转成矩阵）
  mat <- read_expr_rds(f)
  
  ## （可选）看看选了哪个 assay
  if (!is.null(attr(mat, "assay_name"))) {
    msg("Picked assay: %s", attr(mat, "assay_name"))
  }
  
  ## ✅ 方向纠正：行=基因，列=样本
  mat <- orient_genes_by_rows(mat)
  
  ## === 下面保持不变（ID 映射、去重、TPM/ltpm 判断、过滤、QC、保存等） ===
  genes_raw <- rownames(mat)
  symbols   <- ens_to_symbol(genes_raw)
  keep <- !is.na(symbols) & symbols != ""
  mat <- mat[keep, , drop = FALSE]
  symbols <- symbols[keep]
  mat <- dedup_by_symbol(mat, symbols, method = "rowMeans")
  
  fname <- tolower(basename(f))
  if (grepl("fpkm", fname)) {
    msg("Converting FPKM -> TPM -> ltpm ...")
    mx <- max(mat, na.rm = TRUE)
    if (mx < 50) {
      msg("警告：FPKM 数值上限 < 50，像 log 值；用 TPM≈2^x-1 近似反变换。")
      tpm <- pmax(2^mat - 1, 0)
    } else {
      tpm <- fpkm_to_tpm(mat)
    }
    ltpm <- log2(tpm + 1)
    tag  <- "from_fpkm"
  } else if (grepl("ltpm|logtpm|log2tpm", fname)) {
    msg("Detected ltpm-like matrix；计算近似 TPM 仅用于过滤。")
    ltpm <- mat
    tpm  <- pmax(2^ltpm - 1, 0)
    tag  <- "from_ltpm"
  } else {
    msg("未知类型：按 ltpm 处理并计算近似 TPM。")
    ltpm <- mat
    tpm  <- pmax(2^ltpm - 1, 0)
    tag  <- "unknown"
  }
  
  msg("Filtering low expression/variance ...")
  tpm_f  <- filter_by_tpm_and_var(tpm, tpm_min = 1, prop = 0.2, var_quantile = 0.1)
  ltpm_f <- ltpm[rownames(tpm_f), , drop = FALSE]
  
  types <- sapply(colnames(ltpm_f), tcga_sample_type)
  meta  <- data.frame(sample = colnames(ltpm_f),
                      type   = factor(types, levels = c("Tumor","Normal","Unknown")),
                      stringsAsFactors = FALSE)
  data.table::fwrite(meta, file.path(output_dir, paste0(tag, "_meta.tsv")), sep = "\t")
  
  qc_density_boxplot(ltpm_f, paste0(tag, "_ltpm"))
  qc_density_boxplot(log2(tpm_f + 1), paste0(tag, "_tpm_log2"))
  quick_pca(ltpm_f, meta, paste0(tag, "_ltpm"))
  
  data.table::fwrite(as.data.frame(ltpm_f), file.path(output_dir, paste0(tag, "_ltpm.tsv.gz")))
  saveRDS(ltpm_f, file.path(output_dir, paste0(tag, "_ltpm.rds")))
  data.table::fwrite(as.data.frame(tpm_f),  file.path(output_dir, paste0(tag, "_tpm.tsv.gz")))
  saveRDS(tpm_f,  file.path(output_dir, paste0(tag, "_tpm.rds")))
  
  all_outputs[[tag]] <- list(ltpm = ltpm_f, tpm = tpm_f, meta = meta)
}


## ---- 4) 如果同时有 fpkm 与 ltpm：做一次一致性对比并给出推荐 ----
if (all(c("from_fpkm","from_ltpm") %in% names(all_outputs))){
  msg("Comparing 'from_fpkm' vs 'from_ltpm' on overlapping samples/genes ...")
  a <- all_outputs$from_fpkm$ltpm
  b <- all_outputs$from_ltpm$ltpm
  common_samples <- intersect(colnames(a), colnames(b))
  common_genes   <- intersect(rownames(a), rownames(b))
  if(length(common_samples) >= 3 && length(common_genes) >= 100){
    a2 <- a[common_genes, common_samples, drop = FALSE]
    b2 <- b[common_genes, common_samples, drop = FALSE]
    cor_sample <- diag(cor(a2, b2, method = "spearman"))
    cor_df <- data.frame(sample = common_samples, spearman = cor_sample)
    data.table::fwrite(cor_df, file.path(output_dir, "consistency_ltpm_from_fpkm_vs_from_ltpm.csv"))
    msg("中位相关（Spearman）= %.3f", median(cor_df$spearman, na.rm = TRUE))
  } else {
    msg("重叠不足，跳过一致性评估。")
  }
}

## ---- 5) 会话信息 ----
sink(file.path(output_dir, "sessionInfo.txt"))
print(sessionInfo())
sink()
msg("Done. 清洗输出已写入：%s", normalizePath(output_dir))
