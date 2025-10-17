# ==============================================================================
# 数据预处理模块
# 功能: 数据清洗、转换、归一化、过滤
# ==============================================================================

suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(matrixStats)
})

#' 主预处理函数
#'
#' @param expr 表达矩阵 (基因 x 样本)
#' @param metadata 元数据
#' @param config 配置列表
#' @return 预处理后的数据列表
preprocess_data <- function(expr, metadata = NULL, config) {

  cat("\n")
  cat("================================================================================\n")
  cat("  数据预处理模块\n")
  cat("================================================================================\n\n")

  original_genes <- nrow(expr)
  original_samples <- ncol(expr)

  message(sprintf("Input: %d genes x %d samples", original_genes, original_samples))

  # 1. 基因ID处理
  expr <- process_gene_ids(expr, config)

  # 2. 处理缺失值
  expr <- handle_missing_values(expr, config)

  # 3. 数据转换 (log transform)
  expr <- apply_transformation(expr, config)

  # 4. 过滤低表达基因
  expr <- filter_low_expression(expr, config)

  # 5. 过滤低变异基因
  expr <- filter_low_variance(expr, config)

  # 6. 归一化
  expr <- normalize_data(expr, config)

  # 7. 批次效应校正 (如果需要)
  if (!is.null(metadata) && config$preprocessing$batch_correction) {
    expr <- correct_batch_effect(expr, metadata, config)
  }

  # 8. 样本去重
  if (!is.null(metadata) && config$preprocessing$remove_duplicates) {
    result <- remove_duplicate_samples(expr, metadata, config)
    expr <- result$expression
    metadata <- result$metadata
  }

  final_genes <- nrow(expr)
  final_samples <- ncol(expr)

  cat("\n")
  cat("================================================================================\n")
  cat("  预处理完成\n")
  cat(sprintf("  - 保留基因: %d / %d (%.1f%%)\n",
              final_genes, original_genes, 100 * final_genes / original_genes))
  cat(sprintf("  - 保留样本: %d / %d (%.1f%%)\n",
              final_samples, original_samples, 100 * final_samples / original_samples))
  cat("================================================================================\n\n")

  return(list(
    expression = expr,
    metadata = metadata,
    preprocessing_summary = list(
      original_genes = original_genes,
      original_samples = original_samples,
      final_genes = final_genes,
      final_samples = final_samples
    )
  ))
}

#' 处理基因ID
#'
#' @param expr 表达矩阵
#' @param config 配置
#' @return 处理后的表达矩阵
process_gene_ids <- function(expr, config) {

  message("\n[1/8] Processing gene IDs...")

  gene_ids <- rownames(expr)

  # 检查是否为Ensembl ID
  if (grepl("^ENSG", gene_ids[1])) {
    message("  Detected Ensembl IDs, converting to Gene Symbols...")
    expr <- convert_ensembl_to_symbol(expr, config)
  }

  # 处理重复基因
  if (any(duplicated(rownames(expr)))) {
    message("  Found duplicated genes, collapsing...")
    method <- config$preprocessing$duplicate_genes

    if (method == "max_variance") {
      # 保留方差最大的
      rv <- rowVars(expr)
      expr <- expr[order(rownames(expr)), , drop = FALSE]
      rv <- rv[order(rownames(expr))]
      keep_idx <- tapply(seq_along(rownames(expr)), rownames(expr),
                        function(i) i[which.max(rv[i])])
      expr <- expr[unlist(keep_idx), , drop = FALSE]
    } else if (method == "mean") {
      # 取平均值
      expr <- rowsum(expr, group = rownames(expr)) /
        as.numeric(table(rownames(expr)))
    }

    message(sprintf("    Collapsed to %d unique genes", nrow(expr)))
  }

  return(expr)
}

#' Ensembl ID 转换为 Gene Symbol
#'
#' @param expr 表达矩阵
#' @param config 配置
#' @return 转换后的矩阵
convert_ensembl_to_symbol <- function(expr, config) {

  if (!requireNamespace("AnnotationDbi", quietly = TRUE) ||
      !requireNamespace("org.Hs.eg.db", quietly = TRUE)) {
    warning("Annotation packages not available, skipping ID conversion")
    return(expr)
  }

  library(AnnotationDbi)
  library(org.Hs.eg.db)

  # 去除版本号
  ensembl_ids <- sub("\\..*$", "", rownames(expr))

  # ID映射
  tryCatch({
    mapping <- AnnotationDbi::select(
      org.Hs.eg.db,
      keys = unique(ensembl_ids),
      keytype = "ENSEMBL",
      columns = "SYMBOL"
    )

    symbols <- mapping$SYMBOL[match(ensembl_ids, mapping$ENSEMBL)]

    # 保留有效映射的基因
    valid_idx <- !is.na(symbols) & symbols != ""
    expr <- expr[valid_idx, , drop = FALSE]
    rownames(expr) <- symbols[valid_idx]

    message(sprintf("    Converted %d genes to symbols", sum(valid_idx)))
  }, error = function(e) {
    warning("Gene ID conversion failed: ", e$message)
  })

  return(expr)
}

#' 处理缺失值
#'
#' @param expr 表达矩阵
#' @param config 配置
#' @return 处理后的矩阵
handle_missing_values <- function(expr, config) {

  message("\n[2/8] Handling missing values...")

  na_method <- config$preprocessing$na_handling
  max_na_rate <- config$preprocessing$max_na_rate

  # 计算缺失率
  gene_na_rate <- rowMeans(is.na(expr))
  sample_na_rate <- colMeans(is.na(expr))

  # 移除高缺失率的基因和样本
  genes_to_keep <- gene_na_rate <= max_na_rate
  samples_to_keep <- sample_na_rate <= max_na_rate

  expr <- expr[genes_to_keep, samples_to_keep, drop = FALSE]

  message(sprintf("  Removed %d genes and %d samples with >%.0f%% missing",
                  sum(!genes_to_keep), sum(!samples_to_keep), max_na_rate * 100))

  # 处理剩余缺失值
  if (any(is.na(expr))) {
    if (na_method == "remove") {
      expr <- na.omit(expr)
      message("  Removed remaining rows with NA")
    } else if (na_method == "impute") {
      # 简单填充: 用基因的中位数
      for (i in 1:nrow(expr)) {
        expr[i, is.na(expr[i, ])] <- median(expr[i, ], na.rm = TRUE)
      }
      message("  Imputed remaining NA with gene medians")
    }
  }

  return(expr)
}

#' 应用数据转换
#'
#' @param expr 表达矩阵
#' @param config 配置
#' @return 转换后的矩阵
apply_transformation <- function(expr, config) {

  message("\n[3/8] Applying data transformation...")

  transform <- config$preprocessing$log_transform
  threshold <- config$preprocessing$auto_log_threshold

  # 自动判断是否需要log转换
  if (transform == "auto") {
    max_val <- max(expr, na.rm = TRUE)
    if (max_val > threshold) {
      transform <- "log2"
      message(sprintf("  Auto-detected: data needs log transformation (max=%.2f)", max_val))
    } else {
      transform <- "no"
      message(sprintf("  Auto-detected: data already log-like (max=%.2f)", max_val))
    }
  }

  # 应用转换
  if (transform == "log2") {
    expr <- log2(expr + 1)
    message("  Applied log2(x + 1) transformation")
  } else if (transform == "log10") {
    expr <- log10(expr + 1)
    message("  Applied log10(x + 1) transformation")
  } else {
    message("  No transformation applied")
  }

  return(expr)
}

#' 过滤低表达基因
#'
#' @param expr 表达矩阵
#' @param config 配置
#' @return 过滤后的矩阵
filter_low_expression <- function(expr, config) {

  if (!config$preprocessing$filter_low_expr) {
    message("\n[4/8] Skipping low expression filtering")
    return(expr)
  }

  message("\n[4/8] Filtering low expression genes...")

  threshold <- config$preprocessing$expr_threshold
  min_pct <- config$preprocessing$min_sample_pct

  # 计算每个基因在多少比例的样本中表达量>阈值
  expr_pct <- rowMeans(expr > threshold, na.rm = TRUE)

  # 保留在足够样本中表达的基因
  keep <- expr_pct >= min_pct

  message(sprintf("  Removed %d genes expressed in <%.0f%% of samples",
                  sum(!keep), min_pct * 100))

  return(expr[keep, , drop = FALSE])
}

#' 过滤低变异基因
#'
#' @param expr 表达矩阵
#' @param config 配置
#' @return 过滤后的矩阵
filter_low_variance <- function(expr, config) {

  if (!config$preprocessing$filter_low_variance) {
    message("\n[5/8] Skipping low variance filtering")
    return(expr)
  }

  message("\n[5/8] Filtering low variance genes...")

  quantile_cutoff <- config$preprocessing$variance_quantile

  # 计算每个基因的方差
  gene_var <- rowVars(expr, na.rm = TRUE)

  # 计算方差阈值
  var_threshold <- quantile(gene_var, quantile_cutoff, na.rm = TRUE)

  # 保留高变异基因
  keep <- gene_var > var_threshold

  message(sprintf("  Removed %d genes in lowest %.0f%% variance",
                  sum(!keep), quantile_cutoff * 100))

  return(expr[keep, , drop = FALSE])
}

#' 数据归一化
#'
#' @param expr 表达矩阵
#' @param config 配置
#' @return 归一化后的矩阵
normalize_data <- function(expr, config) {

  message("\n[6/8] Normalizing data...")

  method <- config$preprocessing$normalization

  if (method == "none") {
    message("  No normalization applied")
    return(expr)
  }

  if (method == "quantile") {
    if (!requireNamespace("limma", quietly = TRUE)) {
      warning("Package 'limma' required for quantile normalization")
      return(expr)
    }
    expr <- limma::normalizeQuantiles(expr)
    message("  Applied quantile normalization")

  } else if (method == "TMM") {
    if (!requireNamespace("edgeR", quietly = TRUE)) {
      warning("Package 'edgeR' required for TMM normalization")
      return(expr)
    }
    # TMM通常用于count数据
    dge <- edgeR::DGEList(counts = 2^expr - 1)  # 反log
    dge <- edgeR::calcNormFactors(dge, method = "TMM")
    expr <- edgeR::cpm(dge, log = TRUE)
    message("  Applied TMM normalization")

  } else if (method == "VST") {
    if (!requireNamespace("DESeq2", quietly = TRUE)) {
      warning("Package 'DESeq2' required for VST normalization")
      return(expr)
    }
    # VST用于count数据
    message("  Note: VST normalization works best with count data")
  }

  return(expr)
}

#' 批次效应校正
#'
#' @param expr 表达矩阵
#' @param metadata 元数据
#' @param config 配置
#' @return 校正后的矩阵
correct_batch_effect <- function(expr, metadata, config) {

  message("\n[7/8] Correcting batch effects...")

  if (!requireNamespace("sva", quietly = TRUE)) {
    warning("Package 'sva' required for batch correction")
    return(expr)
  }

  batch_col <- config$preprocessing$batch_column
  method <- config$preprocessing$batch_method

  if (!batch_col %in% colnames(metadata)) {
    warning(sprintf("Batch column '%s' not found in metadata", batch_col))
    return(expr)
  }

  batch <- metadata[[batch_col]]

  if (method == "ComBat") {
    expr <- sva::ComBat(dat = expr, batch = batch, par.prior = TRUE)
    message("  Applied ComBat batch correction")
  } else if (method == "limma") {
    # limma的removeBatchEffect
    expr <- limma::removeBatchEffect(expr, batch = batch)
    message("  Applied limma batch correction")
  }

  return(expr)
}

#' 移除重复样本
#'
#' @param expr 表达矩阵
#' @param metadata 元数据
#' @param config 配置
#' @return 列表(expression, metadata)
remove_duplicate_samples <- function(expr, metadata, config) {

  message("\n[8/8] Removing duplicate samples...")

  id_cols <- config$preprocessing$id_columns

  if (length(id_cols) == 0) {
    # 如果没有指定ID列，基于所有列去重
    dup_idx <- !duplicated(t(expr))
    expr <- expr[, dup_idx, drop = FALSE]
    metadata <- metadata[dup_idx, , drop = FALSE]
    message(sprintf("  Removed %d duplicate samples (based on expression)",
                    sum(!dup_idx)))
  } else {
    # 基于指定的ID列去重
    if (all(id_cols %in% colnames(metadata))) {
      dup_idx <- !duplicated(metadata[, id_cols, drop = FALSE])
      expr <- expr[, dup_idx, drop = FALSE]
      metadata <- metadata[dup_idx, , drop = FALSE]
      message(sprintf("  Removed %d duplicate samples (based on %s)",
                      sum(!dup_idx), paste(id_cols, collapse = ", ")))
    }
  }

  return(list(expression = expr, metadata = metadata))
}

#' 保存预处理后的数据
#'
#' @param data_obj 预处理后的数据对象
#' @param output_dir 输出目录
save_preprocessed_data <- function(data_obj, output_dir = "data_output/preprocessed") {

  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

  # 保存表达矩阵
  expr_file <- file.path(output_dir, "preprocessed_expression.rds")
  saveRDS(data_obj$expression, expr_file)

  # 保存为CSV (可选)
  expr_csv <- file.path(output_dir, "preprocessed_expression.csv")
  write.csv(data_obj$expression, expr_csv, row.names = TRUE)

  # 保存元数据
  if (!is.null(data_obj$metadata)) {
    meta_file <- file.path(output_dir, "preprocessed_metadata.csv")
    write.csv(data_obj$metadata, meta_file, row.names = TRUE)
  }

  # 保存摘要
  summary_file <- file.path(output_dir, "preprocessing_summary.txt")
  sink(summary_file)
  cat("Preprocessing Summary\n")
  cat("=====================\n\n")
  cat("Original dimensions:\n")
  cat(sprintf("  Genes: %d\n", data_obj$preprocessing_summary$original_genes))
  cat(sprintf("  Samples: %d\n\n", data_obj$preprocessing_summary$original_samples))
  cat("Final dimensions:\n")
  cat(sprintf("  Genes: %d\n", data_obj$preprocessing_summary$final_genes))
  cat(sprintf("  Samples: %d\n", data_obj$preprocessing_summary$final_samples))
  sink()

  message("\nPreprocessed data saved to: ", output_dir)

  return(invisible(output_dir))
}
