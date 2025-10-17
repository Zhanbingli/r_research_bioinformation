# ==============================================================================
# 差异分析模块
# 功能: 支持limma、DESeq2、edgeR多种差异分析方法
# ==============================================================================

suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
})

#' 主差异分析函数
#'
#' @param expr 表达矩阵
#' @param metadata 元数据
#' @param config 配置列表
#' @return 差异分析结果列表
perform_differential_analysis <- function(expr, metadata, config) {

  if (!config$differential_analysis$enable) {
    message("Differential analysis is disabled in config")
    return(NULL)
  }

  cat("\n")
  cat("================================================================================\n")
  cat("  差异表达分析模块\n")
  cat("================================================================================\n\n")

  method <- config$differential_analysis$method
  comparisons <- config$differential_analysis$comparisons

  results_list <- list()

  # 对每个比较进行分析
  for (i in seq_along(comparisons)) {
    comp <- comparisons[[i]]
    comp_name <- comp$name

    message(sprintf("\n[Comparison %d/%d] %s", i, length(comparisons), comp_name))
    message(sprintf("  Group1: %s", comp$group1))
    message(sprintf("  Group2: %s", comp$group2))

    # 执行差异分析
    result <- run_differential_analysis(
      expr = expr,
      metadata = metadata,
      group1 = comp$group1,
      group2 = comp$group2,
      method = method,
      config = config
    )

    result$comparison_name <- comp_name
    results_list[[comp_name]] <- result
  }

  cat("\n")
  cat("================================================================================\n")
  cat("  差异分析完成\n")
  cat(sprintf("  - 完成 %d 个比较分析\n", length(comparisons)))
  cat("================================================================================\n\n")

  return(results_list)
}

#' 执行差异分析
#'
#' @param expr 表达矩阵
#' @param metadata 元数据
#' @param group1 组1名称
#' @param group2 组2名称
#' @param method 分析方法
#' @param config 配置
#' @return 差异分析结果
run_differential_analysis <- function(expr, metadata, group1, group2, method, config) {

  # 提取样本类型信息
  type_col <- config$data$sample_type_column
  if (!type_col %in% colnames(metadata)) {
    stop("Sample type column '", type_col, "' not found in metadata")
  }

  sample_type <- metadata[[type_col]]

  # 筛选相关样本
  keep_samples <- sample_type %in% c(group1, group2)
  expr_sub <- expr[, keep_samples, drop = FALSE]
  sample_type_sub <- factor(sample_type[keep_samples], levels = c(group1, group2))

  n_group1 <- sum(sample_type_sub == group1)
  n_group2 <- sum(sample_type_sub == group2)

  message(sprintf("  Sample sizes: %s (n=%d) vs %s (n=%d)",
                  group1, n_group1, group2, n_group2))

  # 检查样本量
  if (n_group1 < 2 || n_group2 < 2) {
    warning("Not enough samples for differential analysis (need >= 2 per group)")
    return(NULL)
  }

  # 根据方法调用不同的分析函数
  result <- switch(method,
    "limma" = run_limma_analysis(expr_sub, sample_type_sub, config),
    "DESeq2" = run_deseq2_analysis(expr_sub, sample_type_sub, config),
    "edgeR" = run_edger_analysis(expr_sub, sample_type_sub, config),
    "wilcoxon" = run_wilcoxon_analysis(expr_sub, sample_type_sub, config),
    stop("Unknown differential analysis method: ", method)
  )

  # 添加统计信息
  result$n_total <- nrow(result$results)
  result$n_significant <- sum(result$results$significant, na.rm = TRUE)
  result$n_upregulated <- sum(result$results$significant &
                               result$results$logFC > 0, na.rm = TRUE)
  result$n_downregulated <- sum(result$results$significant &
                                 result$results$logFC < 0, na.rm = TRUE)

  message(sprintf("  Results: %d total, %d significant (%.1f%%)",
                  result$n_total,
                  result$n_significant,
                  100 * result$n_significant / result$n_total))
  message(sprintf("    Up: %d, Down: %d",
                  result$n_upregulated, result$n_downregulated))

  return(result)
}

#' limma差异分析
#'
#' @param expr 表达矩阵
#' @param groups 分组因子
#' @param config 配置
#' @return 分析结果列表
run_limma_analysis <- function(expr, groups, config) {

  if (!requireNamespace("limma", quietly = TRUE)) {
    stop("Package 'limma' is required")
  }

  library(limma)

  message("  Running limma-trend analysis...")

  # 构建设计矩阵 (0+编码)
  design <- model.matrix(~ 0 + groups)
  colnames(design) <- levels(groups)

  # 拟合线性模型
  fit <- limma::lmFit(expr, design)

  # 构建对比矩阵
  contrast_formula <- sprintf("%s - %s", levels(groups)[1], levels(groups)[2])
  contrast <- limma::makeContrasts(contrasts = contrast_formula, levels = design)

  # 对比拟合
  fit2 <- limma::contrasts.fit(fit, contrast)

  # 经验贝叶斯
  fit2 <- limma::eBayes(fit2,
                        trend = config$differential_analysis$limma_trend,
                        robust = config$differential_analysis$limma_robust)

  # 提取结果
  results <- limma::topTable(fit2, number = Inf, sort.by = "P")

  # 标准化结果格式
  results <- format_de_results(results, config, method = "limma")

  return(list(
    results = results,
    fit = fit2,
    method = "limma"
  ))
}

#' DESeq2差异分析
#'
#' @param expr 表达矩阵 (应为count数据)
#' @param groups 分组因子
#' @param config 配置
#' @return 分析结果列表
run_deseq2_analysis <- function(expr, groups, config) {

  if (!requireNamespace("DESeq2", quietly = TRUE)) {
    stop("Package 'DESeq2' is required")
  }

  library(DESeq2)

  message("  Running DESeq2 analysis...")
  message("  Note: DESeq2 requires count data, not log-transformed data")

  # 将数据转换为整数 (如果是log数据先反log)
  if (max(expr, na.rm = TRUE) < 100) {
    message("  Detected log-like data, converting back to counts...")
    expr <- round(2^expr - 1)
  } else {
    expr <- round(expr)
  }

  # 构建DESeq数据集
  coldata <- data.frame(condition = groups, row.names = colnames(expr))

  dds <- DESeq2::DESeqDataSetFromMatrix(
    countData = expr,
    colData = coldata,
    design = ~ condition
  )

  # 运行DESeq2
  dds <- DESeq2::DESeq(dds,
                       test = config$differential_analysis$deseq2_test,
                       fitType = config$differential_analysis$deseq2_fit_type)

  # 提取结果
  res <- DESeq2::results(dds, contrast = c("condition", levels(groups)[1], levels(groups)[2]))

  # 转换为data.frame
  results <- as.data.frame(res)
  results$gene <- rownames(results)

  # 标准化列名
  results <- results %>%
    select(gene, logFC = log2FoldChange, baseMean, P.Value = pvalue, adj.P.Val = padj) %>%
    na.omit()

  # 添加显著性标记
  results <- format_de_results(results, config, method = "DESeq2")

  return(list(
    results = results,
    dds = dds,
    method = "DESeq2"
  ))
}

#' edgeR差异分析
#'
#' @param expr 表达矩阵
#' @param groups 分组因子
#' @param config 配置
#' @return 分析结果列表
run_edger_analysis <- function(expr, groups, config) {

  if (!requireNamespace("edgeR", quietly = TRUE)) {
    stop("Package 'edgeR' is required")
  }

  library(edgeR)

  message("  Running edgeR analysis...")

  # 将数据转换为整数
  if (max(expr, na.rm = TRUE) < 100) {
    expr <- round(2^expr - 1)
  } else {
    expr <- round(expr)
  }

  # 创建DGEList对象
  dge <- edgeR::DGEList(counts = expr, group = groups)

  # 过滤低表达基因
  keep <- edgeR::filterByExpr(dge)
  dge <- dge[keep, , keep.lib.sizes = FALSE]

  # 计算归一化因子
  dge <- edgeR::calcNormFactors(dge)

  # 估计离散度
  design <- model.matrix(~ 0 + groups)
  dge <- edgeR::estimateDisp(dge, design)

  # 拟合模型
  fit <- edgeR::glmQLFit(dge, design)

  # 对比
  contrast_formula <- sprintf("%s - %s", levels(groups)[1], levels(groups)[2])
  contrast <- limma::makeContrasts(contrasts = contrast_formula, levels = design)

  qlf <- edgeR::glmQLFTest(fit, contrast = contrast)

  # 提取结果
  results <- edgeR::topTags(qlf, n = Inf)$table
  results$gene <- rownames(results)

  # 标准化列名
  results <- results %>%
    select(gene, logFC, logCPM, P.Value = PValue, adj.P.Val = FDR)

  results <- format_de_results(results, config, method = "edgeR")

  return(list(
    results = results,
    dge = dge,
    method = "edgeR"
  ))
}

#' Wilcoxon秩和检验
#'
#' @param expr 表达矩阵
#' @param groups 分组因子
#' @param config 配置
#' @return 分析结果列表
run_wilcoxon_analysis <- function(expr, groups, config) {

  message("  Running Wilcoxon rank-sum test...")

  group1_samples <- groups == levels(groups)[1]
  group2_samples <- groups == levels(groups)[2]

  results <- data.frame(
    gene = rownames(expr),
    mean_group1 = rowMeans(expr[, group1_samples, drop = FALSE], na.rm = TRUE),
    mean_group2 = rowMeans(expr[, group2_samples, drop = FALSE], na.rm = TRUE),
    logFC = NA,
    P.Value = NA,
    stringsAsFactors = FALSE
  )

  # 对每个基因进行Wilcoxon检验
  for (i in 1:nrow(expr)) {
    test_result <- wilcox.test(
      expr[i, group1_samples],
      expr[i, group2_samples],
      exact = FALSE
    )
    results$P.Value[i] <- test_result$p.value
  }

  # 计算logFC
  results$logFC <- results$mean_group1 - results$mean_group2

  # 多重检验校正
  results$adj.P.Val <- p.adjust(results$P.Value, method = "BH")

  results <- format_de_results(results, config, method = "Wilcoxon")

  return(list(
    results = results,
    method = "Wilcoxon"
  ))
}

#' 格式化差异分析结果
#'
#' @param results 原始结果
#' @param config 配置
#' @param method 分析方法
#' @return 格式化后的结果
format_de_results <- function(results, config, method = NULL) {

  # 确保必需列存在
  required_cols <- c("gene", "logFC", "P.Value", "adj.P.Val")
  missing_cols <- setdiff(required_cols, colnames(results))

  if (length(missing_cols) > 0) {
    warning("Missing columns in results: ", paste(missing_cols, collapse = ", "))
  }

  # 提取阈值
  p_cutoff <- if (config$differential_analysis$use_adjusted_p) {
    config$differential_analysis$adj_p_value_cutoff
  } else {
    config$differential_analysis$p_value_cutoff
  }

  logfc_cutoff <- config$differential_analysis$logfc_cutoff

  # 判断显著性
  if (config$differential_analysis$use_adjusted_p) {
    results$significant <- !is.na(results$adj.P.Val) &
      results$adj.P.Val < p_cutoff &
      abs(results$logFC) >= logfc_cutoff
  } else {
    results$significant <- !is.na(results$P.Value) &
      results$P.Value < p_cutoff &
      abs(results$logFC) >= logfc_cutoff
  }

  # 添加变化方向
  results$regulation <- ifelse(results$logFC > 0, "Up", "Down")
  results$regulation[!results$significant] <- "Not Sig"

  # 排序
  results <- results %>%
    arrange(P.Value)

  # 添加方法信息
  if (!is.null(method)) {
    attr(results, "method") <- method
  }

  return(results)
}

#' 保存差异分析结果
#'
#' @param de_results 差异分析结果列表
#' @param output_dir 输出目录
#' @param config 配置
save_de_results <- function(de_results, output_dir = "data_output/differential", config) {

  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

  for (comp_name in names(de_results)) {
    result <- de_results[[comp_name]]

    if (is.null(result)) next

    # 保存完整结果
    if (config$differential_analysis$export_full_results) {
      full_file <- file.path(output_dir, sprintf("%s_full_results.csv", comp_name))
      write.csv(result$results, full_file, row.names = FALSE)
      message("Saved full results: ", full_file)
    }

    # 保存显著基因
    sig_genes <- result$results %>% filter(significant == TRUE)
    sig_file <- file.path(output_dir, sprintf("%s_significant_genes.csv", comp_name))
    write.csv(sig_genes, sig_file, row.names = FALSE)
    message(sprintf("Saved %d significant genes: %s", nrow(sig_genes), sig_file))

    # 保存top基因
    n_top <- config$differential_analysis$export_top_genes
    top_genes <- head(result$results, n_top)
    top_file <- file.path(output_dir, sprintf("%s_top%d_genes.csv", comp_name, n_top))
    write.csv(top_genes, top_file, row.names = FALSE)

    # 保存统计摘要
    summary_file <- file.path(output_dir, sprintf("%s_summary.txt", comp_name))
    sink(summary_file)
    cat(sprintf("Differential Analysis Summary: %s\n", comp_name))
    cat(sprintf("Method: %s\n", result$method))
    cat(sprintf("Total genes: %d\n", result$n_total))
    cat(sprintf("Significant genes: %d (%.1f%%)\n",
                result$n_significant,
                100 * result$n_significant / result$n_total))
    cat(sprintf("  Upregulated: %d\n", result$n_upregulated))
    cat(sprintf("  Downregulated: %d\n", result$n_downregulated))
    sink()
  }

  message("\nAll DE results saved to: ", output_dir)

  return(invisible(output_dir))
}
