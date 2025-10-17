# ==============================================================================
# 生存分析模块
# 功能: Kaplan-Meier生存曲线、Cox回归、最佳截断值分析
# ==============================================================================

suppressPackageStartupMessages({
  library(survival)
  library(survminer)
  library(dplyr)
})

#' 主生存分析函数
#'
#' @param expr 表达矩阵
#' @param clinical 临床数据(必须包含生存时间和状态)
#' @param genes 要分析的基因列表(可选,默认使用差异基因)
#' @param config 配置列表
#' @return 生存分析结果列表
perform_survival_analysis <- function(expr, clinical, genes = NULL, config) {

  if (!config$advanced_analysis$survival_analysis$enable) {
    message("Survival analysis is disabled in config")
    return(NULL)
  }

  cat("\n")
  cat("================================================================================\n")
  cat("  生存分析模块\n")
  cat("================================================================================\n\n")

  time_col <- config$advanced_analysis$survival_analysis$time_column
  event_col <- config$advanced_analysis$survival_analysis$event_column

  # 检查必需列
  if (!time_col %in% colnames(clinical)) {
    stop("Time column '", time_col, "' not found in clinical data")
  }
  if (!event_col %in% colnames(clinical)) {
    stop("Event column '", event_col, "' not found in clinical data")
  }

  # 对齐样本
  common_samples <- intersect(colnames(expr), rownames(clinical))
  expr_sub <- expr[, common_samples, drop = FALSE]
  clinical_sub <- clinical[common_samples, , drop = FALSE]

  message(sprintf("Analyzing %d samples with survival data", length(common_samples)))

  # 如果没有指定基因，使用所有基因(但建议使用差异基因)
  if (is.null(genes)) {
    genes <- rownames(expr_sub)
    message("No genes specified, analyzing all genes (may take time)")
  }

  genes <- intersect(genes, rownames(expr_sub))
  message(sprintf("Analyzing %d genes", length(genes)))

  survival_results <- list()

  # 对每个基因进行生存分析
  for (gene in genes) {
    result <- analyze_single_gene_survival(
      gene = gene,
      expr = expr_sub[gene, ],
      time = clinical_sub[[time_col]],
      event = clinical_sub[[event_col]],
      method = config$advanced_analysis$survival_analysis$method
    )

    if (!is.null(result)) {
      survival_results[[gene]] <- result
    }
  }

  # 汇总结果
  summary_df <- do.call(rbind, lapply(names(survival_results), function(g) {
    res <- survival_results[[g]]
    data.frame(
      gene = g,
      cutoff = res$cutoff,
      p_value = res$p_value,
      hr = res$hr,
      hr_lower = res$hr_lower,
      hr_upper = res$hr_upper,
      stringsAsFactors = FALSE
    )
  }))

  # 按p值排序
  summary_df <- summary_df %>% arrange(p_value)
  summary_df$fdr <- p.adjust(summary_df$p_value, method = "BH")

  cat("\n")
  cat("================================================================================\n")
  cat("  生存分析完成\n")
  cat(sprintf("  - 分析基因数: %d\n", nrow(summary_df)))
  cat(sprintf("  - 显著基因数 (P<0.05): %d\n", sum(summary_df$p_value < 0.05)))
  cat("================================================================================\n\n")

  return(list(
    results = summary_df,
    detailed_results = survival_results
  ))
}

#' 单基因生存分析
#'
#' @param gene 基因名
#' @param expr 基因表达值向量
#' @param time 生存时间
#' @param event 生存状态(0/1)
#' @param method 分组方法
#' @return 生存分析结果
analyze_single_gene_survival <- function(gene, expr, time, event, method = "median") {

  # 去除缺失值
  valid_idx <- !is.na(expr) & !is.na(time) & !is.na(event)
  expr <- expr[valid_idx]
  time <- time[valid_idx]
  event <- event[valid_idx]

  if (length(unique(expr)) < 2) {
    return(NULL)
  }

  # 根据方法确定截断值
  if (method == "median") {
    cutoff <- median(expr, na.rm = TRUE)
  } else if (method == "quartile") {
    cutoff <- quantile(expr, 0.75, na.rm = TRUE)
  } else if (method == "auto_cutoff") {
    # 使用survminer的surv_cutpoint自动寻找最佳截断值
    if (requireNamespace("survminer", quietly = TRUE)) {
      df_temp <- data.frame(time = time, event = event, expr = expr)
      tryCatch({
        cut_res <- survminer::surv_cutpoint(df_temp, time = "time", event = "event", variables = "expr")
        cutoff <- cut_res$cutpoint$cutpoint
      }, error = function(e) {
        cutoff <- median(expr, na.rm = TRUE)
      })
    } else {
      cutoff <- median(expr, na.rm = TRUE)
    }
  } else {
    cutoff <- median(expr, na.rm = TRUE)
  }

  # 分组
  group <- ifelse(expr > cutoff, "High", "Low")

  # 检查分组是否有效
  if (length(unique(group)) < 2 || min(table(group)) < 3) {
    return(NULL)
  }

  # Kaplan-Meier分析
  surv_obj <- survival::Surv(time = time, event = event)
  fit <- survival::survfit(surv_obj ~ group)

  # Log-rank检验
  diff_test <- survival::survdiff(surv_obj ~ group)
  p_value <- 1 - pchisq(diff_test$chisq, df = 1)

  # Cox回归计算HR
  cox_fit <- survival::coxph(surv_obj ~ group)
  hr <- exp(coef(cox_fit))
  hr_ci <- exp(confint(cox_fit))

  return(list(
    gene = gene,
    cutoff = cutoff,
    p_value = p_value,
    hr = hr,
    hr_lower = hr_ci[1],
    hr_upper = hr_ci[2],
    fit = fit,
    cox_fit = cox_fit,
    group = group,
    time = time,
    event = event
  ))
}

#' 绘制Kaplan-Meier曲线
#'
#' @param survival_result 单基因生存分析结果
#' @param gene_name 基因名
#' @param output_file 输出文件路径
plot_km_curve <- function(survival_result, gene_name, output_file) {

  if (!requireNamespace("survminer", quietly = TRUE)) {
    warning("Package 'survminer' required for KM plots")
    return(NULL)
  }

  library(survminer)

  # 准备数据
  df <- data.frame(
    time = survival_result$time,
    event = survival_result$event,
    group = survival_result$group
  )

  surv_obj <- survival::Surv(time = df$time, event = df$event)
  fit <- survival::survfit(surv_obj ~ group, data = df)

  # 绘制KM曲线
  p <- survminer::ggsurvplot(
    fit,
    data = df,
    pval = TRUE,
    conf.int = TRUE,
    risk.table = TRUE,
    risk.table.height = 0.25,
    xlab = "Time",
    ylab = "Survival Probability",
    title = sprintf("Kaplan-Meier Curve: %s", gene_name),
    palette = c("#E7B800", "#2E9FDF"),
    legend.labs = c("High Expression", "Low Expression"),
    ggtheme = theme_bw()
  )

  # 保存
  if (!is.null(output_file)) {
    ggplot2::ggsave(
      filename = output_file,
      plot = print(p),
      width = 8,
      height = 8,
      dpi = 300
    )
  }

  return(p)
}

#' 多因素Cox回归
#'
#' @param expr 表达矩阵(选定基因)
#' @param clinical 临床数据
#' @param covariates 协变量列名
#' @param config 配置
#' @return Cox回归结果
multivariate_cox_analysis <- function(expr, clinical, covariates, config) {

  time_col <- config$advanced_analysis$survival_analysis$time_column
  event_col <- config$advanced_analysis$survival_analysis$event_column

  message("Running multivariate Cox regression...")

  # 对齐样本
  common_samples <- intersect(colnames(expr), rownames(clinical))
  expr_sub <- expr[, common_samples, drop = FALSE]
  clinical_sub <- clinical[common_samples, , drop = FALSE]

  # 准备数据
  cox_data <- data.frame(
    time = clinical_sub[[time_col]],
    event = clinical_sub[[event_col]],
    t(expr_sub),
    clinical_sub[, covariates, drop = FALSE]
  )

  # 去除缺失值
  cox_data <- na.omit(cox_data)

  # 构建公式
  formula_str <- paste("Surv(time, event) ~", paste(colnames(cox_data)[-(1:2)], collapse = " + "))
  formula_obj <- as.formula(formula_str)

  # Cox回归
  cox_fit <- survival::coxph(formula_obj, data = cox_data)

  # 提取结果
  cox_summary <- summary(cox_fit)

  result_df <- data.frame(
    variable = rownames(cox_summary$coefficients),
    coef = cox_summary$coefficients[, 1],
    hr = cox_summary$coefficients[, 2],
    se = cox_summary$coefficients[, 3],
    z = cox_summary$coefficients[, 4],
    p_value = cox_summary$coefficients[, 5],
    stringsAsFactors = FALSE
  )

  return(list(
    fit = cox_fit,
    summary = cox_summary,
    results = result_df
  ))
}

#' 保存生存分析结果
#'
#' @param survival_results 生存分析结果
#' @param output_dir 输出目录
#' @param top_n 绘制前N个显著基因的KM曲线
save_survival_results <- function(survival_results, output_dir = "data_output/survival", top_n = 20) {

  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

  # 保存汇总结果
  write.csv(survival_results$results,
            file.path(output_dir, "survival_analysis_summary.csv"),
            row.names = FALSE)

  message(sprintf("Saved survival summary: %s", file.path(output_dir, "survival_analysis_summary.csv")))

  # 绘制top基因的KM曲线
  top_genes <- head(survival_results$results, top_n)

  km_dir <- file.path(output_dir, "km_curves")
  dir.create(km_dir, showWarnings = FALSE)

  message(sprintf("\nGenerating KM curves for top %d genes...", nrow(top_genes)))

  for (i in 1:nrow(top_genes)) {
    gene <- top_genes$gene[i]

    if (gene %in% names(survival_results$detailed_results)) {
      result <- survival_results$detailed_results[[gene]]

      output_file <- file.path(km_dir, sprintf("KM_%s.png", gene))

      tryCatch({
        plot_km_curve(result, gene, output_file)
        message(sprintf("  [%d/%d] %s (P=%.4f)", i, nrow(top_genes), gene, result$p_value))
      }, error = function(e) {
        message(sprintf("  Warning: Failed to plot %s", gene))
      })
    }
  }

  message(sprintf("\nKM curves saved to: %s", km_dir))

  return(invisible(output_dir))
}
