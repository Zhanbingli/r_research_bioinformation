# ==============================================================================
# 免疫浸润分析模块
# 功能: 免疫细胞浸润评估、免疫评分、肿瘤微环境分析
# ==============================================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
})

#' 免疫浸润分析主函数
#'
#' @param expr 表达矩阵
#' @param metadata 元数据
#' @param config 配置
#' @return 免疫浸润分析结果
perform_immune_infiltration_analysis <- function(expr, metadata = NULL, config) {

  if (!config$advanced_analysis$immune_infiltration$enable) {
    message("Immune infiltration analysis is disabled in config")
    return(NULL)
  }

  cat("\n")
  cat("================================================================================\n")
  cat("  免疫浸润分析模块\n")
  cat("================================================================================\n\n")

  methods <- config$advanced_analysis$immune_infiltration$methods
  results <- list()

  # ESTIMATE评分
  if ("ESTIMATE" %in% methods) {
    message("Running ESTIMATE analysis...")
    results$ESTIMATE <- run_estimate_analysis(expr)
  }

  # CIBERSORT (需要signature matrix)
  if ("CIBERSORT" %in% methods) {
    message("Running CIBERSORT analysis...")
    results$CIBERSORT <- run_cibersort_analysis(expr)
  }

  # xCell
  if ("xCell" %in% methods) {
    message("Running xCell analysis...")
    results$xCell <- run_xcell_analysis(expr)
  }

  # ssGSEA免疫细胞标记基因
  message("Running ssGSEA for immune cell signatures...")
  results$ssGSEA_immune <- run_ssgsea_immune(expr)

  cat("\n")
  cat("================================================================================\n")
  cat("  免疫浸润分析完成\n")
  cat("================================================================================\n\n")

  return(results)
}

#' ESTIMATE分析 (肿瘤纯度、免疫评分、基质评分)
#'
#' @param expr 表达矩阵
#' @return ESTIMATE评分
run_estimate_analysis <- function(expr) {

  # 简化版ESTIMATE算法实现
  # 基于免疫和基质相关基因的表达计算评分

  # 免疫相关基因 (示例，实际应使用完整列表)
  immune_genes <- c("CD8A", "CD8B", "GZMA", "GZMB", "PRF1", "IFNG",
                   "CD3D", "CD3E", "CD3G", "CD2", "CD247")

  # 基质相关基因 (示例)
  stromal_genes <- c("COL1A1", "COL1A2", "COL3A1", "COL5A1", "COL6A1",
                    "FN1", "SPARC", "DCN", "BGN", "LUM")

  # 计算免疫评分
  immune_genes_present <- intersect(immune_genes, rownames(expr))
  if (length(immune_genes_present) > 0) {
    immune_score <- colMeans(expr[immune_genes_present, , drop = FALSE], na.rm = TRUE)
  } else {
    immune_score <- rep(NA, ncol(expr))
    warning("No immune genes found in expression matrix")
  }

  # 计算基质评分
  stromal_genes_present <- intersect(stromal_genes, rownames(expr))
  if (length(stromal_genes_present) > 0) {
    stromal_score <- colMeans(expr[stromal_genes_present, , drop = FALSE], na.rm = TRUE)
  } else {
    stromal_score <- rep(NA, ncol(expr))
    warning("No stromal genes found in expression matrix")
  }

  # ESTIMATE评分 = 免疫评分 + 基质评分
  estimate_score <- immune_score + stromal_score

  # 肿瘤纯度(反向关系)
  tumor_purity <- 1 / (1 + estimate_score)

  result <- data.frame(
    sample = colnames(expr),
    ImmuneScore = immune_score,
    StromalScore = stromal_score,
    ESTIMATEScore = estimate_score,
    TumorPurity = tumor_purity,
    stringsAsFactors = FALSE
  )

  rownames(result) <- colnames(expr)

  message(sprintf("  Calculated ESTIMATE scores for %d samples", nrow(result)))

  return(result)
}

#' CIBERSORT分析
#'
#' @param expr 表达矩阵
#' @return CIBERSORT结果
run_cibersort_analysis <- function(expr) {

  # 注意: 完整的CIBERSORT需要signature matrix和专门的算法
  # 这里提供简化版本，实际使用时应使用CIBERSORT R包或在线工具

  message("  Note: This is a simplified CIBERSORT implementation")
  message("  For accurate results, use the official CIBERSORT tool")

  # 返回占位结果
  result <- data.frame(
    sample = colnames(expr),
    note = "Use official CIBERSORT for accurate immune cell deconvolution",
    stringsAsFactors = FALSE
  )

  return(result)
}

#' xCell分析
#'
#' @param expr 表达矩阵
#' @return xCell结果
run_xcell_analysis <- function(expr) {

  if (requireNamespace("xCell", quietly = TRUE)) {
    tryCatch({
      result <- xCell::xCellAnalysis(expr)
      return(result)
    }, error = function(e) {
      warning("xCell analysis failed: ", e$message)
      return(NULL)
    })
  } else {
    message("  Package 'xCell' not available, skipping")
    return(NULL)
  }
}

#' ssGSEA免疫细胞分析
#'
#' @param expr 表达矩阵
#' @return ssGSEA免疫评分
run_ssgsea_immune <- function(expr) {

  if (!requireNamespace("GSVA", quietly = TRUE)) {
    warning("Package 'GSVA' required for ssGSEA")
    return(NULL)
  }

  library(GSVA)

  # 定义免疫细胞标记基因集
  immune_signatures <- list(
    # CD8+ T细胞
    "CD8_T_cells" = c("CD8A", "CD8B", "GZMA", "GZMB", "PRF1", "IFNG"),

    # CD4+ T细胞
    "CD4_T_cells" = c("CD4", "CD40LG", "ICOS", "IL2", "IL21"),

    # B细胞
    "B_cells" = c("CD19", "CD79A", "CD79B", "MS4A1", "BLK"),

    # NK细胞
    "NK_cells" = c("NCAM1", "NCR1", "KLRD1", "KLRK1", "NKG7"),

    # 巨噬细胞
    "Macrophages" = c("CD68", "CD163", "CSF1R", "MSR1"),

    # 树突状细胞
    "Dendritic_cells" = c("CD1C", "CLEC9A", "FCER1A", "HLA-DRA"),

    # 中性粒细胞
    "Neutrophils" = c("CSF3R", "FCGR3B", "CXCR2", "FPR1"),

    # Treg细胞
    "Treg_cells" = c("FOXP3", "IL2RA", "CTLA4", "IKZF2")
  )

  # 只保留在表达矩阵中存在的基因
  immune_signatures_filtered <- lapply(immune_signatures, function(genes) {
    intersect(genes, rownames(expr))
  })

  # 移除空的基因集
  immune_signatures_filtered <- immune_signatures_filtered[sapply(immune_signatures_filtered, length) > 0]

  if (length(immune_signatures_filtered) == 0) {
    warning("No immune signature genes found in expression matrix")
    return(NULL)
  }

  message(sprintf("  Using %d immune cell signatures", length(immune_signatures_filtered)))

  # 运行ssGSEA
  tryCatch({
    ssgsea_scores <- GSVA::gsva(
      expr,
      immune_signatures_filtered,
      method = "ssgsea",
      ssgsea.norm = TRUE,
      verbose = FALSE
    )

    result <- as.data.frame(t(ssgsea_scores))
    result$sample <- rownames(result)

    message(sprintf("  Calculated immune scores for %d samples", nrow(result)))

    return(result)

  }, error = function(e) {
    warning("ssGSEA failed: ", e$message)
    return(NULL)
  })
}

#' 免疫检查点基因表达分析
#'
#' @param expr 表达矩阵
#' @return 免疫检查点基因表达
analyze_immune_checkpoint_genes <- function(expr) {

  # 常见免疫检查点基因
  checkpoint_genes <- c(
    "PD-1" = "PDCD1",
    "PD-L1" = "CD274",
    "PD-L2" = "PDCD1LG2",
    "CTLA-4" = "CTLA4",
    "LAG-3" = "LAG3",
    "TIM-3" = "HAVCR2",
    "TIGIT" = "TIGIT",
    "VISTA" = "VSIR",
    "B7-H3" = "CD276",
    "IDO1" = "IDO1"
  )

  # 提取在表达矩阵中存在的检查点基因
  checkpoint_genes_present <- checkpoint_genes[checkpoint_genes %in% rownames(expr)]

  if (length(checkpoint_genes_present) == 0) {
    warning("No immune checkpoint genes found in expression matrix")
    return(NULL)
  }

  checkpoint_expr <- expr[checkpoint_genes_present, , drop = FALSE]

  # 转置，样本为行
  result <- as.data.frame(t(checkpoint_expr))
  result$sample <- rownames(result)

  # 使用易读的名称
  names_map <- names(checkpoint_genes_present)
  names(names_map) <- checkpoint_genes_present
  colnames(result)[1:length(checkpoint_genes_present)] <- names_map[checkpoint_genes_present]

  message(sprintf("  Found %d immune checkpoint genes", length(checkpoint_genes_present)))

  return(result)
}

#' 可视化免疫浸润结果
#'
#' @param immune_results 免疫分析结果
#' @param metadata 元数据
#' @param output_dir 输出目录
plot_immune_results <- function(immune_results, metadata = NULL, output_dir = "data_output/immune/figures") {

  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

  # 1. ESTIMATE评分箱线图
  if (!is.null(immune_results$ESTIMATE)) {
    if (!is.null(metadata) && "type" %in% colnames(metadata)) {
      # 添加分组信息
      immune_results$ESTIMATE$group <- metadata$type[match(immune_results$ESTIMATE$sample, rownames(metadata))]

      p <- ggplot(immune_results$ESTIMATE, aes(x = group, y = ImmuneScore, fill = group)) +
        geom_boxplot() +
        geom_jitter(width = 0.2, alpha = 0.3) +
        labs(title = "Immune Score by Group", y = "Immune Score", x = "") +
        theme_bw() +
        theme(legend.position = "none")

      ggsave(file.path(output_dir, "immune_score_boxplot.png"), p, width = 6, height = 5, dpi = 300)

      # 基质评分
      p2 <- ggplot(immune_results$ESTIMATE, aes(x = group, y = StromalScore, fill = group)) +
        geom_boxplot() +
        geom_jitter(width = 0.2, alpha = 0.3) +
        labs(title = "Stromal Score by Group", y = "Stromal Score", x = "") +
        theme_bw() +
        theme(legend.position = "none")

      ggsave(file.path(output_dir, "stromal_score_boxplot.png"), p2, width = 6, height = 5, dpi = 300)

      # 肿瘤纯度
      p3 <- ggplot(immune_results$ESTIMATE, aes(x = group, y = TumorPurity, fill = group)) +
        geom_boxplot() +
        geom_jitter(width = 0.2, alpha = 0.3) +
        labs(title = "Tumor Purity by Group", y = "Tumor Purity", x = "") +
        theme_bw() +
        theme(legend.position = "none")

      ggsave(file.path(output_dir, "tumor_purity_boxplot.png"), p3, width = 6, height = 5, dpi = 300)
    }
  }

  # 2. ssGSEA免疫细胞热图
  if (!is.null(immune_results$ssGSEA_immune)) {
    immune_mat <- as.matrix(immune_results$ssGSEA_immune[, -ncol(immune_results$ssGSEA_immune)])
    rownames(immune_mat) <- immune_results$ssGSEA_immune$sample

    png(file.path(output_dir, "immune_cells_heatmap.png"), width = 10, height = 8, units = "in", res = 300)
    pheatmap::pheatmap(
      t(immune_mat),
      scale = "row",
      show_colnames = FALSE,
      main = "Immune Cell Infiltration (ssGSEA)"
    )
    dev.off()
  }

  message(sprintf("Immune infiltration plots saved to: %s", output_dir))

  return(invisible(output_dir))
}

#' 保存免疫浸润结果
#'
#' @param immune_results 免疫分析结果
#' @param output_dir 输出目录
save_immune_results <- function(immune_results, output_dir = "data_output/immune") {

  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

  # 保存ESTIMATE结果
  if (!is.null(immune_results$ESTIMATE)) {
    write.csv(immune_results$ESTIMATE,
              file.path(output_dir, "ESTIMATE_scores.csv"),
              row.names = FALSE)
  }

  # 保存ssGSEA结果
  if (!is.null(immune_results$ssGSEA_immune)) {
    write.csv(immune_results$ssGSEA_immune,
              file.path(output_dir, "ssGSEA_immune_scores.csv"),
              row.names = FALSE)
  }

  # 保存CIBERSORT结果
  if (!is.null(immune_results$CIBERSORT) && nrow(immune_results$CIBERSORT) > 1) {
    write.csv(immune_results$CIBERSORT,
              file.path(output_dir, "CIBERSORT_results.csv"),
              row.names = FALSE)
  }

  # 保存xCell结果
  if (!is.null(immune_results$xCell)) {
    write.csv(immune_results$xCell,
              file.path(output_dir, "xCell_results.csv"),
              row.names = TRUE)
  }

  # 保存完整对象
  saveRDS(immune_results, file.path(output_dir, "immune_results.rds"))

  message(sprintf("\nImmune infiltration results saved to: %s", output_dir))

  return(invisible(output_dir))
}
