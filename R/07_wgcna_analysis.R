# ==============================================================================
# WGCNA共表达网络分析模块
# 功能: 基因共表达网络构建、模块识别、模块与性状关联
# ==============================================================================

suppressPackageStartupMessages({
  library(WGCNA)
  library(dplyr)
})

#' WGCNA主分析函数
#'
#' @param expr 表达矩阵
#' @param metadata 元数据
#' @param config 配置
#' @return WGCNA分析结果
perform_wgcna_analysis <- function(expr, metadata = NULL, config) {

  if (!config$advanced_analysis$wgcna$enable) {
    message("WGCNA analysis is disabled in config")
    return(NULL)
  }

  if (!requireNamespace("WGCNA", quietly = TRUE)) {
    warning("Package 'WGCNA' is required for co-expression network analysis")
    return(NULL)
  }

  cat("\n")
  cat("================================================================================\n")
  cat("  WGCNA共表达网络分析模块\n")
  cat("================================================================================\n\n")

  # 准备数据 (WGCNA需要样本为行，基因为列)
  datExpr <- t(expr)

  message(sprintf("Data: %d samples x %d genes", nrow(datExpr), ncol(datExpr)))

  # 1. 样本聚类检查异常值
  message("\n[1/6] Checking for outlier samples...")
  sample_tree <- hclust(dist(datExpr), method = "average")

  # 可选: 移除异常样本
  # cutHeight <- 15000  # 根据实际情况调整
  # clust <- cutreeStatic(sample_tree, cutHeight = cutHeight, minSize = 10)
  # keepSamples <- (clust == 1)
  # datExpr <- datExpr[keepSamples, ]

  # 2. 选择软阈值(soft-thresholding power)
  message("\n[2/6] Choosing soft-thresholding power...")

  if (config$advanced_analysis$wgcna$soft_power == "auto") {
    powers <- c(1:10, seq(12, 20, by = 2))
    sft <- WGCNA::pickSoftThreshold(datExpr, powerVector = powers, verbose = 0)

    # 选择R^2 > 0.85的最小power
    soft_power <- sft$powerEstimate
    if (is.na(soft_power)) {
      soft_power <- 6  # 默认值
      message(sprintf("  Using default power: %d", soft_power))
    } else {
      message(sprintf("  Selected power: %d (R^2 = %.3f)",
                      soft_power, max(sft$fitIndices$SFT.R.sq)))
    }
  } else {
    soft_power <- as.numeric(config$advanced_analysis$wgcna$soft_power)
    message(sprintf("  Using configured power: %d", soft_power))
  }

  # 3. 构建共表达网络和模块检测
  message("\n[3/6] Constructing co-expression network...")

  net <- WGCNA::blockwiseModules(
    datExpr,
    power = soft_power,
    TOMType = "unsigned",
    minModuleSize = config$advanced_analysis$wgcna$min_module_size,
    reassignThreshold = 0,
    mergeCutHeight = 0.25,
    numericLabels = TRUE,
    pamRespectsDendro = FALSE,
    verbose = 3
  )

  # 模块颜色
  module_colors <- WGCNA::labels2colors(net$colors)
  n_modules <- length(unique(module_colors)) - 1  # 去除grey模块

  message(sprintf("\n  Identified %d modules", n_modules))
  message("  Module sizes:")
  module_sizes <- table(module_colors)
  print(module_sizes)

  # 4. 计算模块特征基因(Module Eigengenes)
  message("\n[4/6] Calculating module eigengenes...")
  MEs <- WGCNA::moduleEigengenes(datExpr, module_colors)$eigengenes
  MEs <- WGCNA::orderMEs(MEs)

  # 5. 模块与性状关联(如果有元数据)
  module_trait_cor <- NULL
  module_trait_pval <- NULL

  if (!is.null(metadata)) {
    message("\n[5/6] Relating modules to traits...")

    # 对齐样本
    common_samples <- intersect(rownames(datExpr), rownames(metadata))
    datExpr_aligned <- datExpr[common_samples, ]
    metadata_aligned <- metadata[common_samples, , drop = FALSE]
    MEs_aligned <- MEs[common_samples, ]

    # 提取数值型性状
    numeric_traits <- sapply(metadata_aligned, is.numeric)
    if (any(numeric_traits)) {
      traits <- metadata_aligned[, numeric_traits, drop = FALSE]

      # 计算相关性
      module_trait_cor <- WGCNA::cor(MEs_aligned, traits, use = "p")
      module_trait_pval <- WGCNA::corPvalueStudent(module_trait_cor, nrow(datExpr_aligned))

      message(sprintf("  Analyzed correlation with %d traits", ncol(traits)))
    } else {
      message("  No numeric traits found in metadata")
    }
  } else {
    message("\n[5/6] Skipping trait correlation (no metadata provided)")
  }

  # 6. 识别hub基因
  message("\n[6/6] Identifying hub genes...")

  hub_genes <- identify_hub_genes(datExpr, module_colors, top_n = 10)

  cat("\n")
  cat("================================================================================\n")
  cat("  WGCNA分析完成\n")
  cat(sprintf("  - 模块数量: %d\n", n_modules))
  cat(sprintf("  - 最大模块大小: %d\n", max(module_sizes)))
  cat("================================================================================\n\n")

  return(list(
    net = net,
    module_colors = module_colors,
    MEs = MEs,
    module_trait_cor = module_trait_cor,
    module_trait_pval = module_trait_pval,
    hub_genes = hub_genes,
    soft_power = soft_power,
    sample_tree = sample_tree,
    datExpr = datExpr
  ))
}

#' 识别hub基因
#'
#' @param datExpr 表达数据
#' @param module_colors 模块颜色
#' @param top_n 每个模块保留的top hub基因数
#' @return hub基因列表
identify_hub_genes <- function(datExpr, module_colors, top_n = 10) {

  hub_genes_list <- list()

  unique_modules <- unique(module_colors)
  unique_modules <- unique_modules[unique_modules != "grey"]

  for (module in unique_modules) {
    # 提取模块内基因
    module_genes <- colnames(datExpr)[module_colors == module]

    if (length(module_genes) < 2) next

    # 计算模块内连接度
    module_expr <- datExpr[, module_genes, drop = FALSE]
    adjacency <- WGCNA::adjacency(t(module_expr), power = 6)
    connectivity <- rowSums(adjacency) - 1

    # 排序并选择top hub基因
    top_hubs <- names(sort(connectivity, decreasing = TRUE)[1:min(top_n, length(connectivity))])

    hub_genes_list[[module]] <- data.frame(
      gene = top_hubs,
      module = module,
      connectivity = connectivity[top_hubs],
      stringsAsFactors = FALSE
    )
  }

  hub_genes_df <- do.call(rbind, hub_genes_list)
  rownames(hub_genes_df) <- NULL

  return(hub_genes_df)
}

#' 可视化WGCNA结果
#'
#' @param wgcna_result WGCNA结果对象
#' @param output_dir 输出目录
plot_wgcna_results <- function(wgcna_result, output_dir = "data_output/wgcna/figures") {

  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

  # 1. 样本聚类树
  png(file.path(output_dir, "sample_clustering.png"), width = 12, height = 6, units = "in", res = 300)
  plot(wgcna_result$sample_tree,
       main = "Sample Clustering",
       sub = "", xlab = "")
  dev.off()

  # 2. 模块树状图
  png(file.path(output_dir, "module_dendrogram.png"), width = 12, height = 6, units = "in", res = 300)
  WGCNA::plotDendroAndColors(
    wgcna_result$sample_tree,
    wgcna_result$module_colors[wgcna_result$net$blockGenes[[1]]],
    "Module colors",
    dendroLabels = FALSE,
    hang = 0.03,
    addGuide = TRUE,
    guideHang = 0.05
  )
  dev.off()

  # 3. 模块-性状热图
  if (!is.null(wgcna_result$module_trait_cor)) {
    png(file.path(output_dir, "module_trait_heatmap.png"), width = 10, height = 8, units = "in", res = 300)

    # 准备显示文本
    textMatrix <- paste(signif(wgcna_result$module_trait_cor, 2), "\n(",
                       signif(wgcna_result$module_trait_pval, 1), ")", sep = "")
    dim(textMatrix) <- dim(wgcna_result$module_trait_cor)

    par(mar = c(6, 8.5, 3, 3))
    WGCNA::labeledHeatmap(
      Matrix = wgcna_result$module_trait_cor,
      xLabels = colnames(wgcna_result$module_trait_cor),
      yLabels = rownames(wgcna_result$module_trait_cor),
      ySymbols = rownames(wgcna_result$module_trait_cor),
      colorLabels = FALSE,
      colors = WGCNA::blueWhiteRed(50),
      textMatrix = textMatrix,
      setStdMargins = FALSE,
      cex.text = 0.5,
      zlim = c(-1, 1),
      main = "Module-Trait Relationships"
    )
    dev.off()
  }

  # 4. 特征基因热图
  png(file.path(output_dir, "module_eigengenes_heatmap.png"), width = 10, height = 8, units = "in", res = 300)
  pheatmap::pheatmap(
    t(wgcna_result$MEs),
    show_colnames = FALSE,
    cluster_rows = TRUE,
    cluster_cols = TRUE,
    main = "Module Eigengenes"
  )
  dev.off()

  message(sprintf("WGCNA plots saved to: %s", output_dir))

  return(invisible(output_dir))
}

#' 保存WGCNA结果
#'
#' @param wgcna_result WGCNA结果
#' @param output_dir 输出目录
save_wgcna_results <- function(wgcna_result, output_dir = "data_output/wgcna") {

  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

  # 1. 保存模块分配
  module_assignment <- data.frame(
    gene = colnames(wgcna_result$datExpr),
    module = wgcna_result$module_colors,
    stringsAsFactors = FALSE
  )
  write.csv(module_assignment,
            file.path(output_dir, "gene_module_assignment.csv"),
            row.names = FALSE)

  # 2. 保存hub基因
  write.csv(wgcna_result$hub_genes,
            file.path(output_dir, "hub_genes.csv"),
            row.names = FALSE)

  # 3. 保存模块特征基因
  write.csv(wgcna_result$MEs,
            file.path(output_dir, "module_eigengenes.csv"),
            row.names = TRUE)

  # 4. 保存模块-性状相关性
  if (!is.null(wgcna_result$module_trait_cor)) {
    write.csv(wgcna_result$module_trait_cor,
              file.path(output_dir, "module_trait_correlation.csv"),
              row.names = TRUE)

    write.csv(wgcna_result$module_trait_pval,
              file.path(output_dir, "module_trait_pvalue.csv"),
              row.names = TRUE)
  }

  # 5. 保存完整对象
  saveRDS(wgcna_result, file.path(output_dir, "wgcna_result.rds"))

  # 6. 生成图表
  plot_wgcna_results(wgcna_result, file.path(output_dir, "figures"))

  message(sprintf("\nWGCNA results saved to: %s", output_dir))

  return(invisible(output_dir))
}
