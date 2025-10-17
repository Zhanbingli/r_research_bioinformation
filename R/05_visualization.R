# ==============================================================================
# 可视化模块
# 功能: PCA、火山图、热图、富集分析图等
# ==============================================================================

suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
})

#' 生成所有可视化图形
#'
#' @param expr 表达矩阵
#' @param metadata 元数据
#' @param de_results 差异分析结果
#' @param enrichment_results 富集分析结果
#' @param config 配置
#' @param output_dir 输出目录
generate_all_plots <- function(expr, metadata = NULL, de_results = NULL,
                               enrichment_results = NULL, config,
                               output_dir = "data_output/figures") {

  cat("\n")
  cat("================================================================================\n")
  cat("  可视化模块\n")
  cat("================================================================================\n\n")

  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

  # 降维可视化
  if (config$visualization$plot_pca) {
    message("Generating PCA plots...")
    plot_pca_analysis(expr, metadata, config, output_dir)
  }

  if (config$visualization$plot_umap) {
    message("Generating UMAP plots...")
    plot_umap_analysis(expr, metadata, config, output_dir)
  }

  # 差异分析可视化
  if (!is.null(de_results)) {
    for (comp_name in names(de_results)) {
      de_result <- de_results[[comp_name]]
      if (is.null(de_result)) next

      comp_dir <- file.path(output_dir, comp_name)
      dir.create(comp_dir, recursive = TRUE, showWarnings = FALSE)

      if (config$visualization$plot_volcano) {
        message(sprintf("Generating volcano plot for %s...", comp_name))
        plot_volcano(de_result$results, comp_name, config, comp_dir)
      }

      if (config$visualization$plot_heatmap) {
        message(sprintf("Generating heatmap for %s...", comp_name))
        plot_de_heatmap(expr, de_result$results, metadata, config, comp_dir)
      }
    }
  }

  # 富集分析可视化
  if (!is.null(enrichment_results)) {
    for (comp_name in names(enrichment_results)) {
      enrich_result <- enrichment_results[[comp_name]]

      comp_dir <- file.path(output_dir, comp_name, "enrichment")
      dir.create(comp_dir, recursive = TRUE, showWarnings = FALSE)

      # ORA可视化
      if (!is.null(enrich_result$ora)) {
        message(sprintf("Generating enrichment plots for %s (ORA)...", comp_name))
        plot_enrichment_results(enrich_result$ora, "ORA", config, comp_dir)
      }

      # GSEA可视化
      if (!is.null(enrich_result$gsea)) {
        message(sprintf("Generating enrichment plots for %s (GSEA)...", comp_name))
        plot_gsea_results(enrich_result$gsea, config, comp_dir)
      }
    }
  }

  cat("\n")
  cat("================================================================================\n")
  cat("  可视化完成\n")
  cat("  - 图形保存至: ", output_dir, "\n")
  cat("================================================================================\n\n")

  return(invisible(output_dir))
}

#' PCA分析可视化
#'
#' @param expr 表达矩阵
#' @param metadata 元数据
#' @param config 配置
#' @param output_dir 输出目录
plot_pca_analysis <- function(expr, metadata, config, output_dir) {

  # Z-score标准化
  expr_z <- t(scale(t(expr)))
  expr_z[is.na(expr_z)] <- 0

  # PCA计算
  pca <- prcomp(t(expr_z), center = TRUE, scale. = FALSE)

  # 方差解释
  pct_var <- (pca$sdev^2 / sum(pca$sdev^2)) * 100
  pct_var <- round(pct_var[1:10], 2)

  # 准备绘图数据
  pca_df <- data.frame(
    PC1 = pca$x[, 1],
    PC2 = pca$x[, 2],
    PC3 = pca$x[, 3],
    sample = rownames(pca$x)
  )

  # 添加分组信息
  if (!is.null(metadata)) {
    type_col <- config$data$sample_type_column
    if (type_col %in% colnames(metadata)) {
      pca_df$group <- metadata[[type_col]][match(pca_df$sample, rownames(metadata))]
    }
  }

  if (!"group" %in% colnames(pca_df)) {
    pca_df$group <- "Sample"
  }

  # PC1 vs PC2
  p1 <- ggplot(pca_df, aes(x = PC1, y = PC2, color = group)) +
    geom_point(size = 3, alpha = 0.8) +
    labs(
      title = "PCA: PC1 vs PC2",
      x = sprintf("PC1 (%.1f%% variance)", pct_var[1]),
      y = sprintf("PC2 (%.1f%% variance)", pct_var[2])
    ) +
    theme_bw(base_size = 14) +
    theme(legend.position = "right")

  save_plot(p1, "PCA_PC1_PC2", output_dir, config)

  # PC1 vs PC3
  p2 <- ggplot(pca_df, aes(x = PC1, y = PC3, color = group)) +
    geom_point(size = 3, alpha = 0.8) +
    labs(
      title = "PCA: PC1 vs PC3",
      x = sprintf("PC1 (%.1f%% variance)", pct_var[1]),
      y = sprintf("PC3 (%.1f%% variance)", pct_var[3])
    ) +
    theme_bw(base_size = 14) +
    theme(legend.position = "right")

  save_plot(p2, "PCA_PC1_PC3", output_dir, config)

  # Scree plot
  scree_data <- data.frame(
    PC = 1:10,
    Variance = pct_var
  )

  p3 <- ggplot(scree_data, aes(x = PC, y = Variance)) +
    geom_line(size = 1) +
    geom_point(size = 3) +
    labs(title = "PCA Scree Plot", x = "Principal Component", y = "% Variance Explained") +
    theme_bw(base_size = 14) +
    scale_x_continuous(breaks = 1:10)

  save_plot(p3, "PCA_scree", output_dir, config)

  return(invisible(pca))
}

#' UMAP可视化
#'
#' @param expr 表达矩阵
#' @param metadata 元数据
#' @param config 配置
#' @param output_dir 输出目录
plot_umap_analysis <- function(expr, metadata, config, output_dir) {

  if (!requireNamespace("uwot", quietly = TRUE)) {
    warning("Package 'uwot' required for UMAP")
    return(NULL)
  }

  library(uwot)

  # Z-score标准化
  expr_z <- t(scale(t(expr)))
  expr_z[is.na(expr_z)] <- 0

  # UMAP计算
  set.seed(config$reproducibility$seed)
  umap_result <- uwot::umap(
    t(expr_z),
    n_neighbors = 15,
    min_dist = 0.3,
    metric = "cosine"
  )

  # 准备绘图数据
  umap_df <- data.frame(
    UMAP1 = umap_result[, 1],
    UMAP2 = umap_result[, 2],
    sample = colnames(expr)
  )

  # 添加分组信息
  if (!is.null(metadata)) {
    type_col <- config$data$sample_type_column
    if (type_col %in% colnames(metadata)) {
      umap_df$group <- metadata[[type_col]][match(umap_df$sample, rownames(metadata))]
    }
  }

  if (!"group" %in% colnames(umap_df)) {
    umap_df$group <- "Sample"
  }

  # 绘图
  p <- ggplot(umap_df, aes(x = UMAP1, y = UMAP2, color = group)) +
    geom_point(size = 3, alpha = 0.8) +
    labs(title = "UMAP Visualization") +
    theme_bw(base_size = 14) +
    theme(legend.position = "right")

  save_plot(p, "UMAP", output_dir, config)

  return(invisible(umap_result))
}

#' 火山图
#'
#' @param de_table 差异分析结果表
#' @param comparison_name 比较名称
#' @param config 配置
#' @param output_dir 输出目录
plot_volcano <- function(de_table, comparison_name, config, output_dir) {

  if (!requireNamespace("ggrepel", quietly = TRUE)) {
    warning("Package 'ggrepel' recommended for better volcano plots")
  }

  library(ggrepel)

  # 准备数据
  plot_data <- de_table %>%
    mutate(
      neg_log10_p = -log10(P.Value),
      plot_label = ifelse(significant & abs(logFC) > 2, gene, "")
    )

  # 配色
  colors <- c("Up" = "#d62728", "Down" = "#1f77b4", "Not Sig" = "grey70")

  # 绘图
  p <- ggplot(plot_data, aes(x = logFC, y = neg_log10_p, color = regulation)) +
    geom_point(alpha = 0.6, size = 1.5) +
    scale_color_manual(values = colors) +
    geom_vline(xintercept = c(-1, 1), linetype = "dashed", color = "grey50") +
    geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "grey50") +
    labs(
      title = sprintf("Volcano Plot: %s", comparison_name),
      x = "log2 Fold Change",
      y = "-log10(P-value)",
      color = "Regulation"
    ) +
    theme_bw(base_size = 14) +
    theme(legend.position = "right")

  # 添加标签
  if (requireNamespace("ggrepel", quietly = TRUE)) {
    top_genes <- plot_data %>%
      filter(significant == TRUE) %>%
      arrange(P.Value) %>%
      head(20)

    p <- p + ggrepel::geom_text_repel(
      data = top_genes,
      aes(label = gene),
      size = 3,
      max.overlaps = 20,
      box.padding = 0.5
    )
  }

  save_plot(p, "volcano", output_dir, config)

  return(invisible(p))
}

#' 差异基因热图
#'
#' @param expr 表达矩阵
#' @param de_table 差异分析结果表
#' @param metadata 元数据
#' @param config 配置
#' @param output_dir 输出目录
plot_de_heatmap <- function(expr, de_table, metadata, config, output_dir) {

  if (!requireNamespace("pheatmap", quietly = TRUE)) {
    warning("Package 'pheatmap' required for heatmaps")
    return(NULL)
  }

  library(pheatmap)

  # 提取top差异基因
  n_top <- config$visualization$heatmap_top_genes
  top_genes <- de_table %>%
    filter(significant == TRUE) %>%
    arrange(P.Value) %>%
    head(n_top) %>%
    pull(gene)

  if (length(top_genes) == 0) {
    message("  No significant genes for heatmap")
    return(NULL)
  }

  # 提取表达数据
  expr_sub <- expr[rownames(expr) %in% top_genes, , drop = FALSE]

  # Z-score标准化
  expr_z <- t(scale(t(expr_sub)))

  # 准备注释
  annotation_col <- NULL
  if (!is.null(metadata)) {
    type_col <- config$data$sample_type_column
    if (type_col %in% colnames(metadata)) {
      annotation_col <- data.frame(
        Group = metadata[[type_col]],
        row.names = rownames(metadata)
      )
    }
  }

  # 生成热图
  output_file <- file.path(output_dir,
    sprintf("heatmap_top%d.%s", n_top, config$visualization$figure_format))

  pheatmap::pheatmap(
    expr_z,
    annotation_col = annotation_col,
    show_rownames = ifelse(nrow(expr_z) <= 50, TRUE, FALSE),
    show_colnames = FALSE,
    clustering_distance_rows = "euclidean",
    clustering_distance_cols = "euclidean",
    clustering_method = "ward.D2",
    fontsize = 10,
    filename = output_file,
    width = 10,
    height = 8
  )

  message(sprintf("  Heatmap saved: %s", output_file))

  return(invisible(NULL))
}

#' 富集分析结果可视化
#'
#' @param ora_results ORA结果列表
#' @param analysis_type 分析类型
#' @param config 配置
#' @param output_dir 输出目录
plot_enrichment_results <- function(ora_results, analysis_type, config, output_dir) {

  if (!requireNamespace("enrichplot", quietly = TRUE)) {
    warning("Package 'enrichplot' recommended for enrichment plots")
    return(NULL)
  }

  library(enrichplot)

  for (db_name in names(ora_results)) {
    enrich_obj <- ora_results[[db_name]]

    if (is.null(enrich_obj) || nrow(enrich_obj@result) == 0) next

    # Dotplot
    if (config$visualization$plot_dotplot) {
      tryCatch({
        p <- enrichplot::dotplot(enrich_obj, showCategory = 20) +
          labs(title = sprintf("%s Enrichment: %s", analysis_type, db_name))

        save_plot(p, sprintf("%s_%s_dotplot", analysis_type, db_name),
                  output_dir, config)
      }, error = function(e) {
        message(sprintf("  Warning: Failed to create dotplot for %s", db_name))
      })
    }

    # Barplot
    if (config$visualization$plot_barplot) {
      tryCatch({
        p <- enrichplot::barplot(enrich_obj, showCategory = 20) +
          labs(title = sprintf("%s Enrichment: %s", analysis_type, db_name))

        save_plot(p, sprintf("%s_%s_barplot", analysis_type, db_name),
                  output_dir, config)
      }, error = function(e) {
        message(sprintf("  Warning: Failed to create barplot for %s", db_name))
      })
    }
  }

  return(invisible(NULL))
}

#' GSEA结果可视化
#'
#' @param gsea_results GSEA结果列表
#' @param config 配置
#' @param output_dir 输出目录
plot_gsea_results <- function(gsea_results, config, output_dir) {

  for (db_name in names(gsea_results)) {
    gsea_obj <- gsea_results[[db_name]]

    if (is.null(gsea_obj)) next

    # fgsea结果 (data.frame)
    if (is.data.frame(gsea_obj)) {
      plot_fgsea_dotplot(gsea_obj, db_name, config, output_dir)
    }
    # clusterProfiler GSEA结果
    else if (inherits(gsea_obj, "gseaResult")) {
      plot_clusterProfiler_gsea(gsea_obj, db_name, config, output_dir)
    }
  }

  return(invisible(NULL))
}

#' fgsea点图
#'
#' @param fgsea_df fgsea结果data.frame
#' @param db_name 数据库名称
#' @param config 配置
#' @param output_dir 输出目录
plot_fgsea_dotplot <- function(fgsea_df, db_name, config, output_dir) {

  top_pathways <- fgsea_df %>%
    filter(padj < 0.05) %>%
    arrange(padj) %>%
    head(20)

  if (nrow(top_pathways) == 0) {
    message(sprintf("  No significant pathways for %s", db_name))
    return(NULL)
  }

  p <- ggplot(top_pathways, aes(x = NES, y = reorder(pathway, NES), size = size, color = padj)) +
    geom_point(alpha = 0.8) +
    scale_color_gradient(low = "red", high = "blue") +
    labs(
      title = sprintf("GSEA: %s", db_name),
      x = "Normalized Enrichment Score",
      y = NULL,
      size = "Gene Set Size",
      color = "Adjusted P-value"
    ) +
    theme_bw(base_size = 12) +
    theme(axis.text.y = element_text(size = 10))

  save_plot(p, sprintf("GSEA_%s_dotplot", db_name), output_dir, config)

  return(invisible(p))
}

#' clusterProfiler GSEA可视化
#'
#' @param gsea_obj GSEA对象
#' @param db_name 数据库名称
#' @param config 配置
#' @param output_dir 输出目录
plot_clusterProfiler_gsea <- function(gsea_obj, db_name, config, output_dir) {

  if (!requireNamespace("enrichplot", quietly = TRUE)) {
    return(NULL)
  }

  library(enrichplot)

  # Dotplot
  tryCatch({
    p <- enrichplot::dotplot(gsea_obj, showCategory = 20) +
      labs(title = sprintf("GSEA: %s", db_name))

    save_plot(p, sprintf("GSEA_%s_dotplot", db_name), output_dir, config)
  }, error = function(e) {
    message(sprintf("  Warning: Failed to create GSEA dotplot for %s", db_name))
  })

  return(invisible(NULL))
}

#' 保存图形
#'
#' @param plot ggplot对象
#' @param filename 文件名(不含扩展名)
#' @param output_dir 输出目录
#' @param config 配置
save_plot <- function(plot, filename, output_dir, config) {

  format <- config$visualization$figure_format
  width <- config$visualization$figure_width
  height <- config$visualization$figure_height
  dpi <- config$visualization$figure_dpi

  formats <- if (format == "both") c("png", "pdf") else format

  for (fmt in formats) {
    output_file <- file.path(output_dir, sprintf("%s.%s", filename, fmt))

    ggplot2::ggsave(
      filename = output_file,
      plot = plot,
      width = width,
      height = height,
      dpi = dpi,
      units = "in"
    )
  }

  return(invisible(NULL))
}
