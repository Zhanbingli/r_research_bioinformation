# ==============================================================================
# 功能富集分析模块
# 功能: GO、KEGG、Hallmark、GSEA等富集分析
# ==============================================================================

suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
})

#' 主富集分析函数
#'
#' @param de_results 差异分析结果列表
#' @param expr 表达矩阵(用于GSEA)
#' @param config 配置列表
#' @return 富集分析结果列表
perform_enrichment_analysis <- function(de_results, expr = NULL, config) {

  if (!config$enrichment$enable) {
    message("Enrichment analysis is disabled in config")
    return(NULL)
  }

  cat("\n")
  cat("================================================================================\n")
  cat("  功能富集分析模块\n")
  cat("================================================================================\n\n")

  enrichment_results <- list()

  for (comp_name in names(de_results)) {
    de_result <- de_results[[comp_name]]

    if (is.null(de_result)) next

    message(sprintf("\n[Enrichment] Processing: %s", comp_name))

    # ORA: 基于显著基因的富集分析
    ora_results <- run_ora_enrichment(de_result$results, config)

    # GSEA: 基于全基因排序的富集分析
    gsea_results <- run_gsea_enrichment(de_result$results, config)

    enrichment_results[[comp_name]] <- list(
      ora = ora_results,
      gsea = gsea_results,
      comparison = comp_name
    )
  }

  cat("\n")
  cat("================================================================================\n")
  cat("  富集分析完成\n")
  cat(sprintf("  - 完成 %d 个比较的富集分析\n", length(de_results)))
  cat("================================================================================\n\n")

  return(enrichment_results)
}

#' ORA富集分析 (Over-Representation Analysis)
#'
#' @param de_table 差异分析结果表
#' @param config 配置
#' @return ORA结果列表
run_ora_enrichment <- function(de_table, config) {

  if (!requireNamespace("clusterProfiler", quietly = TRUE)) {
    warning("Package 'clusterProfiler' is required for ORA")
    return(NULL)
  }

  library(clusterProfiler)

  message("  Running ORA enrichment...")

  # 提取显著上调和下调基因
  sig_genes <- de_table %>% filter(significant == TRUE)
  up_genes <- sig_genes %>% filter(logFC > 0) %>% pull(gene)
  down_genes <- sig_genes %>% filter(logFC < 0) %>% pull(gene)
  all_sig_genes <- sig_genes$gene

  # 背景基因
  background_genes <- de_table$gene

  message(sprintf("    Significant genes: %d (Up: %d, Down: %d)",
                  length(all_sig_genes), length(up_genes), length(down_genes)))

  databases <- config$enrichment$databases
  organism <- config$enrichment$organism
  org_db <- config$enrichment$org_db

  ora_results <- list()

  # GO富集分析
  if (any(grepl("^GO_", databases))) {
    message("  Running GO enrichment...")

    go_categories <- c()
    if ("GO_BP" %in% databases) go_categories <- c(go_categories, "BP")
    if ("GO_MF" %in% databases) go_categories <- c(go_categories, "MF")
    if ("GO_CC" %in% databases) go_categories <- c(go_categories, "CC")

    for (ont in go_categories) {
      tryCatch({
        ego <- clusterProfiler::enrichGO(
          gene = all_sig_genes,
          universe = background_genes,
          OrgDb = org_db,
          keyType = "SYMBOL",
          ont = ont,
          pAdjustMethod = "BH",
          pvalueCutoff = config$enrichment$ora_p_cutoff,
          qvalueCutoff = config$enrichment$ora_q_cutoff
        )

        if (!is.null(ego) && nrow(ego@result) > 0) {
          ora_results[[paste0("GO_", ont)]] <- ego
          message(sprintf("    GO_%s: %d terms enriched", ont, nrow(ego@result)))
        }
      }, error = function(e) {
        warning("GO_", ont, " enrichment failed: ", e$message)
      })
    }
  }

  # KEGG富集分析
  if ("KEGG" %in% databases) {
    message("  Running KEGG enrichment...")

    tryCatch({
      # 需要将SYMBOL转换为ENTREZID
      gene_entrez <- convert_symbol_to_entrez(all_sig_genes, org_db)
      bg_entrez <- convert_symbol_to_entrez(background_genes, org_db)

      if (length(gene_entrez) > 0) {
        kegg <- clusterProfiler::enrichKEGG(
          gene = gene_entrez,
          universe = bg_entrez,
          organism = organism,
          pAdjustMethod = "BH",
          pvalueCutoff = config$enrichment$ora_p_cutoff,
          qvalueCutoff = config$enrichment$ora_q_cutoff
        )

        if (!is.null(kegg) && nrow(kegg@result) > 0) {
          ora_results[["KEGG"]] <- kegg
          message(sprintf("    KEGG: %d pathways enriched", nrow(kegg@result)))
        }
      }
    }, error = function(e) {
      warning("KEGG enrichment failed: ", e$message)
    })
  }

  # Reactome富集分析
  if ("Reactome" %in% databases) {
    message("  Running Reactome enrichment...")

    if (requireNamespace("ReactomePA", quietly = TRUE)) {
      tryCatch({
        gene_entrez <- convert_symbol_to_entrez(all_sig_genes, org_db)

        if (length(gene_entrez) > 0) {
          reactome <- ReactomePA::enrichPathway(
            gene = gene_entrez,
            organism = "human",
            pAdjustMethod = "BH",
            pvalueCutoff = config$enrichment$ora_p_cutoff,
            qvalueCutoff = config$enrichment$ora_q_cutoff
          )

          if (!is.null(reactome) && nrow(reactome@result) > 0) {
            ora_results[["Reactome"]] <- reactome
            message(sprintf("    Reactome: %d pathways enriched", nrow(reactome@result)))
          }
        }
      }, error = function(e) {
        warning("Reactome enrichment failed: ", e$message)
      })
    } else {
      warning("ReactomePA package not available")
    }
  }

  return(ora_results)
}

#' GSEA富集分析
#'
#' @param de_table 差异分析结果表
#' @param config 配置
#' @return GSEA结果列表
run_gsea_enrichment <- function(de_table, config) {

  message("  Running GSEA enrichment...")

  # 构建基因排序列表
  gene_list <- de_table$logFC
  names(gene_list) <- de_table$gene
  gene_list <- sort(gene_list, decreasing = TRUE)

  # 去除NA
  gene_list <- gene_list[!is.na(gene_list)]

  message(sprintf("    Gene list: %d genes", length(gene_list)))

  databases <- config$enrichment$databases
  gsea_results <- list()

  # 使用fgsea进行Hallmark GSEA
  if ("Hallmark" %in% databases) {
    gsea_results[["Hallmark"]] <- run_fgsea_hallmark(gene_list, config)
  }

  # KEGG GSEA
  if ("KEGG" %in% databases && requireNamespace("clusterProfiler", quietly = TRUE)) {
    tryCatch({
      gene_list_entrez <- convert_genelist_to_entrez(gene_list, config$enrichment$org_db)

      if (length(gene_list_entrez) > 10) {
        gsea_kegg <- clusterProfiler::gseKEGG(
          geneList = gene_list_entrez,
          organism = config$enrichment$organism,
          minGSSize = config$enrichment$min_gene_set_size,
          maxGSSize = config$enrichment$max_gene_set_size,
          pvalueCutoff = 1,
          pAdjustMethod = "BH"
        )

        if (!is.null(gsea_kegg) && nrow(gsea_kegg@result) > 0) {
          gsea_results[["KEGG"]] <- gsea_kegg
          message(sprintf("    GSEA KEGG: %d pathways", nrow(gsea_kegg@result)))
        }
      }
    }, error = function(e) {
      warning("GSEA KEGG failed: ", e$message)
    })
  }

  # GO GSEA
  if (any(grepl("^GO_", databases)) && requireNamespace("clusterProfiler", quietly = TRUE)) {
    tryCatch({
      gsea_go <- clusterProfiler::gseGO(
        geneList = gene_list,
        OrgDb = config$enrichment$org_db,
        keyType = "SYMBOL",
        ont = "BP",
        minGSSize = config$enrichment$min_gene_set_size,
        maxGSSize = config$enrichment$max_gene_set_size,
        pvalueCutoff = 1,
        pAdjustMethod = "BH"
      )

      if (!is.null(gsea_go) && nrow(gsea_go@result) > 0) {
        gsea_results[["GO_BP"]] <- gsea_go
        message(sprintf("    GSEA GO: %d terms", nrow(gsea_go@result)))
      }
    }, error = function(e) {
      warning("GSEA GO failed: ", e$message)
    })
  }

  return(gsea_results)
}

#' 使用fgsea进行Hallmark基因集富集
#'
#' @param gene_list 排序的基因列表
#' @param config 配置
#' @return fgsea结果
run_fgsea_hallmark <- function(gene_list, config) {

  if (!requireNamespace("fgsea", quietly = TRUE) ||
      !requireNamespace("msigdbr", quietly = TRUE)) {
    warning("Packages 'fgsea' and 'msigdbr' are required for Hallmark GSEA")
    return(NULL)
  }

  library(fgsea)
  library(msigdbr)

  message("  Running fgsea for Hallmark gene sets...")

  # 获取Hallmark基因集
  species <- ifelse(config$enrichment$organism == "hsa", "Homo sapiens", "Mus musculus")

  tryCatch({
    hallmark_sets <- msigdbr(species = species, category = "H")

    pathways <- split(hallmark_sets$gene_symbol, hallmark_sets$gs_name)

    # 统一大小写
    names(gene_list) <- toupper(names(gene_list))
    pathways <- lapply(pathways, toupper)

    # 运行fgsea
    fgsea_results <- fgsea::fgsea(
      pathways = pathways,
      stats = gene_list,
      minSize = config$enrichment$gsea_min_size,
      maxSize = config$enrichment$gsea_max_size,
      nproc = 1
    )

    fgsea_results <- fgsea_results %>%
      arrange(padj, desc(abs(NES)))

    message(sprintf("    Hallmark GSEA: %d pathways (%.0f significant)",
                    nrow(fgsea_results),
                    sum(fgsea_results$padj < 0.05, na.rm = TRUE)))

    return(fgsea_results)

  }, error = function(e) {
    warning("Hallmark GSEA failed: ", e$message)
    return(NULL)
  })
}

#' 将基因Symbol转换为ENTREZID
#'
#' @param gene_symbols 基因symbol向量
#' @param org_db 注释数据库名称
#' @return ENTREZID向量
convert_symbol_to_entrez <- function(gene_symbols, org_db) {

  if (!requireNamespace("AnnotationDbi", quietly = TRUE)) {
    warning("AnnotationDbi package required for ID conversion")
    return(character(0))
  }

  # 动态加载org.db
  if (!requireNamespace(org_db, quietly = TRUE)) {
    warning(org_db, " package not available")
    return(character(0))
  }

  library(AnnotationDbi, quietly = TRUE)
  library(org_db, character.only = TRUE, quietly = TRUE)

  org_db_obj <- get(org_db)

  mapping <- AnnotationDbi::select(
    org_db_obj,
    keys = gene_symbols,
    keytype = "SYMBOL",
    columns = "ENTREZID"
  )

  entrez_ids <- mapping$ENTREZID[!is.na(mapping$ENTREZID)]
  entrez_ids <- unique(entrez_ids)

  return(entrez_ids)
}

#' 转换基因列表为ENTREZ ID
#'
#' @param gene_list 命名的基因logFC列表
#' @param org_db 注释数据库
#' @return 转换后的列表
convert_genelist_to_entrez <- function(gene_list, org_db) {

  if (!requireNamespace("AnnotationDbi", quietly = TRUE)) {
    return(numeric(0))
  }

  library(AnnotationDbi, quietly = TRUE)
  library(org_db, character.only = TRUE, quietly = TRUE)

  org_db_obj <- get(org_db)

  mapping <- AnnotationDbi::select(
    org_db_obj,
    keys = names(gene_list),
    keytype = "SYMBOL",
    columns = "ENTREZID"
  )

  # 匹配并保留有效的ENTREZ ID
  idx <- match(names(gene_list), mapping$SYMBOL)
  entrez_ids <- mapping$ENTREZID[idx]

  valid <- !is.na(entrez_ids)
  gene_list_entrez <- gene_list[valid]
  names(gene_list_entrez) <- entrez_ids[valid]

  # 去重: 保留每个ENTREZ ID的第一个值
  gene_list_entrez <- gene_list_entrez[!duplicated(names(gene_list_entrez))]

  return(gene_list_entrez)
}

#' 保存富集分析结果
#'
#' @param enrichment_results 富集分析结果列表
#' @param output_dir 输出目录
save_enrichment_results <- function(enrichment_results, output_dir = "data_output/enrichment") {

  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

  for (comp_name in names(enrichment_results)) {
    comp_results <- enrichment_results[[comp_name]]

    comp_dir <- file.path(output_dir, comp_name)
    dir.create(comp_dir, recursive = TRUE, showWarnings = FALSE)

    # 保存ORA结果
    if (!is.null(comp_results$ora)) {
      ora_dir <- file.path(comp_dir, "ORA")
      dir.create(ora_dir, showWarnings = FALSE)

      for (db_name in names(comp_results$ora)) {
        result_obj <- comp_results$ora[[db_name]]

        # 保存为CSV
        result_table <- as.data.frame(result_obj@result)
        csv_file <- file.path(ora_dir, sprintf("%s_enrichment.csv", db_name))
        write.csv(result_table, csv_file, row.names = FALSE)
        message(sprintf("Saved ORA %s: %s", db_name, csv_file))
      }
    }

    # 保存GSEA结果
    if (!is.null(comp_results$gsea)) {
      gsea_dir <- file.path(comp_dir, "GSEA")
      dir.create(gsea_dir, showWarnings = FALSE)

      for (db_name in names(comp_results$gsea)) {
        result_obj <- comp_results$gsea[[db_name]]

        if (is.data.frame(result_obj)) {
          # fgsea结果 (data.frame)
          csv_file <- file.path(gsea_dir, sprintf("%s_GSEA.csv", db_name))
          write.csv(result_obj, csv_file, row.names = FALSE)
        } else if (inherits(result_obj, "gseaResult")) {
          # clusterProfiler GSEA结果
          result_table <- as.data.frame(result_obj@result)
          csv_file <- file.path(gsea_dir, sprintf("%s_GSEA.csv", db_name))
          write.csv(result_table, csv_file, row.names = FALSE)
        }

        message(sprintf("Saved GSEA %s: %s", db_name, csv_file))
      }
    }
  }

  message("\nAll enrichment results saved to: ", output_dir)

  return(invisible(output_dir))
}
