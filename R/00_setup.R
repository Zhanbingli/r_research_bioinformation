# ==============================================================================
# 环境设置和包管理模块
# 功能: 自动检查和安装所需R包, 加载依赖库
# ==============================================================================

#' 检查并安装CRAN包
#'
#' @param packages 字符向量，包含需要安装的包名
#' @param quiet 是否静默安装
install_cran_packages <- function(packages, quiet = TRUE) {
  new_packages <- packages[!packages %in% installed.packages()[, "Package"]]

  if (length(new_packages) > 0) {
    message(sprintf("Installing %d CRAN package(s): %s",
                    length(new_packages),
                    paste(new_packages, collapse = ", ")))
    install.packages(new_packages,
                     dependencies = TRUE,
                     quiet = quiet,
                     repos = "https://cloud.r-project.org/")
  }
}

#' 检查并安装Bioconductor包
#'
#' @param packages 字符向量，包含需要安装的包名
#' @param quiet 是否静默安装
install_bioc_packages <- function(packages, quiet = TRUE) {
  if (!requireNamespace("BiocManager", quietly = TRUE)) {
    install.packages("BiocManager", quiet = quiet)
  }

  new_packages <- packages[!packages %in% installed.packages()[, "Package"]]

  if (length(new_packages) > 0) {
    message(sprintf("Installing %d Bioconductor package(s): %s",
                    length(new_packages),
                    paste(new_packages, collapse = ", ")))
    BiocManager::install(new_packages, ask = FALSE, update = FALSE)
  }
}

#' 设置完整的分析环境
#'
#' @param config 配置列表
#' @return 加载成功的包列表
setup_environment <- function(config = NULL) {

  cat("\n")
  cat("================================================================================\n")
  cat("  生物信息学自动化分析流水线 - 环境初始化\n")
  cat("================================================================================\n\n")

  # 核心CRAN包
  cran_packages <- c(
    # 数据处理
    "data.table", "dplyr", "tidyr", "tibble", "readr", "stringr",

    # 可视化
    "ggplot2", "ggrepel", "pheatmap", "ComplexHeatmap", "RColorBrewer",
    "cowplot", "patchwork",

    # 统计分析
    "matrixStats", "reshape2", "scales",

    # 降维和聚类
    "uwot",  # UMAP
    "Rtsne", # t-SNE

    # 配置文件处理
    "yaml", "jsonlite",

    # 报告生成
    "rmarkdown", "knitr", "kableExtra",

    # 工具包
    "R.utils", "digest", "fs"
  )

  # Bioconductor包
  bioc_packages <- c(
    # 数据下载和处理
    "GEOquery", "TCGAbiolinks", "SummarizedExperiment",

    # 差异分析
    "limma", "edgeR", "DESeq2",

    # 注释数据库
    "AnnotationDbi", "org.Hs.eg.db", "org.Mm.eg.db",

    # 功能富集
    "clusterProfiler", "enrichplot", "DOSE", "fgsea", "msigdbr",
    "pathview", "ReactomePA",

    # 批次效应校正
    "sva",

    # 其他
    "BiocGenerics", "Biobase"
  )

  # 开始安装
  message("Step 1/4: Checking and installing CRAN packages...")
  install_cran_packages(cran_packages, quiet = FALSE)

  message("\nStep 2/4: Checking and installing Bioconductor packages...")
  install_bioc_packages(bioc_packages, quiet = FALSE)

  # 加载必需的包
  message("\nStep 3/4: Loading core packages...")
  core_packages <- c(
    "data.table", "dplyr", "ggplot2", "yaml",
    "limma", "clusterProfiler", "org.Hs.eg.db"
  )

  loaded <- sapply(core_packages, function(pkg) {
    suppressPackageStartupMessages(
      require(pkg, character.only = TRUE, quietly = TRUE)
    )
  })

  if (!all(loaded)) {
    warning("Some core packages failed to load: ",
            paste(names(loaded)[!loaded], collapse = ", "))
  }

  # 设置全局选项
  message("\nStep 4/4: Setting global options...")

  # 禁用科学计数法
  options(scipen = 999)

  # 设置字符串不自动转因子
  options(stringsAsFactors = FALSE)

  # 设置下载超时
  options(timeout = 600)

  # 设置随机种子(如果配置中指定)
  if (!is.null(config) && isTRUE(config$reproducibility$set_seed)) {
    set.seed(config$reproducibility$seed)
    message(sprintf("  - Random seed set to: %d", config$reproducibility$seed))
  }

  # 设置并行计算
  if (!is.null(config) && isTRUE(config$resources$parallel)) {
    n_cores <- config$resources$n_cores
    if (n_cores == "auto") {
      n_cores <- parallel::detectCores() - 1
    }
    message(sprintf("  - Parallel computing enabled: %d cores", n_cores))
  }

  cat("\n")
  cat("================================================================================\n")
  cat("  Environment setup completed successfully!\n")
  cat("  R version: ", R.version.string, "\n")
  cat("  Working directory: ", getwd(), "\n")
  cat("================================================================================\n\n")

  return(invisible(core_packages))
}

#' 检查环境是否准备就绪
#'
#' @return 逻辑值，TRUE表示环境准备就绪
check_environment <- function() {
  required_packages <- c("data.table", "dplyr", "ggplot2", "limma", "clusterProfiler")

  all_installed <- all(sapply(required_packages, function(pkg) {
    requireNamespace(pkg, quietly = TRUE)
  }))

  if (!all_installed) {
    message("Environment not ready. Run setup_environment() first.")
    return(FALSE)
  }

  return(TRUE)
}

#' 获取会话信息
#'
#' @return 会话信息列表
get_session_info <- function() {
  list(
    r_version = R.version.string,
    platform = R.version$platform,
    running = R.version$version.string,
    locale = Sys.getlocale(),
    timezone = Sys.timezone(),
    packages = sessionInfo()$otherPkgs
  )
}

#' 保存会话信息
#'
#' @param output_file 输出文件路径
save_session_info <- function(output_file) {
  sink(output_file)
  cat("# Session Information\n")
  cat("# Generated at:", as.character(Sys.time()), "\n\n")
  print(sessionInfo())
  sink()
  message("Session info saved to: ", output_file)
}

# 如果直接运行此脚本
if (!interactive()) {
  setup_environment()
}
