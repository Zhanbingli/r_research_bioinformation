# ==============================================================================
# 数据加载模块
# 功能: 支持TCGA、GEO、代谢组学数据的自动加载和初步解析
# ==============================================================================

suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(readr)
})

#' 自动检测数据来源类型
#'
#' @param input 输入参数(文件路径、GEO ID或TCGA项目ID)
#' @return 数据类型: "tcga", "geo", "metabolomics", "local"
detect_data_source <- function(input) {
  if (grepl("^GSE\\d+$", input, ignore.case = TRUE)) {
    return("geo")
  } else if (grepl("^TCGA-[A-Z]+$", input, ignore.case = TRUE)) {
    return("tcga")
  } else if (file.exists(input)) {
    # 基于文件内容特征判断
    ext <- tools::file_ext(input)
    if (ext %in% c("csv", "tsv", "txt", "xlsx", "rds")) {
      return("local")
    }
  }
  return("unknown")
}

#' 加载本地数据文件
#'
#' @param file_path 文件路径
#' @param na_strings 缺失值字符串
#' @return 数据框
load_local_file <- function(file_path, na_strings = c("", "NA", "N/A", "null")) {

  message("Loading local file: ", file_path)

  ext <- tolower(tools::file_ext(file_path))

  data <- switch(ext,
    "csv" = {
      readr::read_csv(file_path, na = na_strings, show_col_types = FALSE)
    },
    "tsv" = ,
    "txt" = {
      readr::read_tsv(file_path, na = na_strings, show_col_types = FALSE)
    },
    "rds" = {
      readRDS(file_path)
    },
    "xlsx" = {
      if (!requireNamespace("readxl", quietly = TRUE)) {
        stop("Package 'readxl' is required for Excel files")
      }
      readxl::read_excel(file_path, na = na_strings)
    },
    stop("Unsupported file format: ", ext)
  )

  # 转换为data.frame
  if (inherits(data, "tbl_df")) {
    data <- as.data.frame(data)
  }

  message(sprintf("  Loaded: %d rows x %d columns", nrow(data), ncol(data)))

  return(data)
}

#' 从GEO下载数据
#'
#' @param geo_id GEO数据集ID (如 GSE78220)
#' @param download_supp 是否下载补充文件
#' @return 列表，包含表达矩阵和表型数据
load_geo_data <- function(geo_id, download_supp = TRUE) {

  if (!requireNamespace("GEOquery", quietly = TRUE)) {
    stop("Package 'GEOquery' is required for GEO data download")
  }

  message("Downloading GEO dataset: ", geo_id)

  # 下载GEO数据
  gse <- GEOquery::getGEO(geo_id, GSEMatrix = TRUE, AnnotGPL = FALSE)

  if (length(gse) == 0) {
    stop("Failed to download GEO data: ", geo_id)
  }

  # 提取第一个数据集
  eset <- gse[[1]]

  # 提取表达矩阵
  expr <- Biobase::exprs(eset)
  message(sprintf("  Expression matrix: %d genes x %d samples", nrow(expr), ncol(expr)))

  # 提取表型数据
  pheno <- Biobase::pData(eset)
  message(sprintf("  Phenotype data: %d samples x %d variables", nrow(pheno), ncol(pheno)))

  # 尝试下载补充文件
  supp_files <- NULL
  if (download_supp) {
    tryCatch({
      message("  Downloading supplementary files...")
      supp_dir <- file.path("data_input/geo", geo_id)
      dir.create(supp_dir, recursive = TRUE, showWarnings = FALSE)
      GEOquery::getGEOSuppFiles(geo_id, baseDir = "data_input/geo", makeDirectory = TRUE)
      supp_files <- list.files(supp_dir, full.names = TRUE)
      message(sprintf("  Downloaded %d supplementary file(s)", length(supp_files)))
    }, error = function(e) {
      message("  Warning: Failed to download supplementary files")
    })
  }

  return(list(
    expression = expr,
    phenotype = pheno,
    eset = eset,
    supplementary = supp_files,
    geo_id = geo_id
  ))
}

#' 从TCGA下载数据
#'
#' @param project TCGA项目ID (如 TCGA-LIHC)
#' @param data_type 数据类型 ("HTSeq - FPKM", "HTSeq - Counts")
#' @param workflow_type 工作流类型
#' @return 列表，包含表达矩阵和临床数据
load_tcga_data <- function(project,
                           data_type = "Gene Expression Quantification",
                           workflow_type = "STAR - Counts") {

  if (!requireNamespace("TCGAbiolinks", quietly = TRUE)) {
    stop("Package 'TCGAbiolinks' is required for TCGA data download")
  }

  message("Querying TCGA project: ", project)

  # 查询数据
  query <- TCGAbiolinks::GDCquery(
    project = project,
    data.category = "Transcriptome Profiling",
    data.type = data_type,
    workflow.type = workflow_type
  )

  message(sprintf("  Found %d files", nrow(query$results[[1]])))

  # 下载数据
  message("  Downloading data (this may take a while)...")
  TCGAbiolinks::GDCdownload(query, method = "api")

  # 准备数据
  message("  Preparing expression matrix...")
  data <- TCGAbiolinks::GDCprepare(query)

  # 提取表达矩阵
  expr <- SummarizedExperiment::assay(data)

  # 提取临床数据
  clinical <- SummarizedExperiment::colData(data)

  message(sprintf("  Expression matrix: %d genes x %d samples", nrow(expr), ncol(expr)))
  message(sprintf("  Clinical data: %d samples x %d variables", nrow(clinical), ncol(clinical)))

  return(list(
    expression = expr,
    clinical = as.data.frame(clinical),
    summarized_experiment = data,
    project = project
  ))
}

#' 智能数据加载器
#'
#' @param input 输入(文件路径、GEO ID或TCGA项目)
#' @param source 数据来源类型(auto自动检测)
#' @param metadata_file 元数据文件路径(可选)
#' @param config 配置列表
#' @return 标准化的数据列表
load_data <- function(input,
                      source = "auto",
                      metadata_file = NULL,
                      config = NULL) {

  cat("\n")
  cat("================================================================================\n")
  cat("  数据加载模块\n")
  cat("================================================================================\n\n")

  # 自动检测数据来源
  if (source == "auto") {
    source <- detect_data_source(input)
    message("Auto-detected data source: ", toupper(source))
  }

  # 根据数据来源加载数据
  data_obj <- switch(source,
    "geo" = load_geo_data(input),
    "tcga" = load_tcga_data(input),
    "local" = {
      expr <- load_local_file(input)
      metadata <- if (!is.null(metadata_file)) load_local_file(metadata_file) else NULL
      list(expression = expr, metadata = metadata)
    },
    stop("Unknown data source: ", source)
  )

  # 标准化输出格式
  result <- standardize_data_format(data_obj, source, config)

  cat("\n")
  cat("================================================================================\n")
  cat("  数据加载完成\n")
  cat("  - 表达矩阵: ", nrow(result$expression), " 基因 x ",
      ncol(result$expression), " 样本\n", sep = "")
  if (!is.null(result$metadata)) {
    cat("  - 元数据: ", nrow(result$metadata), " 样本 x ",
        ncol(result$metadata), " 变量\n", sep = "")
  }
  cat("================================================================================\n\n")

  return(result)
}

#' 标准化数据格式
#'
#' @param data_obj 原始数据对象
#' @param source 数据来源
#' @param config 配置列表
#' @return 标准化的数据列表
standardize_data_format <- function(data_obj, source, config = NULL) {

  message("\nStandardizing data format...")

  # 提取表达矩阵
  if ("expression" %in% names(data_obj)) {
    expr <- data_obj$expression
  } else {
    expr <- data_obj
  }

  # 确保是矩阵格式
  if (is.data.frame(expr)) {
    # 检查第一列是否为基因名
    first_col <- expr[, 1]
    if (is.character(first_col) || is.factor(first_col)) {
      rownames(expr) <- first_col
      expr <- expr[, -1, drop = FALSE]
    }
    expr <- as.matrix(expr)
  }

  # 检查行列方向
  if (nrow(expr) < ncol(expr)) {
    message("  Transposing matrix (genes now in rows)")
    expr <- t(expr)
  }

  # 提取/构建元数据
  metadata <- NULL
  if ("phenotype" %in% names(data_obj)) {
    metadata <- data_obj$phenotype
  } else if ("clinical" %in% names(data_obj)) {
    metadata <- data_obj$clinical
  } else if ("metadata" %in% names(data_obj)) {
    metadata <- data_obj$metadata
  }

  # 对于TCGA数据，自动解析样本类型
  if (source == "tcga" && is.null(metadata)) {
    metadata <- create_tcga_metadata(colnames(expr), config)
  }

  # 对齐样本
  if (!is.null(metadata)) {
    common_samples <- intersect(colnames(expr), rownames(metadata))
    if (length(common_samples) > 0) {
      expr <- expr[, common_samples, drop = FALSE]
      metadata <- metadata[common_samples, , drop = FALSE]
      message(sprintf("  Aligned %d common samples", length(common_samples)))
    }
  }

  return(list(
    expression = expr,
    metadata = metadata,
    source = source,
    original_data = data_obj
  ))
}

#' 为TCGA样本创建元数据
#'
#' @param sample_names TCGA样本条形码
#' @param config 配置列表
#' @return 元数据data.frame
create_tcga_metadata <- function(sample_names, config = NULL) {

  message("  Creating TCGA metadata from sample barcodes...")

  # 解析样本类型代码
  parse_tcga_type <- function(barcode) {
    parts <- strsplit(barcode, "-|\\.")[[1]]
    if (length(parts) >= 4) {
      type_code <- substr(parts[4], 1, 2)
    } else if (length(parts) == 3) {
      type_code <- substr(parts[3], 1, 2)
    } else {
      return("Unknown")
    }

    # 使用配置中的代码映射，或使用默认值
    tumor_codes <- if (!is.null(config)) {
      config$data$tcga_tumor_codes
    } else {
      c("01", "02", "03", "05", "06", "07", "08", "09")
    }

    normal_codes <- if (!is.null(config)) {
      config$data$tcga_normal_codes
    } else {
      c("11", "12", "13", "14")
    }

    if (type_code %in% tumor_codes) {
      return("Tumor")
    } else if (type_code %in% normal_codes) {
      return("Normal")
    } else {
      return("Unknown")
    }
  }

  sample_type <- sapply(sample_names, parse_tcga_type, USE.NAMES = FALSE)

  metadata <- data.frame(
    sample = sample_names,
    type = factor(sample_type, levels = c("Tumor", "Normal", "Unknown")),
    row.names = sample_names,
    stringsAsFactors = FALSE
  )

  message(sprintf("    Tumor: %d, Normal: %d, Unknown: %d",
                  sum(metadata$type == "Tumor"),
                  sum(metadata$type == "Normal"),
                  sum(metadata$type == "Unknown")))

  return(metadata)
}

#' 保存加载的数据
#'
#' @param data_obj 数据对象
#' @param output_dir 输出目录
save_loaded_data <- function(data_obj, output_dir = "data_output/loaded") {

  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

  # 保存表达矩阵
  expr_file <- file.path(output_dir, "expression_matrix.rds")
  saveRDS(data_obj$expression, expr_file)
  message("Expression matrix saved to: ", expr_file)

  # 保存元数据
  if (!is.null(data_obj$metadata)) {
    meta_file <- file.path(output_dir, "metadata.csv")
    write.csv(data_obj$metadata, meta_file, row.names = TRUE)
    message("Metadata saved to: ", meta_file)
  }

  # 保存完整对象
  full_file <- file.path(output_dir, "data_object.rds")
  saveRDS(data_obj, full_file)
  message("Full data object saved to: ", full_file)

  return(invisible(output_dir))
}
