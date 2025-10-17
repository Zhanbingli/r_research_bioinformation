#!/usr/bin/env Rscript
# ==============================================================================
# 生物信息学自动化分析流水线 - 主脚本
# 功能: 整合所有分析模块，实现一键式自动化分析
# ==============================================================================

# 设置工作目录为项目根目录
if (!interactive()) {
  script_dir <- dirname(sys.frame(1)$ofile)
  setwd(file.path(script_dir, ".."))
}

cat("\n")
cat("################################################################################\n")
cat("#                                                                              #\n")
cat("#       生物信息学自动化分析流水线 v1.0                                          #\n")
cat("#       Bioinformatics Automated Analysis Pipeline                             #\n")
cat("#                                                                              #\n")
cat("################################################################################\n\n")

# ==============================================================================
# 1. 加载依赖和配置
# ==============================================================================

# 加载所有模块
source("R/00_setup.R")
source("R/01_data_loader.R")
source("R/02_preprocessing.R")
source("R/03_differential_analysis.R")
source("R/04_enrichment_analysis.R")
source("R/05_visualization.R")

#' 主分析流水线函数
#'
#' @param input_file 输入文件路径或GEO/TCGA ID
#' @param metadata_file 元数据文件路径(可选)
#' @param config_file 配置文件路径
#' @param output_base 输出基础目录
#' @return 分析结果对象
run_auto_analysis <- function(input_file,
                               metadata_file = NULL,
                               config_file = "config/default_config.yaml",
                               output_base = "data_output") {

  # 记录开始时间
  start_time <- Sys.time()

  cat("\n")
  cat("================================================================================\n")
  cat("  流水线初始化\n")
  cat("================================================================================\n\n")

  # 1. 加载配置
  message("Loading configuration from: ", config_file)
  config <- yaml::read_yaml(config_file)

  # 更新输出目录
  if (!is.null(output_base)) {
    config$project$output_dir <- output_base
  }

  output_dir <- config$project$output_dir
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

  # 2. 设置环境
  message("\nSetting up environment...")
  setup_environment(config)

  # 3. 初始化日志
  if (config$logging$enable) {
    log_file <- file.path(output_dir, "logs", "pipeline.log")
    dir.create(dirname(log_file), recursive = TRUE, showWarnings = FALSE)

    sink(log_file, split = TRUE)
    cat(sprintf("Pipeline started at: %s\n", Sys.time()))
    cat(sprintf("Input: %s\n", input_file))
    cat(sprintf("Config: %s\n", config_file))
    cat(sprintf("Output: %s\n\n", output_dir))
  }

  # ==============================================================================
  # 阶段 1: 数据加载
  # ==============================================================================

  message("\n")
  message("=".repeat(80))
  message("STAGE 1: DATA LOADING")
  message("=".repeat(80))

  data_obj <- load_data(
    input = input_file,
    source = config$data$source,
    metadata_file = metadata_file,
    config = config
  )

  expr <- data_obj$expression
  metadata <- data_obj$metadata

  # 保存加载的数据
  if (config$logging$save_intermediate) {
    save_loaded_data(data_obj, file.path(output_dir, "01_loaded"))
  }

  # ==============================================================================
  # 阶段 2: 数据预处理
  # ==============================================================================

  message("\n")
  message("=".repeat(80))
  message("STAGE 2: DATA PREPROCESSING")
  message("=".repeat(80))

  preprocessed <- preprocess_data(
    expr = expr,
    metadata = metadata,
    config = config
  )

  expr_processed <- preprocessed$expression
  metadata_processed <- preprocessed$metadata

  # 保存预处理数据
  save_preprocessed_data(preprocessed, file.path(output_dir, "02_preprocessed"))

  # ==============================================================================
  # 阶段 3: 质量控制 (集成在可视化中)
  # ==============================================================================

  if (config$quality_control$enable) {
    message("\n")
    message("=".repeat(80))
    message("STAGE 3: QUALITY CONTROL")
    message("=".repeat(80))

    message("Quality control plots will be generated in visualization stage")
  }

  # ==============================================================================
  # 阶段 4: 差异表达分析
  # ==============================================================================

  de_results <- NULL
  if (config$differential_analysis$enable) {
    message("\n")
    message("=".repeat(80))
    message("STAGE 4: DIFFERENTIAL EXPRESSION ANALYSIS")
    message("=".repeat(80))

    de_results <- perform_differential_analysis(
      expr = expr_processed,
      metadata = metadata_processed,
      config = config
    )

    # 保存结果
    save_de_results(de_results, file.path(output_dir, "03_differential"), config)
  }

  # ==============================================================================
  # 阶段 5: 功能富集分析
  # ==============================================================================

  enrichment_results <- NULL
  if (config$enrichment$enable && !is.null(de_results)) {
    message("\n")
    message("=".repeat(80))
    message("STAGE 5: FUNCTIONAL ENRICHMENT ANALYSIS")
    message("=".repeat(80))

    enrichment_results <- perform_enrichment_analysis(
      de_results = de_results,
      expr = expr_processed,
      config = config
    )

    # 保存结果
    save_enrichment_results(enrichment_results, file.path(output_dir, "04_enrichment"))
  }

  # ==============================================================================
  # 阶段 6: 数据可视化
  # ==============================================================================

  message("\n")
  message("=".repeat(80))
  message("STAGE 6: VISUALIZATION")
  message("=".repeat(80))

  generate_all_plots(
    expr = expr_processed,
    metadata = metadata_processed,
    de_results = de_results,
    enrichment_results = enrichment_results,
    config = config,
    output_dir = file.path(output_dir, "05_figures")
  )

  # ==============================================================================
  # 阶段 7: 报告生成
  # ==============================================================================

  if (config$report$enable) {
    message("\n")
    message("=".repeat(80))
    message("STAGE 7: REPORT GENERATION")
    message("=".repeat(80))

    # 生成报告 (如果模板存在)
    if (file.exists(config$report$template)) {
      message("Generating analysis report...")
      tryCatch({
        generate_report(
          data_obj = data_obj,
          preprocessed = preprocessed,
          de_results = de_results,
          enrichment_results = enrichment_results,
          config = config,
          output_dir = file.path(output_dir, "06_reports")
        )
      }, error = function(e) {
        warning("Report generation failed: ", e$message)
      })
    } else {
      message("Report template not found, skipping report generation")
    }
  }

  # ==============================================================================
  # 结束
  # ==============================================================================

  # 保存会话信息
  if (config$reproducibility$save_session_info) {
    save_session_info(file.path(output_dir, "sessionInfo.txt"))
  }

  # 计算运行时间
  end_time <- Sys.time()
  elapsed_time <- difftime(end_time, start_time, units = "mins")

  # 关闭日志
  if (config$logging$enable) {
    cat(sprintf("\nPipeline completed at: %s\n", Sys.time()))
    cat(sprintf("Total runtime: %.2f minutes\n", as.numeric(elapsed_time)))
    sink()
  }

  cat("\n")
  cat("================================================================================\n")
  cat("  流水线分析完成!\n")
  cat(sprintf("  - 总运行时间: %.2f 分钟\n", as.numeric(elapsed_time)))
  cat(sprintf("  - 结果保存至: %s\n", output_dir))
  cat("================================================================================\n\n")

  # 返回结果对象
  results <- list(
    data = data_obj,
    preprocessed = preprocessed,
    differential = de_results,
    enrichment = enrichment_results,
    config = config,
    runtime = elapsed_time,
    output_dir = output_dir
  )

  return(invisible(results))
}

#' 简化的报告生成函数
#'
#' @param ... 分析结果
#' @param config 配置
#' @param output_dir 输出目录
generate_report <- function(..., config, output_dir) {

  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

  template_file <- config$report$template

  if (!file.exists(template_file)) {
    warning("Report template not found: ", template_file)
    return(NULL)
  }

  output_format <- config$report$format

  # 确定输出文件
  if (output_format == "html") {
    output_file <- file.path(output_dir, "analysis_report.html")
    output_format_rmd <- "html_document"
  } else if (output_format == "pdf") {
    output_file <- file.path(output_dir, "analysis_report.pdf")
    output_format_rmd <- "pdf_document"
  } else if (output_format == "both") {
    # 先生成HTML
    output_file <- file.path(output_dir, "analysis_report.html")
    output_format_rmd <- "html_document"
  }

  message(sprintf("Rendering report to: %s", output_file))

  # 渲染报告
  rmarkdown::render(
    input = template_file,
    output_format = output_format_rmd,
    output_file = basename(output_file),
    output_dir = output_dir,
    quiet = !config$logging$verbose
  )

  # 如果需要PDF，再生成一次
  if (output_format == "both") {
    output_file_pdf <- file.path(output_dir, "analysis_report.pdf")
    rmarkdown::render(
      input = template_file,
      output_format = "pdf_document",
      output_file = basename(output_file_pdf),
      output_dir = output_dir,
      quiet = !config$logging$verbose
    )
  }

  message("Report generated successfully")

  return(invisible(output_file))
}

# ==============================================================================
# 命令行接口
# ==============================================================================

#' 解析命令行参数
parse_command_line_args <- function() {
  args <- commandArgs(trailingOnly = TRUE)

  if (length(args) == 0) {
    return(NULL)
  }

  parsed_args <- list()

  for (arg in args) {
    if (grepl("^--", arg)) {
      parts <- strsplit(arg, "=")[[1]]
      key <- gsub("^--", "", parts[1])
      value <- if (length(parts) > 1) parts[2] else TRUE
      parsed_args[[key]] <- value
    }
  }

  return(parsed_args)
}

#' 打印使用帮助
print_usage <- function() {
  cat("\n")
  cat("用法:\n")
  cat("  Rscript pipeline/run_pipeline.R --input=<file> [options]\n\n")
  cat("必需参数:\n")
  cat("  --input=<file>          输入文件路径或GEO/TCGA ID\n\n")
  cat("可选参数:\n")
  cat("  --metadata=<file>       元数据文件路径\n")
  cat("  --config=<file>         配置文件路径 (默认: config/default_config.yaml)\n")
  cat("  --output=<dir>          输出目录 (默认: data_output)\n")
  cat("  --help                  显示此帮助信息\n\n")
  cat("示例:\n")
  cat("  # 分析本地文件\n")
  cat("  Rscript pipeline/run_pipeline.R --input=data/expr.csv --metadata=data/meta.csv\n\n")
  cat("  # 分析GEO数据\n")
  cat("  Rscript pipeline/run_pipeline.R --input=GSE78220\n\n")
  cat("  # 分析TCGA数据\n")
  cat("  Rscript pipeline/run_pipeline.R --input=TCGA-LIHC\n\n")
}

# ==============================================================================
# 主程序入口
# ==============================================================================

if (!interactive()) {
  args <- parse_command_line_args()

  if (is.null(args) || !is.null(args$help)) {
    print_usage()
    quit(save = "no", status = 0)
  }

  if (is.null(args$input)) {
    cat("错误: 缺少必需参数 --input\n")
    print_usage()
    quit(save = "no", status = 1)
  }

  # 执行分析
  result <- run_auto_analysis(
    input_file = args$input,
    metadata_file = args$metadata,
    config_file = ifelse(is.null(args$config), "config/default_config.yaml", args$config),
    output_base = args$output
  )

  quit(save = "no", status = 0)
}

# ==============================================================================
# 辅助函数
# ==============================================================================

#' 重复字符串
#'
#' @param x 字符串
#' @param times 重复次数
#' @return 重复后的字符串
rep.char <- function(x, times) {
  paste(rep(x, times), collapse = "")
}

# 为字符串添加repeat方法
if (!exists("repeat", where = asNamespace("base"))) {
  repeat <- function(x, times) rep.char(x, times)
}
