# ==============================================================================
# TCGA-LIHC数据分析示例
# 使用项目中已有的TCGA肝癌数据进行完整分析
# ==============================================================================

# 设置工作目录
setwd("/Users/lizhanbing12/research_pt")

cat("\n")
cat("################################################################################\n")
cat("#                                                                              #\n")
cat("#       TCGA-LIHC 肝癌数据分析示例                                              #\n")
cat("#                                                                              #\n")
cat("################################################################################\n\n")

# 步骤1: 环境初始化
cat("步骤 1/4: 环境初始化...\n")
source("R/00_setup.R")

# 如果是第一次运行,需要安装依赖包
# setup_environment()  # 取消注释以运行

# 步骤2: 加载流水线
cat("步骤 2/4: 加载流水线模块...\n")
source("pipeline/run_pipeline.R")

# 步骤3: 配置分析参数
cat("步骤 3/4: 配置分析参数...\n")

# 使用TCGA配置文件
config_file <- "config/example_tcga_config.yaml"

# 检查数据文件是否存在
input_file <- "data_clean/tcga_lihc_ltpm.rds"

if (!file.exists(input_file)) {
  stop("数据文件不存在: ", input_file, "\n请确保TCGA数据已下载到data_clean目录")
}

cat("  - 输入文件: ", input_file, "\n")
cat("  - 配置文件: ", config_file, "\n")
cat("  - 输出目录: data_output/TCGA_LIHC_example\n\n")

# 步骤4: 运行完整分析
cat("步骤 4/4: 开始分析 (这可能需要5-15分钟)...\n\n")

# 记录开始时间
start_time <- Sys.time()

# 执行分析
result <- run_auto_analysis(
  input_file = input_file,
  metadata_file = NULL,  # TCGA数据会自动从样本名解析
  config_file = config_file,
  output_base = "data_output/TCGA_LIHC_example"
)

# 计算运行时间
end_time <- Sys.time()
elapsed <- difftime(end_time, start_time, units = "mins")

# 分析完成
cat("\n")
cat("################################################################################\n")
cat("#                                                                              #\n")
cat("#       分析完成! 🎉                                                           #\n")
cat("#                                                                              #\n")
cat("################################################################################\n\n")

cat(sprintf("总运行时间: %.2f 分钟\n\n", as.numeric(elapsed)))

# 结果概览
cat("结果概览:\n")
cat("================================================================================\n\n")

if (!is.null(result$differential)) {
  for (comp_name in names(result$differential)) {
    de_res <- result$differential[[comp_name]]
    cat(sprintf("差异分析 - %s:\n", comp_name))
    cat(sprintf("  - 总基因数: %d\n", de_res$n_total))
    cat(sprintf("  - 显著差异基因: %d (%.1f%%)\n",
                de_res$n_significant,
                100 * de_res$n_significant / de_res$n_total))
    cat(sprintf("    上调: %d\n", de_res$n_upregulated))
    cat(sprintf("    下调: %d\n", de_res$n_downregulated))
    cat("\n")
  }
}

cat("输出文件位置:\n")
cat("  - 预处理数据: data_output/TCGA_LIHC_example/02_preprocessed/\n")
cat("  - 差异基因: data_output/TCGA_LIHC_example/03_differential/\n")
cat("  - 富集结果: data_output/TCGA_LIHC_example/04_enrichment/\n")
cat("  - 图表: data_output/TCGA_LIHC_example/05_figures/\n")
cat("  - 日志: data_output/TCGA_LIHC_example/logs/pipeline.log\n\n")

# 快速查看结果
cat("快速查看top 10显著差异基因:\n")
cat("================================================================================\n")

if (!is.null(result$differential$Tumor_vs_Normal)) {
  top_genes <- head(result$differential$Tumor_vs_Normal$results, 10)
  print(top_genes[, c("gene", "logFC", "P.Value", "adj.P.Val", "regulation")])
}

cat("\n\n")

cat("下一步:\n")
cat("  1. 查看图表: data_output/TCGA_LIHC_example/05_figures/\n")
cat("  2. 读取结果数据:\n")
cat("     sig_genes <- read.csv('data_output/TCGA_LIHC_example/03_differential/Tumor_vs_Normal_significant_genes.csv')\n")
cat("     go_results <- read.csv('data_output/TCGA_LIHC_example/04_enrichment/Tumor_vs_Normal/ORA/GO_BP_enrichment.csv')\n\n")

cat("如需调整参数,编辑配置文件后重新运行:\n")
cat("  vim config/example_tcga_config.yaml\n")
cat("  source('examples/run_tcga_lihc_example.R')\n\n")

# 保存结果对象
saveRDS(result, "data_output/TCGA_LIHC_example/analysis_result.rds")
cat("完整结果对象已保存至: data_output/TCGA_LIHC_example/analysis_result.rds\n\n")

cat("分析完成! 🎉\n\n")
