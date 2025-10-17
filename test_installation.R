#!/usr/bin/env Rscript
# ==============================================================================
# 安装测试脚本
# 功能: 检查环境配置是否正确,所有依赖包是否已安装
# ==============================================================================

cat("\n")
cat("================================================================================\n")
cat("  生物信息学流水线 - 安装检查\n")
cat("================================================================================\n\n")

# 检查R版本
cat("1. 检查R版本...\n")
r_version <- R.version.string
cat("   ", r_version, "\n")

if (as.numeric(R.version$major) < 4) {
  warning("   ⚠️  建议使用 R >= 4.0.0")
} else {
  cat("   ✓ R版本满足要求\n")
}

# 必需的CRAN包
cran_packages <- c(
  "data.table", "dplyr", "tidyr", "ggplot2", "yaml",
  "readr", "stringr", "pheatmap", "ggrepel", "uwot",
  "Rtsne", "rmarkdown", "knitr"
)

# 必需的Bioconductor包
bioc_packages <- c(
  "limma", "clusterProfiler", "org.Hs.eg.db",
  "enrichplot", "fgsea", "msigdbr", "GEOquery"
)

# 检查CRAN包
cat("\n2. 检查CRAN包...\n")
missing_cran <- c()
for (pkg in cran_packages) {
  if (requireNamespace(pkg, quietly = TRUE)) {
    cat(sprintf("   ✓ %s\n", pkg))
  } else {
    cat(sprintf("   ✗ %s (未安装)\n", pkg))
    missing_cran <- c(missing_cran, pkg)
  }
}

# 检查Bioconductor包
cat("\n3. 检查Bioconductor包...\n")
missing_bioc <- c()
for (pkg in bioc_packages) {
  if (requireNamespace(pkg, quietly = TRUE)) {
    cat(sprintf("   ✓ %s\n", pkg))
  } else {
    cat(sprintf("   ✗ %s (未安装)\n", pkg))
    missing_bioc <- c(missing_bioc, pkg)
  }
}

# 检查配置文件
cat("\n4. 检查配置文件...\n")
config_files <- c(
  "config/default_config.yaml",
  "config/example_tcga_config.yaml",
  "config/example_geo_config.yaml"
)

for (cf in config_files) {
  if (file.exists(cf)) {
    cat(sprintf("   ✓ %s\n", cf))
  } else {
    cat(sprintf("   ✗ %s (未找到)\n", cf))
  }
}

# 检查核心脚本
cat("\n5. 检查核心脚本...\n")
core_scripts <- c(
  "R/00_setup.R",
  "R/01_data_loader.R",
  "R/02_preprocessing.R",
  "R/03_differential_analysis.R",
  "R/04_enrichment_analysis.R",
  "R/05_visualization.R",
  "pipeline/run_pipeline.R"
)

all_scripts_exist <- TRUE
for (script in core_scripts) {
  if (file.exists(script)) {
    cat(sprintf("   ✓ %s\n", script))
  } else {
    cat(sprintf("   ✗ %s (未找到)\n", script))
    all_scripts_exist <- FALSE
  }
}

# 检查目录结构
cat("\n6. 检查目录结构...\n")
required_dirs <- c(
  "config", "R", "pipeline", "data_input", "data_output"
)

for (dir in required_dirs) {
  if (dir.exists(dir)) {
    cat(sprintf("   ✓ %s/\n", dir))
  } else {
    cat(sprintf("   ✗ %s/ (未找到)\n", dir))
  }
}

# 汇总结果
cat("\n")
cat("================================================================================\n")
cat("  检查结果汇总\n")
cat("================================================================================\n\n")

total_missing <- length(missing_cran) + length(missing_bioc)

if (total_missing == 0 && all_scripts_exist) {
  cat("✅ 所有检查通过! 环境配置完成,可以开始分析。\n\n")
  cat("下一步:\n")
  cat("  1. 查看快速开始指南: QUICKSTART.md\n")
  cat("  2. 运行示例分析:\n")
  cat("     source('pipeline/run_pipeline.R')\n")
  cat("     result <- run_auto_analysis(\n")
  cat("       input_file = 'data_clean/tcga_lihc_ltpm.rds',\n")
  cat("       config_file = 'config/default_config.yaml'\n")
  cat("     )\n\n")

} else {
  cat("⚠️  发现一些问题需要修复:\n\n")

  if (length(missing_cran) > 0) {
    cat("缺少的CRAN包:\n")
    cat("   ", paste(missing_cran, collapse = ", "), "\n\n")
    cat("修复方法:\n")
    cat("   install.packages(c(", paste(paste0("'", missing_cran, "'"), collapse = ", "), "))\n\n")
  }

  if (length(missing_bioc) > 0) {
    cat("缺少的Bioconductor包:\n")
    cat("   ", paste(missing_bioc, collapse = ", "), "\n\n")
    cat("修复方法:\n")
    cat("   if (!requireNamespace('BiocManager', quietly = TRUE))\n")
    cat("       install.packages('BiocManager')\n")
    cat("   BiocManager::install(c(", paste(paste0("'", missing_bioc, "'"), collapse = ", "), "))\n\n")
  }

  if (!all_scripts_exist) {
    cat("一些核心脚本缺失。请确保从完整的项目仓库获取所有文件。\n\n")
  }

  cat("或者,运行自动修复:\n")
  cat("   source('R/00_setup.R')\n")
  cat("   setup_environment()\n\n")
}

cat("================================================================================\n\n")

# 返回检查状态
invisible(total_missing == 0 && all_scripts_exist)
