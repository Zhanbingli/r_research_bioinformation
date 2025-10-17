# 项目文件清单

本文档列出了自动化分析流水线的所有核心文件及其功能。

## 📂 目录结构

```
research_pt/
├── config/                          # 配置文件目录
│   ├── default_config.yaml          # 默认配置(包含所有参数)
│   ├── example_tcga_config.yaml     # TCGA数据分析配置示例
│   └── example_geo_config.yaml      # GEO数据分析配置示例
│
├── R/                               # R模块源代码
│   ├── 00_setup.R                   # 环境设置和包管理
│   ├── 01_data_loader.R             # 数据加载模块
│   ├── 02_preprocessing.R           # 数据预处理模块
│   ├── 03_differential_analysis.R   # 差异表达分析模块
│   ├── 04_enrichment_analysis.R     # 功能富集分析模块
│   └── 05_visualization.R           # 可视化模块
│
├── pipeline/                        # 流水线脚本
│   └── run_pipeline.R               # 主流水线脚本(整合所有模块)
│
├── examples/                        # 使用示例
│   └── run_tcga_lihc_example.R      # TCGA-LIHC完整分析示例
│
├── data_input/                      # 输入数据目录
│   ├── geo/                         # GEO数据存放位置
│   └── (用户自己的数据文件)
│
├── data_output/                     # 输出结果目录
│   └── (各个分析的输出结果)
│
├── scripts/                         # 原有脚本(保留)
│   ├── data_analysis.R
│   ├── clean_data.R
│   └── ...
│
├── README.md                        # 项目说明文档
├── QUICKSTART.md                    # 快速开始指南
├── PROJECT_FILES.md                 # 本文件 - 项目文件清单
└── test_installation.R              # 安装检查脚本
```

## 📋 核心文件说明

### 配置文件 (config/)

| 文件 | 说明 | 用途 |
|------|------|------|
| `default_config.yaml` | 默认配置文件 | 包含所有参数的完整配置,适用于大多数场景 |
| `example_tcga_config.yaml` | TCGA示例配置 | 专门为TCGA数据优化的配置 |
| `example_geo_config.yaml` | GEO示例配置 | 专门为GEO数据优化的配置 |

### R模块 (R/)

| 文件 | 主要函数 | 功能 |
|------|----------|------|
| `00_setup.R` | `setup_environment()` | 自动安装和加载所需R包,设置全局选项 |
| `01_data_loader.R` | `load_data()` | 加载TCGA/GEO/本地数据,自动格式化 |
| `02_preprocessing.R` | `preprocess_data()` | 数据清洗、转换、归一化、过滤 |
| `03_differential_analysis.R` | `perform_differential_analysis()` | limma/DESeq2/edgeR差异分析 |
| `04_enrichment_analysis.R` | `perform_enrichment_analysis()` | GO/KEGG/GSEA富集分析 |
| `05_visualization.R` | `generate_all_plots()` | 生成PCA、火山图、热图等 |

### 流水线脚本 (pipeline/)

| 文件 | 主要函数 | 功能 |
|------|----------|------|
| `run_pipeline.R` | `run_auto_analysis()` | 主流水线函数,整合所有分析步骤 |

### 示例和文档

| 文件 | 说明 |
|------|------|
| `README.md` | 完整的项目说明文档 |
| `QUICKSTART.md` | 5分钟快速开始指南 |
| `test_installation.R` | 检查环境配置是否正确 |
| `examples/run_tcga_lihc_example.R` | 完整的TCGA分析示例 |

## 🔧 各模块详细功能

### 00_setup.R - 环境设置模块

**核心函数:**
- `setup_environment(config)`: 初始化完整的分析环境
- `install_cran_packages(packages)`: 安装CRAN包
- `install_bioc_packages(packages)`: 安装Bioconductor包
- `check_environment()`: 检查环境是否准备就绪
- `save_session_info(file)`: 保存会话信息

**依赖包列表:**
- CRAN: data.table, dplyr, ggplot2, yaml, pheatmap, uwot等
- Bioconductor: limma, clusterProfiler, org.Hs.eg.db, GEOquery等

### 01_data_loader.R - 数据加载模块

**核心函数:**
- `load_data(input, source, metadata_file, config)`: 智能数据加载器
- `load_geo_data(geo_id)`: 从GEO下载数据
- `load_tcga_data(project)`: 从TCGA下载数据
- `load_local_file(file_path)`: 加载本地文件
- `standardize_data_format(data_obj)`: 标准化数据格式

**支持的数据源:**
- GEO数据集 (通过GEO ID如GSE114564)
- TCGA项目 (通过项目ID如TCGA-LIHC)
- 本地文件 (CSV, TSV, RDS, Excel)

### 02_preprocessing.R - 预处理模块

**核心函数:**
- `preprocess_data(expr, metadata, config)`: 主预处理函数
- `process_gene_ids(expr)`: 处理和转换基因ID
- `handle_missing_values(expr)`: 处理缺失值
- `apply_transformation(expr)`: 数据转换(log)
- `filter_low_expression(expr)`: 过滤低表达基因
- `filter_low_variance(expr)`: 过滤低变异基因
- `normalize_data(expr)`: 数据归一化
- `correct_batch_effect(expr, metadata)`: 批次效应校正

**处理流程:**
1. 基因ID处理(Ensembl → Symbol)
2. 缺失值处理
3. Log转换(自动检测)
4. 低表达基因过滤
5. 低变异基因过滤
6. 归一化(可选)
7. 批次效应校正(可选)

### 03_differential_analysis.R - 差异分析模块

**核心函数:**
- `perform_differential_analysis(expr, metadata, config)`: 主差异分析函数
- `run_limma_analysis(expr, groups)`: limma-trend分析
- `run_deseq2_analysis(expr, groups)`: DESeq2分析
- `run_edger_analysis(expr, groups)`: edgeR分析
- `run_wilcoxon_analysis(expr, groups)`: Wilcoxon检验

**支持的方法:**
- limma-trend: 适用于log转换的微阵列和RNA-seq数据
- DESeq2: 适用于RNA-seq count数据
- edgeR: 适用于RNA-seq count数据
- Wilcoxon: 非参数检验

**输出结果:**
- 完整差异分析结果表
- 显著差异基因列表
- Top N差异基因
- 统计摘要

### 04_enrichment_analysis.R - 富集分析模块

**核心函数:**
- `perform_enrichment_analysis(de_results, expr, config)`: 主富集分析函数
- `run_ora_enrichment(de_table)`: ORA富集分析
- `run_gsea_enrichment(de_table)`: GSEA富集分析
- `run_fgsea_hallmark(gene_list)`: Hallmark基因集GSEA

**支持的数据库:**
- GO: 生物学过程(BP)、分子功能(MF)、细胞组分(CC)
- KEGG: 代谢和信号通路
- Hallmark: MSigDB标志性基因集
- Reactome: Reactome通路数据库

**分析方法:**
- ORA (Over-Representation Analysis): 基于显著基因
- GSEA (Gene Set Enrichment Analysis): 基于全基因排序

### 05_visualization.R - 可视化模块

**核心函数:**
- `generate_all_plots(expr, metadata, de_results, enrichment_results, config, output_dir)`: 生成所有图表
- `plot_pca_analysis(expr, metadata)`: PCA图
- `plot_umap_analysis(expr, metadata)`: UMAP图
- `plot_volcano(de_table)`: 火山图
- `plot_de_heatmap(expr, de_table, metadata)`: 热图
- `plot_enrichment_results(ora_results)`: 富集分析图

**生成的图表:**
- **降维图**: PCA、UMAP、Scree plot
- **差异分析图**: 火山图、MA图、热图
- **富集分析图**: 气泡图、条形图、网络图

## 🎯 使用流程

### 标准分析流程

```r
# 1. 环境初始化
source("R/00_setup.R")
setup_environment()

# 2. 运行分析
source("pipeline/run_pipeline.R")
result <- run_auto_analysis(
  input_file = "your_data.csv",
  config_file = "config/default_config.yaml"
)

# 3. 查看结果
# 结果保存在 data_output/ 目录
```

### 模块化使用

也可以单独使用各个模块:

```r
# 只使用数据加载模块
source("R/01_data_loader.R")
data <- load_data("GSE114564", source = "geo")

# 只使用预处理模块
source("R/02_preprocessing.R")
preprocessed <- preprocess_data(data$expression, data$metadata, config)

# 只使用差异分析模块
source("R/03_differential_analysis.R")
de_results <- perform_differential_analysis(expr, metadata, config)
```

## 📊 输出文件结构

每次分析会生成以下目录结构:

```
data_output/[分析名称]/
├── 01_loaded/                       # 原始加载数据
│   ├── expression_matrix.rds
│   ├── metadata.csv
│   └── data_object.rds
│
├── 02_preprocessed/                 # 预处理数据
│   ├── preprocessed_expression.rds
│   ├── preprocessed_expression.csv
│   ├── preprocessed_metadata.csv
│   └── preprocessing_summary.txt
│
├── 03_differential/                 # 差异分析结果
│   ├── [Comparison]_full_results.csv
│   ├── [Comparison]_significant_genes.csv
│   ├── [Comparison]_top100_genes.csv
│   └── [Comparison]_summary.txt
│
├── 04_enrichment/                   # 富集分析结果
│   └── [Comparison]/
│       ├── ORA/
│       │   ├── GO_BP_enrichment.csv
│       │   ├── GO_MF_enrichment.csv
│       │   ├── KEGG_enrichment.csv
│       │   └── Reactome_enrichment.csv
│       └── GSEA/
│           ├── Hallmark_GSEA.csv
│           └── KEGG_GSEA.csv
│
├── 05_figures/                      # 图表
│   ├── PCA_PC1_PC2.png
│   ├── PCA_PC1_PC3.png
│   ├── PCA_scree.png
│   ├── UMAP.png
│   └── [Comparison]/
│       ├── volcano.png
│       ├── heatmap_top50.png
│       └── enrichment/
│           ├── ORA_GO_BP_dotplot.png
│           └── GSEA_Hallmark_dotplot.png
│
├── 06_reports/                      # 报告(如果启用)
│   └── analysis_report.html
│
├── logs/                            # 日志
│   └── pipeline.log
│
└── sessionInfo.txt                  # 会话信息
```

## 🔄 更新历史

### v1.0 (2025-10-17)
- ✅ 初始版本发布
- ✅ 支持TCGA、GEO、本地数据
- ✅ 完整的预处理流程
- ✅ limma/DESeq2/edgeR差异分析
- ✅ GO/KEGG/Hallmark富集分析
- ✅ 自动化可视化
- ✅ YAML配置系统
- ✅ 完整文档

## 📞 技术支持

如遇到问题,请检查:
1. `logs/pipeline.log` - 运行日志
2. `sessionInfo.txt` - 会话信息
3. 运行 `source("test_installation.R")` 检查环境配置

---

**项目维护**: Research Team
**最后更新**: 2025-10-17
