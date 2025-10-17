# 生物信息学自动化分析流水线

一个功能强大、高度自动化的R语言生物信息学数据分析流水线，支持TCGA、GEO和代谢组学数据的标准化分析。

## ✨ 主要特性

- 🚀 **一键式分析**: 自动完成从数据加载到报告生成的完整流程
- 🔧 **高度可配置**: 通过YAML配置文件灵活控制所有参数
- 📊 **多数据源支持**: TCGA、GEO、本地文件、代谢组学数据
- 🧬 **全面分析**: PCA、差异分析、GO/KEGG富集、GSEA、可视化
- 📈 **专业可视化**: 自动生成publication-ready图表
- 📝 **自动报告**: 生成HTML/PDF格式的分析报告
- 🔄 **可重现性**: 完整记录分析参数和软件版本

## 📁 项目结构

```
research_pt/
├── config/
│   └── default_config.yaml      # 默认配置文件
├── R/
│   ├── 00_setup.R               # 环境设置
│   ├── 01_data_loader.R         # 数据加载
│   ├── 02_preprocessing.R       # 数据预处理
│   ├── 03_differential_analysis.R  # 差异分析
│   ├── 04_enrichment_analysis.R    # 功能富集
│   └── 05_visualization.R       # 可视化
├── pipeline/
│   └── run_pipeline.R           # 主流水线脚本
├── data_input/                  # 输入数据目录
└── data_output/                 # 输出结果目录
```

## 🚀 快速开始

### 1. 环境准备

首先确保已安装R (>= 4.0.0)，然后在RStudio或R控制台中运行:

```r
# 设置工作目录到项目根目录
setwd("/path/to/research_pt")

# 初始化环境(会自动安装所需的包)
source("R/00_setup.R")
setup_environment()
```

### 2. 使用方式

#### 方式 A: 在RStudio中运行(推荐)

```r
# 加载主脚本
source("pipeline/run_pipeline.R")

# 运行分析
result <- run_auto_analysis(
  input_file = "data_input/your_expression_data.csv",
  metadata_file = "data_input/your_metadata.csv",
  config_file = "config/default_config.yaml",
  output_base = "data_output/my_analysis"
)
```

#### 方式 B: 命令行运行

```bash
# 分析本地文件
Rscript pipeline/run_pipeline.R \
  --input=data_input/expression.csv \
  --metadata=data_input/metadata.csv \
  --output=data_output/my_analysis

# 分析GEO数据
Rscript pipeline/run_pipeline.R \
  --input=GSE78220 \
  --output=data_output/GSE78220_analysis

# 分析TCGA数据
Rscript pipeline/run_pipeline.R \
  --input=TCGA-LIHC \
  --output=data_output/TCGA_LIHC_analysis
```

## 📖 使用示例

### 示例1: 分析TCGA肝癌数据

```r
source("pipeline/run_pipeline.R")

# TCGA-LIHC数据分析
result <- run_auto_analysis(
  input_file = "TCGA-LIHC",
  config_file = "config/default_config.yaml",
  output_base = "data_output/TCGA_LIHC"
)
```

### 示例2: 分析GEO数据集

```r
# GEO数据分析
result <- run_auto_analysis(
  input_file = "GSE114564",
  config_file = "config/default_config.yaml",
  output_base = "data_output/GSE114564"
)
```

### 示例3: 分析本地数据

```r
# 本地数据分析
result <- run_auto_analysis(
  input_file = "data_clean/tcga_lihc_ltpm.rds",
  metadata_file = "data_clean/clinical_cleaned.rds",
  config_file = "config/default_config.yaml",
  output_base = "data_output/local_analysis"
)
```

## ⚙️ 配置文件说明

配置文件 [config/default_config.yaml](config/default_config.yaml) 包含所有可调参数:

### 关键配置项

```yaml
# 数据源设置
data:
  source: "auto"  # auto, tcga, geo, local
  gene_id_type: "SYMBOL"

# 预处理
preprocessing:
  log_transform: "auto"
  filter_low_variance: true
  variance_quantile: 0.2

# 差异分析
differential_analysis:
  enable: true
  method: "limma"  # limma, DESeq2, edgeR
  p_value_cutoff: 0.05
  logfc_cutoff: 1.0

# 富集分析
enrichment:
  enable: true
  databases: ["GO_BP", "KEGG", "Hallmark"]
  organism: "hsa"

# 可视化
visualization:
  plot_pca: true
  plot_volcano: true
  plot_heatmap: true
  heatmap_top_genes: 50
```

## 📊 输出结果

分析完成后，结果将保存在指定的输出目录中:

```
data_output/my_analysis/
├── 01_loaded/                 # 加载的原始数据
├── 02_preprocessed/           # 预处理后的数据
│   ├── preprocessed_expression.csv
│   └── preprocessed_metadata.csv
├── 03_differential/           # 差异分析结果
│   ├── Tumor_vs_Normal_significant_genes.csv
│   └── Tumor_vs_Normal_full_results.csv
├── 04_enrichment/             # 富集分析结果
│   └── Tumor_vs_Normal/
│       ├── ORA/
│       │   ├── GO_BP_enrichment.csv
│       │   └── KEGG_enrichment.csv
│       └── GSEA/
│           └── Hallmark_GSEA.csv
├── 05_figures/                # 所有图表
│   ├── PCA_PC1_PC2.png
│   ├── volcano.png
│   ├── heatmap_top50.png
│   └── ...
├── 06_reports/                # 分析报告
│   └── analysis_report.html
├── logs/
│   └── pipeline.log
└── sessionInfo.txt            # 会话信息
```

## 🔬 支持的分析类型

### 1. 探索性数据分析
- PCA降维分析
- UMAP非线性降维
- 样本聚类分析
- 质量控制图

### 2. 差异表达分析
- **limma**: 适用于log-transformed数据(推荐用于TPM/FPKM)
- **DESeq2**: 适用于count数据
- **edgeR**: 适用于count数据
- **Wilcoxon**: 非参数检验

### 3. 功能富集分析
- **GO富集**: 生物学过程(BP)、分子功能(MF)、细胞组分(CC)
- **KEGG通路**: 代谢通路、信号通路
- **Hallmark基因集**: 标志性生物学过程
- **Reactome通路**
- **GSEA**: 基因集富集分析

### 4. 高级分析 🆕
- **生存分析**: Kaplan-Meier曲线、Cox回归、最佳截断值
- **WGCNA**: 共表达网络、模块识别、Hub基因发现
- **免疫浸润**: ESTIMATE评分、ssGSEA、免疫细胞定量
- **机器学习**: 随机森林、SVM、特征选择、生物标志物筛选

### 5. 可视化
- PCA图、UMAP图
- 火山图(Volcano Plot)
- 热图(Heatmap)
- MA图
- 富集分析气泡图、条形图
- 通路网络图
- KM生存曲线 🆕
- ROC曲线 🆕
- 免疫浸润热图 🆕

## 🛠️ 自定义配置

### 修改比较组

编辑 `config/default_config.yaml`:

```yaml
differential_analysis:
  comparisons:
    - name: "Treatment_vs_Control"
      group1: "Treatment"
      group2: "Control"
    - name: "Stage4_vs_Stage1"
      group1: "Stage4"
      group2: "Stage1"
```

### 调整富集数据库

```yaml
enrichment:
  databases:
    - "GO_BP"
    - "GO_MF"
    - "KEGG"
    - "Hallmark"
    - "Reactome"
```

### 自定义可视化参数

```yaml
visualization:
  heatmap_top_genes: 100  # 热图显示前100个基因
  figure_format: "both"    # 同时生成PNG和PDF
  figure_dpi: 300
```

## 📝 数据格式要求

### 表达矩阵格式

CSV或RDS文件，行为基因，列为样本:

```
Gene,Sample1,Sample2,Sample3,...
GAPDH,10.5,11.2,9.8,...
TP53,8.3,7.9,8.1,...
```

### 元数据格式

CSV文件，行为样本，必须包含分组列:

```
sample,type,age,gender
Sample1,Tumor,65,Male
Sample2,Normal,58,Female
Sample3,Tumor,72,Male
```

## 🐛 常见问题

### Q1: 包安装失败
```r
# 手动安装Bioconductor包
if (!requireNamespace("BiocManager", quietly = TRUE))
    install.packages("BiocManager")
BiocManager::install(c("limma", "clusterProfiler", "org.Hs.eg.db"))
```

### Q2: 基因ID类型不匹配
```yaml
# 在配置文件中指定基因ID类型
data:
  gene_id_type: "ENSEMBL"  # 或 "ENTREZID", "SYMBOL"
```

### Q3: 内存不足
```yaml
# 减少分析的基因数量
preprocessing:
  variance_quantile: 0.5  # 只保留方差前50%的基因
```

## 📚 依赖包列表

### CRAN包
- data.table, dplyr, tidyr, ggplot2
- pheatmap, ggrepel, uwot, yaml

### Bioconductor包
- limma, edgeR, DESeq2
- clusterProfiler, enrichplot, fgsea
- org.Hs.eg.db, GEOquery, TCGAbiolinks

## 🤝 贡献与支持

如有问题或建议，请联系项目维护者。

## 📄 许可证

MIT License

## 🎯 更新日志

### v1.0 (2025-10-17)
- ✅ 初始版本发布
- ✅ 支持TCGA、GEO、本地数据分析
- ✅ 完整的差异分析和富集分析
- ✅ 自动化可视化和报告生成
