# 快速开始指南

本指南将帮助你在5分钟内完成第一次分析。

## 📋 前提条件

1. 已安装 R (>= 4.0.0)
2. 已安装 RStudio (推荐)
3. 网络连接(用于下载依赖包)

## 🚀 三步开始

### 第一步: 初始化环境

打开RStudio，设置工作目录并初始化环境:

```r
# 设置工作目录
setwd("/Users/lizhanbing12/research_pt")

# 加载环境设置脚本
source("R/00_setup.R")

# 自动安装和配置所有依赖包(首次运行需要10-20分钟)
setup_environment()
```

**等待提示**: 首次运行会自动安装约30个R包，请耐心等待。安装完成后会显示:
```
================================================================================
  Environment setup completed successfully!
  R version: ...
================================================================================
```

### 第二步: 准备数据

#### 选项A: 使用现有TCGA数据

如果你的项目中已有TCGA数据:

```r
# 检查现有数据
list.files("data_clean")

# 应该看到类似:
# [1] "tcga_lihc_ltpm.rds"
# [2] "clinical_cleaned.rds"
```

#### 选项B: 下载GEO数据(自动)

```r
# 流水线会自动下载,你只需提供GEO ID
# 示例: GSE114564
```

#### 选项C: 使用自己的数据

将数据放入 `data_input/` 目录:

```bash
data_input/
├── my_expression.csv    # 表达矩阵
└── my_metadata.csv      # 样本信息
```

### 第三步: 运行分析

#### 示例1: 分析TCGA-LIHC数据(本地已有)

```r
# 加载流水线
source("pipeline/run_pipeline.R")

# 运行分析
result <- run_auto_analysis(
  input_file = "data_clean/tcga_lihc_ltpm.rds",
  metadata_file = NULL,  # 会自动从样本名解析
  config_file = "config/default_config.yaml",
  output_base = "data_output/LIHC_analysis"
)
```

#### 示例2: 下载并分析GEO数据

```r
# 自动下载GEO数据并分析
result <- run_auto_analysis(
  input_file = "GSE114564",
  config_file = "config/default_config.yaml",
  output_base = "data_output/GSE114564_analysis"
)
```

#### 示例3: 分析自己的数据

```r
result <- run_auto_analysis(
  input_file = "data_input/my_expression.csv",
  metadata_file = "data_input/my_metadata.csv",
  config_file = "config/default_config.yaml",
  output_base = "data_output/my_analysis"
)
```

## 📊 查看结果

分析完成后,进入输出目录查看结果:

```r
# 在RStudio中打开结果目录
system("open data_output/LIHC_analysis")

# 或在文件浏览器中查看
```

### 关键结果文件

1. **差异基因列表**
   ```
   03_differential/Tumor_vs_Normal_significant_genes.csv
   ```

2. **富集分析结果**
   ```
   04_enrichment/Tumor_vs_Normal/ORA/GO_BP_enrichment.csv
   04_enrichment/Tumor_vs_Normal/ORA/KEGG_enrichment.csv
   ```

3. **可视化图表**
   ```
   05_figures/PCA_PC1_PC2.png
   05_figures/Tumor_vs_Normal/volcano.png
   05_figures/Tumor_vs_Normal/heatmap_top50.png
   ```

4. **分析报告(如果启用)**
   ```
   06_reports/analysis_report.html
   ```

## 🎨 查看可视化结果

### 在RStudio中直接查看图片

```r
# 查看PCA图
library(png)
library(grid)
img <- readPNG("data_output/LIHC_analysis/05_figures/PCA_PC1_PC2.png")
grid.raster(img)

# 查看火山图
img <- readPNG("data_output/LIHC_analysis/05_figures/Tumor_vs_Normal/volcano.png")
grid.raster(img)
```

### 读取结果数据

```r
# 读取显著差异基因
sig_genes <- read.csv("data_output/LIHC_analysis/03_differential/Tumor_vs_Normal_significant_genes.csv")

# 查看前10个基因
head(sig_genes, 10)

# 统计
table(sig_genes$regulation)

# 读取GO富集结果
go_results <- read.csv("data_output/LIHC_analysis/04_enrichment/Tumor_vs_Normal/ORA/GO_BP_enrichment.csv")

# 查看top通路
head(go_results[order(go_results$p.adjust), ], 10)
```

## 🔧 自定义分析参数

### 创建自己的配置文件

```r
# 复制默认配置
file.copy("config/default_config.yaml", "config/my_config.yaml")
```

### 编辑配置文件

在RStudio中打开 `config/my_config.yaml`,修改关键参数:

```yaml
# 示例: 放宽差异分析阈值
differential_analysis:
  p_value_cutoff: 0.1      # 从0.05改为0.1
  logfc_cutoff: 0.5        # 从1.0改为0.5

# 示例: 增加热图显示的基因数
visualization:
  heatmap_top_genes: 100   # 从50改为100
```

### 使用自定义配置

```r
result <- run_auto_analysis(
  input_file = "data_clean/tcga_lihc_ltpm.rds",
  config_file = "config/my_config.yaml",  # 使用自定义配置
  output_base = "data_output/LIHC_custom"
)
```

## 📝 元数据文件格式

如果使用本地数据,元数据文件应该是这样的:

**metadata.csv 示例:**

```csv
sample,type,age,gender,stage
TCGA-DD-A1EH-01A,Tumor,65,Male,II
TCGA-DD-A1EI-01A,Tumor,58,Female,III
TCGA-DD-A1EH-11A,Normal,65,Male,NA
TCGA-DD-A1EI-11A,Normal,58,Female,NA
```

**重要**:
- 必须有一列表示分组(如 `type`)
- 行名是样本ID,需要与表达矩阵的列名一致
- 在配置文件中指定分组列名:

```yaml
data:
  sample_type_column: "type"  # 指定使用哪一列作为分组
```

## 🐛 常见错误及解决

### 错误1: 找不到包

```
Error: there is no package called 'xxx'
```

**解决**:
```r
# 重新运行环境设置
source("R/00_setup.R")
setup_environment()
```

### 错误2: 样本ID不匹配

```
Error: No common samples between expression and metadata
```

**解决**:
```r
# 检查表达矩阵的列名
expr <- readRDS("your_expression.rds")
head(colnames(expr))

# 检查元数据的行名
meta <- read.csv("your_metadata.csv", row.names = 1)
head(rownames(meta))

# 确保它们一致
```

### 错误3: 基因ID类型错误

```
Warning: Gene ID conversion failed
```

**解决**: 在配置文件中指定正确的基因ID类型
```yaml
data:
  gene_id_type: "ENSEMBL"  # 或 "SYMBOL" 或 "ENTREZID"
```

## 💡 进阶技巧

### 1. 只运行部分分析

修改配置文件:

```yaml
differential_analysis:
  enable: true    # 开启差异分析

enrichment:
  enable: false   # 关闭富集分析(节省时间)
```

### 2. 批量分析多个数据集

```r
# 创建一个分析函数
analyze_dataset <- function(geo_id) {
  run_auto_analysis(
    input_file = geo_id,
    output_base = paste0("data_output/", geo_id)
  )
}

# 批量分析
datasets <- c("GSE114564", "GSE78220", "GSE67501")
results <- lapply(datasets, analyze_dataset)
```

### 3. 使用已有的预处理数据

如果已经运行过一次,想用相同的预处理数据做不同的比较:

```r
# 加载已预处理的数据
expr <- readRDS("data_output/LIHC_analysis/02_preprocessed/preprocessed_expression.rds")
meta <- read.csv("data_output/LIHC_analysis/02_preprocessed/preprocessed_metadata.csv", row.names = 1)

# 只运行差异分析
source("R/03_differential_analysis.R")
de_results <- perform_differential_analysis(expr, meta, config)
```

## 🎓 下一步学习

1. 阅读完整的 [README.md](README.md)
2. 查看 [config/default_config.yaml](config/default_config.yaml) 了解所有参数
3. 查看各个模块的源代码了解实现细节:
   - [R/01_data_loader.R](R/01_data_loader.R) - 数据加载
   - [R/03_differential_analysis.R](R/03_differential_analysis.R) - 差异分析
   - [R/04_enrichment_analysis.R](R/04_enrichment_analysis.R) - 富集分析

## 📞 获取帮助

遇到问题? 检查:

1. 日志文件: `data_output/logs/pipeline.log`
2. 会话信息: `data_output/sessionInfo.txt`
3. 配置文件是否正确
4. R和包的版本是否满足要求

祝分析顺利! 🎉
