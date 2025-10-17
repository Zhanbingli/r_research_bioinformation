# 高级分析模块说明

除了基础的差异分析和富集分析,流水线还包含以下高级分析模块:

## 📊 新增分析模块概览

| 模块 | 文件 | 主要功能 | 应用场景 |
|------|------|----------|----------|
| **生存分析** | `R/06_survival_analysis.R` | KM曲线、Cox回归、最佳截断值 | 癌症预后研究 |
| **WGCNA** | `R/07_wgcna_analysis.R` | 共表达网络、模块识别、Hub基因 | 基因功能模块发现 |
| **免疫浸润** | `R/08_immune_infiltration.R` | ESTIMATE、ssGSEA、免疫评分 | 肿瘤微环境研究 |
| **机器学习** | `R/09_machine_learning.R` | 特征选择、分类预测、生物标志物 | 疾病诊断预测 |

---

## 1. 生存分析模块 (Survival Analysis)

### 功能特点

- **Kaplan-Meier生存曲线**: 可视化不同组间生存差异
- **Cox回归分析**: 单因素和多因素风险评估
- **最佳截断值**: 自动寻找基因表达的最优分组阈值
- **批量分析**: 对多个基因快速进行生存分析

### 使用示例

```r
# 加载模块
source("R/06_survival_analysis.R")

# 准备临床数据(需包含生存时间和状态)
# clinical 数据框应包含:
# - OS.time: 总生存时间
# - OS: 生存状态 (0=存活, 1=死亡)

# 选择要分析的基因(如差异基因)
sig_genes <- c("TP53", "KRAS", "EGFR")

# 运行生存分析
survival_results <- perform_survival_analysis(
  expr = expr,
  clinical = clinical,
  genes = sig_genes,
  config = config
)

# 查看结果
head(survival_results$results)

# 绘制单个基因的KM曲线
plot_km_curve(
  survival_results$detailed_results[["TP53"]],
  gene_name = "TP53",
  output_file = "KM_TP53.png"
)

# 保存结果
save_survival_results(survival_results, top_n = 20)
```

### 配置参数

在 `config/default_config.yaml` 中启用:

```yaml
advanced_analysis:
  survival_analysis:
    enable: true
    time_column: "OS.time"      # 生存时间列名
    event_column: "OS"          # 生存状态列名
    method: "auto_cutoff"       # median, quartile, auto_cutoff
```

### 输出结果

- `survival_analysis_summary.csv`: 所有基因的生存分析结果
- `km_curves/`: KM曲线图(PNG格式)
- P值、HR(风险比)、95%置信区间

---

## 2. WGCNA共表达网络分析

### 功能特点

- **网络构建**: 基于基因表达相关性构建共表达网络
- **模块识别**: 自动识别功能相关的基因模块
- **模块-性状关联**: 分析模块与临床特征的关系
- **Hub基因识别**: 找出网络中的关键调控基因

### 使用示例

```r
# 加载模块
source("R/07_wgcna_analysis.R")

# 运行WGCNA
wgcna_results <- perform_wgcna_analysis(
  expr = expr,
  metadata = metadata,
  config = config
)

# 查看模块
table(wgcna_results$module_colors)

# 查看hub基因
head(wgcna_results$hub_genes, 20)

# 提取某个模块的基因
blue_module_genes <- colnames(wgcna_results$datExpr)[
  wgcna_results$module_colors == "blue"
]

# 保存结果和图表
save_wgcna_results(wgcna_results)
```

### 配置参数

```yaml
advanced_analysis:
  wgcna:
    enable: true
    soft_power: "auto"          # 软阈值(auto自动选择)
    min_module_size: 30         # 最小模块大小
```

### 输出结果

- `gene_module_assignment.csv`: 基因-模块对应关系
- `hub_genes.csv`: Hub基因列表
- `module_trait_correlation.csv`: 模块与性状相关性
- `figures/`: 树状图、热图等可视化

### 应用场景

- 发现共调控的基因模块
- 识别核心调控基因
- 关联模块与表型特征
- 生物学功能分组

---

## 3. 免疫浸润分析

### 功能特点

- **ESTIMATE评分**: 免疫评分、基质评分、肿瘤纯度
- **ssGSEA**: 基于标记基因的免疫细胞富集评分
- **免疫检查点**: PD-1, PD-L1, CTLA-4等表达分析
- **多种免疫细胞**: CD8+ T细胞、CD4+ T细胞、B细胞、NK细胞等

### 使用示例

```r
# 加载模块
source("R/08_immune_infiltration.R")

# 运行免疫浸润分析
immune_results <- perform_immune_infiltration_analysis(
  expr = expr,
  metadata = metadata,
  config = config
)

# 查看ESTIMATE评分
head(immune_results$ESTIMATE)

# 查看免疫细胞评分
head(immune_results$ssGSEA_immune)

# 分析免疫检查点基因
checkpoint_expr <- analyze_immune_checkpoint_genes(expr)

# 可视化
plot_immune_results(immune_results, metadata)

# 保存结果
save_immune_results(immune_results)
```

### 配置参数

```yaml
advanced_analysis:
  immune_infiltration:
    enable: true
    methods: ["ESTIMATE", "ssGSEA"]  # 可选: xCell, CIBERSORT
```

### 输出结果

- `ESTIMATE_scores.csv`: 免疫评分、基质评分、肿瘤纯度
- `ssGSEA_immune_scores.csv`: 各类免疫细胞富集评分
- `figures/`: 箱线图、热图

### 应用场景

- 肿瘤微环境评估
- 免疫治疗响应预测
- 免疫细胞浸润比较
- 免疫检查点表达分析

---

## 4. 机器学习分析

### 功能特点

- **多种算法**: 随机森林、SVM、逻辑回归
- **特征选择**: 方差过滤、t检验、RF重要性
- **模型评估**: 准确率、精确率、召回率、F1、AUC
- **生物标志物筛选**: 识别最具诊断价值的基因

### 使用示例

```r
# 加载模块
source("R/09_machine_learning.R")

# 运行机器学习分析
ml_results <- perform_ml_analysis(
  expr = expr,
  metadata = metadata,
  target_column = "type",  # 分类标签列
  config = config
)

# 查看模型比较
print(ml_results$model_comparison)

# 查看特征重要性
head(ml_results$feature_importance, 20)

# 查看top生物标志物
biomarkers <- head(ml_results$feature_importance$feature, 10)
print(biomarkers)

# 保存结果
save_ml_results(ml_results)
```

### 输出结果

- `model_comparison.csv`: 各模型性能比较
- `feature_importance.csv`: 特征重要性排序
- `selected_features.csv`: 筛选的特征列表
- `roc_curves.png`: ROC曲线
- `feature_importance_top20.png`: 重要特征条形图

### 应用场景

- 疾病分类预测
- 生物标志物发现
- 预后模型构建
- 治疗响应预测

---

## 📋 综合分析流程示例

以下是一个完整的高级分析流程示例:

```r
# ============================================
# TCGA癌症数据综合分析流程
# ============================================

# 1. 环境初始化
source("R/00_setup.R")
setup_environment()

# 2. 加载所有模块
source("pipeline/run_pipeline.R")
source("R/06_survival_analysis.R")
source("R/07_wgcna_analysis.R")
source("R/08_immune_infiltration.R")
source("R/09_machine_learning.R")

# 3. 加载配置(启用所有高级分析)
config <- yaml::read_yaml("config/example_tcga_config.yaml")
config$advanced_analysis$survival_analysis$enable <- TRUE
config$advanced_analysis$wgcna$enable <- TRUE
config$advanced_analysis$immune_infiltration$enable <- TRUE

# 4. 基础分析(差异分析+富集分析)
basic_results <- run_auto_analysis(
  input_file = "data_clean/tcga_lihc_ltpm.rds",
  config_file = "config/example_tcga_config.yaml"
)

expr <- basic_results$preprocessed$expression
metadata <- basic_results$preprocessed$metadata
de_results <- basic_results$differential

# 5. 提取显著差异基因用于后续分析
sig_genes <- de_results$Tumor_vs_Normal$results %>%
  filter(significant == TRUE) %>%
  pull(gene)

message(sprintf("Found %d significant genes", length(sig_genes)))

# 6. 生存分析(使用top差异基因)
survival_results <- perform_survival_analysis(
  expr = expr,
  clinical = clinical_data,  # 需要包含OS.time和OS列
  genes = head(sig_genes, 100),  # 分析top 100基因
  config = config
)

save_survival_results(survival_results, top_n = 20)

# 7. WGCNA共表达网络
wgcna_results <- perform_wgcna_analysis(
  expr = expr,
  metadata = metadata,
  config = config
)

save_wgcna_results(wgcna_results)

# 8. 免疫浸润分析
immune_results <- perform_immune_infiltration_analysis(
  expr = expr,
  metadata = metadata,
  config = config
)

plot_immune_results(immune_results, metadata)
save_immune_results(immune_results)

# 9. 机器学习预测模型
ml_results <- perform_ml_analysis(
  expr = expr,
  metadata = metadata,
  target_column = "type"
)

save_ml_results(ml_results)

# 10. 整合分析 - 找出同时满足多个条件的关键基因

# 差异显著 + 生存相关 + ML重要特征
key_genes <- Reduce(intersect, list(
  sig_genes,
  survival_results$results %>% filter(p_value < 0.05) %>% pull(gene),
  head(ml_results$feature_importance$feature, 50)
))

message(sprintf("\nIdentified %d key genes across multiple analyses:", length(key_genes)))
print(key_genes)

# 保存关键基因列表
write.csv(
  data.frame(gene = key_genes),
  "data_output/key_genes_integrated.csv",
  row.names = FALSE
)

message("\n=== Comprehensive analysis completed! ===\n")
```

---

## 🔬 分析模块选择建议

### 癌症研究

✅ 必选:
- 差异分析
- 富集分析
- 生存分析
- 免疫浸润

⭐ 可选:
- WGCNA(机制研究)
- 机器学习(诊断模型)

### 疾病分类/诊断

✅ 必选:
- 差异分析
- 机器学习

⭐ 可选:
- 富集分析
- WGCNA

### 药物响应研究

✅ 必选:
- 差异分析
- 富集分析
- 免疫浸润(免疫治疗)

⭐ 可选:
- 生存分析
- 机器学习

### 基础机制研究

✅ 必选:
- 差异分析
- 富集分析
- WGCNA

⭐ 可选:
- 其他模块根据需求

---

## 💡 使用建议

1. **循序渐进**: 先运行基础分析,再根据结果决定高级分析
2. **计算资源**: WGCNA和机器学习较耗时,建议在高性能计算机上运行
3. **样本量**:
   - 生存分析: 建议 ≥50 样本
   - WGCNA: 建议 ≥30 样本
   - 机器学习: 建议 ≥100 样本
4. **质量控制**: 运行高级分析前确保数据质量良好
5. **结果整合**: 多种分析结果的交集往往更可靠

---

## 📚 参考文献

- **WGCNA**: Langfelder & Horvath (2008) BMC Bioinformatics
- **ESTIMATE**: Yoshihara et al. (2013) Nature Communications
- **CIBERSORT**: Newman et al. (2015) Nature Methods
- **随机森林**: Breiman (2001) Machine Learning

---

更新时间: 2025-10-17
