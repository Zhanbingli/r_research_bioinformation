# ==============================================================
# 0·准备环境 —— 一次性加载常用包
# ==============================================================

suppressPackageStartupMessages({
  library(SummarizedExperiment)
  library(survival)
  library(survminer)
  library(dplyr)
  library(tibble)
  library(broom)
})

# ---------------------- 可选：开关警告 --------------------------
options(warn = 1)   # 改成 2 可以把 warning 当 error；0 关闭

# ==============================================================
# 1·读取数据 —— 确保维度标签在
# ==============================================================

# --- 1.1 SummarizedExperiment（含 FPKM 和元数据）-------------
se   <- readRDS("data_raw/tcga_lihc_fpkm.rds")
stopifnot(inherits(se, "SummarizedExperiment"))
ltpm <- readRDS("data_clean/tcga_lihc_ltpm.rds")
if (all(rownames(ltpm) == as.character(1:nrow(ltpm)))) {
  message("ltpm 行名丢失，已用 se$rownames 进行补回")
  rownames(ltpm) <- rownames(se)            # **关键一步**
}
head(ltpm)
# -------- 1·2  去掉 Ensembl 版本号（两边一致就好） --------
fix_id <- function(x) sub("\\.\\d+$", "", x)
rownames(se)   <- fix_id(rownames(se))
rownames(ltpm) <- fix_id(rownames(ltpm))

# -------- 1·3  对齐共有样本  --------
common_samples <- intersect(colnames(se), colnames(ltpm))   # 421
se   <- se[ , common_samples]
ltpm <- ltpm[ , common_samples]

# （可选）打印检查
message(sprintf("最终对象尺寸：%d genes × %d samples",
                nrow(ltpm), ncol(ltpm)))      # 应为 60660 × 421
stopifnot(identical(colnames(ltpm), colnames(se)))
stopifnot(identical(rownames(ltpm), rownames(se)))


# ==============================================================
# 2·整理元数据（meta）
# ==============================================================

meta_all <- as.data.frame(colData(se))
## 只留“Primary Tumor”
meta <- meta_all %>% filter(sample_type == "Primary Tumor")

## 提取患者 ID（TCGA 条形码前 12 位）
meta <- meta %>% mutate(patient_id = substr(barcode, 1, 12))

meta_tumor <- meta %>%
  arrange(patient_id) %>%               # 先排序，确保 reproducible
  distinct(patient_id, .keep_all = TRUE)

## 对应地过滤表达矩阵
ltpm_tumor <- ltpm[ , meta_tumor$barcode]

## 去掉 Ensembl 版本号，避免匹配不到
fix_id <- function(x) sub("\\.\\d+$", "", x)
rownames(ltpm_tumor) <- fix_id(rownames(ltpm_tumor))
gene_id <- "ENSG00000260518"   # BMS1P8

stopifnot(gene_id %in% rownames(ltpm_tumor))
expr <- as.numeric(ltpm_tumor[gene_id, ])

df_expr <- data.frame(expr = expr)
ggplot(df_expr, aes(x = log2(expr + 1))) +
  geom_histogram(bins = 50) +
  labs(title = "BMS1P8 expression (log2 TPM+1)",
       x = "log2(TPM + 1)", y = "Samples")
## 匹配生存时间
time  <- ifelse(is.na(meta_tumor$days_to_death),
                meta_tumor$days_to_last_follow_up,
                meta_tumor$days_to_death)

event <- ifelse(meta_tumor$vital_status == "Dead", 1, 0)
surv  <- Surv(time, event)

## 检查缺失
sum(is.na(time))          # ideally 0
table(event)

colnames(meta_tumor) |> sort()
## 先把协变量简单整理
meta_tumor$age  <- meta_tumor$age_at_index
#meta_tumor$stage_simple <- gsub("[A-D]$", "", meta_tumor$pathologic_stage)

## 建模：expr 作为连续变量，先 z-score（scale）一把

cox_cont <- coxph(
  surv ~ scale(expr) + age,
  data = meta_tumor,
  na.action = na.exclude   # 避免 NA 行直接触发错误
)
summary(cox_cont)

library(survival)
ph <- cox.zph(cox_cont)
print(ph)            # 每一行 p > 0.05 则 PH 假设成立
# 画诊断图（可选）
library(survminer)
ggcoxzph(ph)         # 若出现警告忽略即可

library(survminer)

df_cut <- data.frame(time = time,
                     event = event,
                     expr = expr)

cp <- surv_cutpoint(df_cut,
                    time = "time", event = "event",
                    variables = "expr", minprop = 0.25)  # 每组 ≥25%
plot(cp)                     # 看 cutpoint 位置
df_cat <- surv_categorize(cp)

meta_cut <- cbind(meta_tumor, group = df_cat$expr)
fit2 <- survfit(Surv(time, event) ~ group, data = meta_cut)
ggsurvplot(fit2, data = meta_cut, pval = TRUE, risk.table = TRUE)

## 取 cut-off 后再跑 Cox（二分类）
cox_cat <- coxph(Surv(time, event) ~ group + age, data = meta_cut)
summary(cox_cat)
install.packages("survivalROC")   # 无需编译器
library(survivalROC)

roc1 <- with(df_cut, survivalROC(Stime  = time,
                    status = event,
                    marker = expr,
                    predict.time = 365,      # 1 year
                    method = "NNE", span = 0.25))          # 也可用 KM / Censors

print(roc1$AUC)    # AUC 数值
plot(roc1$FP, roc1$TP, type = "l",
     xlab = "False positive rate", ylab = "True positive rate",
     main = sprintf("1-year AUC = %.2f", roc1$AUC))
abline(0, 1, lty = 2)

library(timeROC)
install.packages("timeROC")

roc <- timeROC(T = time, delta = event,
               marker = expr,
               cause = 1,              # 1 = event happened
               times = c(365, 730, 1095))  # 1,2,3 年
plot(roc, time = 365)          # AUC @1y




# ==============================================================
# 5·Kaplan-Meier 曲线
# ==============================================================

fit <- survfit(surv ~ BMS1P8_group, data = meta)

p <- ggsurvplot(
  fit, data = meta,
  pval        = TRUE,
  risk.table  = TRUE,
  palette     = c("#3366CC", "#CC3333"),
  title       = "TCGA-LIHC | BMS1P8 expression"
)

dir.create("figures", showWarnings = FALSE)
ggsave("figures/km_BMS1P8_tcga.png", plot = p$plot,
       width = 5, height = 5, dpi = 300)

# ==============================================================
# 6·Cox 多变量回归
# ==============================================================

# —— 可根据情况简化 / 标准化病理分期 --------------------------
# 例如把 stage IA/IB/IIA/… 合并成 I, II, III, IV
meta$stage_simple <- gsub("[A-D]$", "", meta$pathologic_stage)

# 年龄字段有时叫 age_at_index / diagnosis_age / patient_age
meta$age <- meta$age_at_index

model_vars <- c("BMS1P8_group", "age", "stage_simple")
cox_formula <- as.formula(paste("surv ~", paste(model_vars, collapse = " + ")))

cox <- coxph(cox_formula, data = meta)
summary(cox)

dir.create("results", showWarnings = FALSE)
write.csv(broom::tidy(cox), "results/cox_BMS1P8_tcga.csv", row.names = FALSE)

# ==============================================================
# 7·可选：诊断检验 & 图形
# ==============================================================

# proportional hazards 检验
ph_test <- cox.zph(cox)
print(ph_test)

# 绘图
ggcoxzph(ph_test)

# ==============================================================
message(">>> Pipeline finished without critical errors.")
