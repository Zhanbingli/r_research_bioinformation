# ==============================================================================
# 机器学习分析模块
# 功能: 特征选择、分类模型、生物标志物筛选、模型评估
# ==============================================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(caret)
  library(pROC)
})

#' 机器学习分析主函数
#'
#' @param expr 表达矩阵
#' @param metadata 元数据(必须包含分类标签)
#' @param target_column 目标变量列名
#' @param config 配置
#' @return 机器学习分析结果
perform_ml_analysis <- function(expr, metadata, target_column = "type", config = NULL) {

  cat("\n")
  cat("================================================================================\n")
  cat("  机器学习分析模块\n")
  cat("================================================================================\n\n")

  if (!target_column %in% colnames(metadata)) {
    stop("Target column '", target_column, "' not found in metadata")
  }

  # 对齐样本
  common_samples <- intersect(colnames(expr), rownames(metadata))
  expr_ml <- t(expr[, common_samples])  # 转置: 样本为行,基因为列
  labels <- metadata[common_samples, target_column]

  # 检查分类任务
  unique_labels <- unique(labels)
  n_classes <- length(unique_labels)

  message(sprintf("Classification task: %d classes", n_classes))
  message(sprintf("  Samples: %d, Features: %d", nrow(expr_ml), ncol(expr_ml)))

  # 1. 特征选择
  message("\n[1/5] Feature selection...")
  selected_features <- feature_selection(expr_ml, labels, method = "variance", top_n = 500)
  expr_ml_selected <- expr_ml[, selected_features, drop = FALSE]

  message(sprintf("  Selected %d features", ncol(expr_ml_selected)))

  # 2. 数据分割
  message("\n[2/5] Splitting data...")
  set.seed(123)
  train_idx <- createDataPartition(labels, p = 0.7, list = FALSE)

  X_train <- expr_ml_selected[train_idx, ]
  X_test <- expr_ml_selected[-train_idx, ]
  y_train <- labels[train_idx]
  y_test <- labels[-train_idx]

  message(sprintf("  Training set: %d samples", length(train_idx)))
  message(sprintf("  Test set: %d samples", nrow(expr_ml_selected) - length(train_idx)))

  # 3. 训练多个模型
  message("\n[3/5] Training models...")

  models <- list()

  # Random Forest
  message("  - Random Forest...")
  models$rf <- train_random_forest(X_train, y_train, X_test, y_test)

  # SVM
  message("  - SVM...")
  models$svm <- train_svm(X_train, y_train, X_test, y_test)

  # Logistic Regression (仅二分类)
  if (n_classes == 2) {
    message("  - Logistic Regression...")
    models$glm <- train_logistic_regression(X_train, y_train, X_test, y_test)
  }

  # 4. 模型评估
  message("\n[4/5] Evaluating models...")
  model_comparison <- compare_models(models, y_test)

  print(model_comparison)

  # 5. 特征重要性分析
  message("\n[5/5] Feature importance analysis...")
  feature_importance <- get_feature_importance(models$rf, selected_features)

  cat("\n")
  cat("================================================================================\n")
  cat("  机器学习分析完成\n")
  cat(sprintf("  - 最佳模型: %s (Accuracy: %.3f)\n",
              model_comparison$model[1], model_comparison$accuracy[1]))
  cat("================================================================================\n\n")

  return(list(
    models = models,
    selected_features = selected_features,
    feature_importance = feature_importance,
    model_comparison = model_comparison,
    test_predictions = lapply(models, function(m) m$predictions),
    test_labels = y_test
  ))
}

#' 特征选择
#'
#' @param X 特征矩阵
#' @param y 标签
#' @param method 方法
#' @param top_n top N特征
#' @return 选中的特征名
feature_selection <- function(X, y, method = "variance", top_n = 500) {

  if (method == "variance") {
    # 基于方差选择
    feature_var <- apply(X, 2, var, na.rm = TRUE)
    top_features <- names(sort(feature_var, decreasing = TRUE)[1:min(top_n, length(feature_var))])

  } else if (method == "ttest") {
    # 基于t检验
    if (length(unique(y)) != 2) {
      warning("t-test feature selection only works for binary classification")
      return(feature_selection(X, y, method = "variance", top_n = top_n))
    }

    pvals <- apply(X, 2, function(feature) {
      t.test(feature ~ y)$p.value
    })

    top_features <- names(sort(pvals)[1:min(top_n, length(pvals))])

  } else if (method == "rf") {
    # 基于随机森林重要性
    if (requireNamespace("randomForest", quietly = TRUE)) {
      rf_temp <- randomForest::randomForest(X, y, importance = TRUE, ntree = 100)
      importance_scores <- randomForest::importance(rf_temp)[, "MeanDecreaseGini"]
      top_features <- names(sort(importance_scores, decreasing = TRUE)[1:min(top_n, length(importance_scores))])
    } else {
      warning("randomForest package not available, using variance instead")
      return(feature_selection(X, y, method = "variance", top_n = top_n))
    }

  } else {
    top_features <- colnames(X)[1:min(top_n, ncol(X))]
  }

  return(top_features)
}

#' 训练随机森林模型
#'
#' @param X_train 训练特征
#' @param y_train 训练标签
#' @param X_test 测试特征
#' @param y_test 测试标签
#' @return 模型结果
train_random_forest <- function(X_train, y_train, X_test, y_test) {

  if (!requireNamespace("randomForest", quietly = TRUE)) {
    warning("Package 'randomForest' required")
    return(NULL)
  }

  library(randomForest)

  # 训练模型
  set.seed(123)
  model <- randomForest::randomForest(
    x = X_train,
    y = as.factor(y_train),
    ntree = 500,
    importance = TRUE
  )

  # 预测
  predictions <- predict(model, X_test, type = "class")
  prob_predictions <- predict(model, X_test, type = "prob")

  # 评估
  accuracy <- mean(predictions == y_test)
  conf_matrix <- table(Predicted = predictions, Actual = y_test)

  return(list(
    model = model,
    predictions = predictions,
    probabilities = prob_predictions,
    accuracy = accuracy,
    confusion_matrix = conf_matrix
  ))
}

#' 训练SVM模型
#'
#' @param X_train 训练特征
#' @param y_train 训练标签
#' @param X_test 测试特征
#' @param y_test 测试标签
#' @return 模型结果
train_svm <- function(X_train, y_train, X_test, y_test) {

  if (!requireNamespace("e1071", quietly = TRUE)) {
    warning("Package 'e1071' required for SVM")
    return(NULL)
  }

  library(e1071)

  # 训练模型
  set.seed(123)
  model <- e1071::svm(
    x = X_train,
    y = as.factor(y_train),
    kernel = "radial",
    probability = TRUE
  )

  # 预测
  predictions <- predict(model, X_test)
  prob_predictions <- attr(predict(model, X_test, probability = TRUE), "probabilities")

  # 评估
  accuracy <- mean(predictions == y_test)
  conf_matrix <- table(Predicted = predictions, Actual = y_test)

  return(list(
    model = model,
    predictions = predictions,
    probabilities = prob_predictions,
    accuracy = accuracy,
    confusion_matrix = conf_matrix
  ))
}

#' 训练逻辑回归模型
#'
#' @param X_train 训练特征
#' @param y_train 训练标签
#' @param X_test 测试特征
#' @param y_test 测试标签
#' @return 模型结果
train_logistic_regression <- function(X_train, y_train, X_test, y_test) {

  # 准备数据
  train_data <- data.frame(y = as.factor(y_train), X_train)
  test_data <- data.frame(y = as.factor(y_test), X_test)

  # 训练模型
  model <- glm(y ~ ., data = train_data, family = binomial(link = "logit"))

  # 预测
  prob_predictions <- predict(model, test_data, type = "response")
  predictions <- ifelse(prob_predictions > 0.5, levels(as.factor(y_train))[2], levels(as.factor(y_train))[1])

  # 评估
  accuracy <- mean(predictions == y_test)
  conf_matrix <- table(Predicted = predictions, Actual = y_test)

  return(list(
    model = model,
    predictions = predictions,
    probabilities = prob_predictions,
    accuracy = accuracy,
    confusion_matrix = conf_matrix
  ))
}

#' 比较模型性能
#'
#' @param models 模型列表
#' @param y_test 测试标签
#' @return 模型比较结果
compare_models <- function(models, y_test) {

  results <- data.frame()

  for (model_name in names(models)) {
    model_result <- models[[model_name]]

    if (is.null(model_result)) next

    # 计算性能指标
    cm <- model_result$confusion_matrix

    accuracy <- model_result$accuracy

    # 如果是二分类,计算额外指标
    if (nrow(cm) == 2 && ncol(cm) == 2) {
      precision <- cm[2, 2] / sum(cm[2, ])
      recall <- cm[2, 2] / sum(cm[, 2])
      f1_score <- 2 * (precision * recall) / (precision + recall)

      # AUC (如果有概率预测)
      if (!is.null(model_result$probabilities)) {
        if (is.matrix(model_result$probabilities)) {
          # 取第二列(正类概率)
          probs <- model_result$probabilities[, 2]
        } else {
          probs <- model_result$probabilities
        }

        tryCatch({
          roc_obj <- pROC::roc(y_test, probs, quiet = TRUE)
          auc <- as.numeric(pROC::auc(roc_obj))
        }, error = function(e) {
          auc <- NA
        })
      } else {
        auc <- NA
      }

      results <- rbind(results, data.frame(
        model = model_name,
        accuracy = accuracy,
        precision = precision,
        recall = recall,
        f1_score = f1_score,
        auc = auc,
        stringsAsFactors = FALSE
      ))
    } else {
      # 多分类
      results <- rbind(results, data.frame(
        model = model_name,
        accuracy = accuracy,
        precision = NA,
        recall = NA,
        f1_score = NA,
        auc = NA,
        stringsAsFactors = FALSE
      ))
    }
  }

  results <- results %>% arrange(desc(accuracy))

  return(results)
}

#' 获取特征重要性
#'
#' @param model_result 模型结果
#' @param feature_names 特征名称
#' @return 特征重要性数据框
get_feature_importance <- function(model_result, feature_names) {

  if (is.null(model_result) || is.null(model_result$model)) {
    return(NULL)
  }

  model <- model_result$model

  if (inherits(model, "randomForest")) {
    importance_scores <- randomForest::importance(model)[, "MeanDecreaseGini"]

    result <- data.frame(
      feature = names(importance_scores),
      importance = as.numeric(importance_scores),
      stringsAsFactors = FALSE
    ) %>%
      arrange(desc(importance))

    return(result)

  } else if (inherits(model, "glm")) {
    # 逻辑回归系数
    coefs <- coef(model)[-1]  # 去除截距

    result <- data.frame(
      feature = names(coefs),
      importance = abs(coefs),
      coefficient = coefs,
      stringsAsFactors = FALSE
    ) %>%
      arrange(desc(importance))

    return(result)

  } else {
    return(NULL)
  }
}

#' 绘制ROC曲线
#'
#' @param models 模型列表
#' @param y_test 测试标签
#' @param output_file 输出文件
plot_roc_curves <- function(models, y_test, output_file = NULL) {

  if (!requireNamespace("pROC", quietly = TRUE)) {
    warning("Package 'pROC' required for ROC curves")
    return(NULL)
  }

  library(pROC)
  library(ggplot2)

  roc_data <- data.frame()

  for (model_name in names(models)) {
    model_result <- models[[model_name]]

    if (is.null(model_result) || is.null(model_result$probabilities)) next

    # 提取概率
    if (is.matrix(model_result$probabilities)) {
      probs <- model_result$probabilities[, 2]
    } else {
      probs <- model_result$probabilities
    }

    # 计算ROC
    tryCatch({
      roc_obj <- pROC::roc(y_test, probs, quiet = TRUE)

      # 提取坐标
      coords_df <- data.frame(
        specificity = roc_obj$specificities,
        sensitivity = roc_obj$sensitivities,
        model = model_name,
        auc = as.numeric(auc(roc_obj)),
        stringsAsFactors = FALSE
      )

      roc_data <- rbind(roc_data, coords_df)

    }, error = function(e) {
      warning("Failed to compute ROC for ", model_name)
    })
  }

  if (nrow(roc_data) == 0) {
    warning("No ROC curves to plot")
    return(NULL)
  }

  # 绘图
  p <- ggplot(roc_data, aes(x = 1 - specificity, y = sensitivity, color = model)) +
    geom_line(size = 1.2) +
    geom_abline(intercept = 0, slope = 1, linetype = "dashed", color = "gray") +
    labs(
      title = "ROC Curves",
      x = "1 - Specificity (False Positive Rate)",
      y = "Sensitivity (True Positive Rate)",
      color = "Model"
    ) +
    theme_bw() +
    theme(legend.position = c(0.7, 0.3))

  # 添加AUC标签
  auc_labels <- roc_data %>%
    group_by(model) %>%
    summarize(auc = first(auc), .groups = "drop") %>%
    mutate(label = sprintf("%s (AUC=%.3f)", model, auc))

  if (!is.null(output_file)) {
    ggsave(output_file, p, width = 7, height = 6, dpi = 300)
  }

  return(p)
}

#' 保存机器学习结果
#'
#' @param ml_results ML分析结果
#' @param output_dir 输出目录
save_ml_results <- function(ml_results, output_dir = "data_output/machine_learning") {

  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

  # 1. 模型比较
  write.csv(ml_results$model_comparison,
            file.path(output_dir, "model_comparison.csv"),
            row.names = FALSE)

  # 2. 特征重要性
  if (!is.null(ml_results$feature_importance)) {
    write.csv(ml_results$feature_importance,
              file.path(output_dir, "feature_importance.csv"),
              row.names = FALSE)

    # 特征重要性条形图
    top20 <- head(ml_results$feature_importance, 20)

    p <- ggplot(top20, aes(x = reorder(feature, importance), y = importance)) +
      geom_col(fill = "steelblue") +
      coord_flip() +
      labs(title = "Top 20 Important Features", x = "Feature", y = "Importance") +
      theme_bw()

    ggsave(file.path(output_dir, "feature_importance_top20.png"), p, width = 8, height = 6, dpi = 300)
  }

  # 3. 选中的特征列表
  write.csv(data.frame(feature = ml_results$selected_features),
            file.path(output_dir, "selected_features.csv"),
            row.names = FALSE)

  # 4. 绘制ROC曲线
  plot_roc_curves(
    ml_results$models,
    ml_results$test_labels,
    file.path(output_dir, "roc_curves.png")
  )

  # 5. 保存完整对象
  saveRDS(ml_results, file.path(output_dir, "ml_results.rds"))

  message(sprintf("\nMachine learning results saved to: %s", output_dir))

  return(invisible(output_dir))
}
