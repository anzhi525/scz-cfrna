#!/usr/bin/env Rscript
# =============================================================================
# Fig 5 | Classification performance and cross-model consensus features
#
# Panel a: Cross-validated AUC of 16 classifiers across three feature
#          modalities (cfRNA species, fecal species, concatenated combined),
#          plus bar plot of AUC gain of the combined model over cfRNA-only
# Panel b: Heatmap of cross-model consensus features (Combined omics,
#          top-5 per classifier, appearing in >=2 classifiers)
# =============================================================================

suppressPackageStartupMessages({
  library(pROC)
  library(ggplot2)
  library(dplyr)
  library(caret)
  library(MASS)
  library(class)
  library(tree)
  library(randomForest)
  library(glmnet)
  library(e1071)
  library(kernlab)
  library(gbm)
  library(C50)
  library(pls)
  library(ComplexHeatmap)
  library(circlize)
})

set.seed(123)

BASE_DIR <- "."
CFRNA_INPUT <- file.path(BASE_DIR,
  "cfrna_contamination_analysis/metaphlan_main_diff_input.tsv")
STOOL_INPUT <- file.path(BASE_DIR,
  "gut_plasma_integrated_analysis/02_stool_species/stool_species_diff_input.tsv")
META_FILE   <- file.path(BASE_DIR, "metadata.txt")

A_DIR <- file.path(BASE_DIR, "panel_a")
B_DIR <- file.path(BASE_DIR, "panel_b")
dir.create(A_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(B_DIR, recursive = TRUE, showWarnings = FALSE)

# ---------------------------------------------------------------------------
# Common helpers
# ---------------------------------------------------------------------------
custom_summary <- function(data, lev = NULL, model = NULL) {
  if (is.character(data$obs))  data$obs  <- factor(data$obs,  levels = c("HC", "SCZ"))
  if (is.character(data$pred)) data$pred <- factor(data$pred, levels = c("HC", "SCZ"))
  lvls <- levels(data$obs)
  cm   <- confusionMatrix(data$pred, data$obs)
  acc  <- unname(cm$overall["Accuracy"])
  sens <- unname(cm$byClass["Sensitivity"])
  spec <- unname(cm$byClass["Specificity"])
  roc_val <- NA
  if (!is.null(data[, lvls[2]]) && length(unique(data$obs)) == 2) {
    roc_obj <- tryCatch(pROC::roc(data$obs, data[, lvls[2]], levels = lvls,
                                   direction = "<"),
                        error = function(e) NULL)
    if (!is.null(roc_obj)) roc_val <- as.numeric(roc_obj$auc)
  }
  out <- c(acc, sens, spec, roc_val)
  names(out) <- c("Accuracy", "Sens", "Spec", "ROC")
  out
}

train_control <- trainControl(method = "repeatedcv", number = 5, repeats = 3,
                              classProbs = TRUE,
                              summaryFunction = custom_summary,
                              savePredictions = "final")

model_specs <- list(
  "NN-MLP"     = list(method = "nnet",
                      tuneGrid = expand.grid(size = c(5, 10, 15),
                                             decay = c(0.01, 0.1, 0.5)),
                      extra = list(maxit = 200, trace = FALSE, MaxNWs = 10000)),
  "LR"         = list(method = "glm", family = "binomial", tuneGrid = NULL,
                      extra = list()),
  "LDA"        = list(method = "lda", tuneGrid = NULL, extra = list()),
  "QDA"        = list(method = "qda", tuneGrid = NULL, extra = list()),
  "KNN"        = list(method = "knn",
                      tuneGrid = expand.grid(k = c(1, 3, 5, 7, 9)),
                      extra = list()),
  "DT"         = list(method = "rpart",
                      tuneGrid = expand.grid(cp = c(0.001, 0.01, 0.05, 0.1)),
                      extra = list()),
  "RF"         = list(method = "rf", tuneGrid = NULL, extra = list(ntree = 500)),
  "Ridge"      = list(method = "glmnet",
                      tuneGrid = expand.grid(alpha = 0,
                                             lambda = seq(0.001, 0.1,
                                                          length = 10)),
                      extra = list()),
  "Lasso"      = list(method = "glmnet",
                      tuneGrid = expand.grid(alpha = 1,
                                             lambda = seq(0.001, 0.1,
                                                          length = 10)),
                      extra = list()),
  "ElasticNet" = list(method = "glmnet",
                      tuneGrid = expand.grid(alpha = seq(0.2, 0.8, 0.2),
                                             lambda = seq(0.001, 0.1,
                                                          length = 10)),
                      extra = list()),
  "SVM-linear" = list(method = "svmLinear",
                      tuneGrid = expand.grid(C = c(0.1, 1, 10)),
                      extra = list()),
  "SVM-radial" = list(method = "svmRadial",
                      tuneGrid = expand.grid(sigma = c(0.001, 0.01, 0.1),
                                             C = c(0.1, 1, 10)),
                      extra = list()),
  "GBM"        = list(method = "gbm",
                      tuneGrid = expand.grid(interaction.depth = c(1, 3, 5),
                                             n.trees = c(50, 100, 150),
                                             shrinkage = c(0.01, 0.1),
                                             n.minobsinnode = 10),
                      extra = list(verbose = FALSE)),
  "NaiveBayes" = list(method = "nb",
                      tuneGrid = expand.grid(fL = 0:1,
                                             usekernel = c(TRUE, FALSE),
                                             adjust = 1),
                      extra = list()),
  "C5.0"       = list(method = "C5.0",
                      tuneGrid = expand.grid(trials = c(1, 10, 20),
                                             model = c("tree", "rules"),
                                             winnow = c(TRUE, FALSE)),
                      extra = list()),
  "PLS-DA"     = list(method = "pls",
                      tuneGrid = NULL,
                      extra = list())
)

run_train <- function(X, y, specs, ncol_for_grid = NULL) {
  results_list <- list()
  for (nm in names(specs)) {
    cat(sprintf("\n--- training: %s ---\n", nm))
    s <- specs[[nm]]
    tune_grid <- s$tuneGrid
    if (is.null(tune_grid) && nm == "RF") {
      tune_grid <- expand.grid(mtry = c(2, 5, 10,
                                         round(sqrt(ncol_for_grid))))
    }
    if (is.null(tune_grid) && nm == "PLS-DA") {
      tune_grid <- expand.grid(ncomp = 1:min(10, ncol_for_grid))
    }
    extra <- s$extra
    tryCatch({
      args <- c(list(x = X, y = y, method = s$method,
                     trControl = train_control, metric = "ROC"),
                if (!is.null(tune_grid)) list(tuneGrid = tune_grid),
                extra)
      fit <- do.call(train, args)
      results_list[[nm]] <- fit
      best_roc <- max(fit$results$ROC, na.rm = TRUE)
      cat(sprintf("  %s done, best ROC: %.4f\n", nm, best_roc))
    }, error = function(e) {
      cat(sprintf("  %s error: %s\n", nm, e$message))
    })
  }
  results_list
}

summarise_results <- function(results_list, out_csv, out_rds) {
  summary_df <- data.frame(
    Model    = names(results_list),
    Accuracy = sapply(results_list, function(x)
      if (!is.null(x)) max(x$results$Accuracy, na.rm = TRUE) else NA),
    ROC      = sapply(results_list, function(x)
      if (!is.null(x)) max(x$results$ROC, na.rm = TRUE) else NA),
    Sens     = sapply(results_list, function(x)
      if (!is.null(x)) max(x$results$Sens, na.rm = TRUE) else NA),
    Spec     = sapply(results_list, function(x)
      if (!is.null(x)) max(x$results$Spec, na.rm = TRUE) else NA),
    stringsAsFactors = FALSE
  )
  summary_df <- summary_df[order(summary_df$ROC, decreasing = TRUE), ]
  write.csv(summary_df, out_csv, row.names = FALSE)
  saveRDS(results_list, out_rds)
  summary_df
}

# ---------------------------------------------------------------------------
# cfRNA-only training
# ---------------------------------------------------------------------------
cat("\n========== cfRNA training ==========\n")
tpm <- read.table(CFRNA_INPUT, header = TRUE, sep = "\t", row.names = 1,
                  check.names = FALSE)
tpm <- as.data.frame(t(tpm))

meta <- read.table(META_FILE, header = TRUE, sep = "\t", check.names = FALSE)
rownames(meta) <- meta$ID

common <- intersect(rownames(tpm), rownames(meta))
tpm <- tpm[common, ]
meta <- meta[common, ]
cat(sprintf("Common samples: %d\n", length(common)))
cat(sprintf("HC: %d, SCZ: %d\n",
            sum(meta$Group == "HC"), sum(meta$Group == "SCZ")))

y     <- factor(meta$Group, levels = c("HC", "SCZ"))
y_num <- ifelse(meta$Group == "SCZ", 1, 0)
X_cfrna_full <- as.matrix(tpm)

cv_lasso <- cv.glmnet(X_cfrna_full, y_num, family = "binomial",
                      alpha = 1, nfolds = 5)
lasso_coef <- coef(cv_lasso, s = "lambda.min")
selected_cfrna <- rownames(lasso_coef)[which(lasso_coef[, 1] != 0)][-1]
cat(sprintf("Lasso-selected cfRNA features: %d\n", length(selected_cfrna)))
X_cfrna <- if (length(selected_cfrna) > 0) {
  X_cfrna_full[, selected_cfrna, drop = FALSE]
} else {
  X_cfrna_full
}

cfrna_results <- run_train(X_cfrna, y, model_specs,
                           ncol_for_grid = ncol(X_cfrna))
summary_cfrna <- summarise_results(cfrna_results,
                                    file.path(A_DIR, "01_cfrna_model_summary.csv"),
                                    file.path(A_DIR, "01_cfrna_model_results.rds"))

# ---------------------------------------------------------------------------
# fecal metagenome training
# ---------------------------------------------------------------------------
cat("\n========== Fecal metagenome training ==========\n")
meta_raw <- read.table(STOOL_INPUT, header = TRUE, sep = "\t",
                       check.names = FALSE)
if (is.character(meta_raw[, 1]) | is.factor(meta_raw[, 1])) {
  rownames(meta_raw) <- meta_raw[, 1]
  meta_mat <- meta_raw[, -1]
} else {
  meta_mat <- meta_raw
}
meta_mat <- as.data.frame(t(meta_mat))

common <- intersect(rownames(meta_mat), rownames(meta))
meta_mat <- meta_mat[common, ]
meta     <- meta[common, ]
cat(sprintf("Samples: %d, species: %d\n", nrow(meta_mat), ncol(meta_mat)))

y     <- factor(meta$Group, levels = c("HC", "SCZ"))
y_num <- ifelse(meta$Group == "SCZ", 1, 0)

X_meta_full <- as.matrix(meta_mat)
X_meta_full <- scale(X_meta_full)
X_meta_full[is.na(X_meta_full)] <- 0

cv_lasso <- cv.glmnet(X_meta_full, y_num, family = "binomial",
                      alpha = 1, nfolds = 5)
lasso_coef <- coef(cv_lasso, s = "lambda.min")
selected_meta <- rownames(lasso_coef)[which(lasso_coef[, 1] != 0)][-1]
cat(sprintf("Lasso-selected fecal features: %d\n", length(selected_meta)))
X_meta <- if (length(selected_meta) > 0) {
  X_meta_full[, selected_meta, drop = FALSE]
} else {
  X_meta_full
}

stool_results <- run_train(X_meta, y, model_specs,
                           ncol_for_grid = ncol(X_meta))
summary_stool <- summarise_results(stool_results,
                                   file.path(A_DIR, "02_metagenome_model_summary.csv"),
                                   file.path(A_DIR, "02_metagenome_model_results.rds"))

# ---------------------------------------------------------------------------
# Combined cfRNA + fecal training
# ---------------------------------------------------------------------------
cat("\n========== Combined training ==========\n")
common_samples <- intersect(intersect(rownames(tpm), rownames(meta_mat)),
                            rownames(meta))
tpm     <- tpm[common_samples, ]
meta_mat <- meta_mat[common_samples, ]
meta     <- meta[common_samples, ]
stopifnot(all(rownames(tpm) == rownames(meta_mat)))

y     <- factor(meta$Group, levels = c("HC", "SCZ"))
y_num <- ifelse(meta$Group == "SCZ", 1, 0)

X_cfrna <- as.matrix(tpm); X_cfrna <- scale(X_cfrna); X_cfrna[is.na(X_cfrna)] <- 0
X_meta  <- as.matrix(meta_mat); X_meta  <- scale(X_meta);  X_meta[is.na(X_meta)]  <- 0


colnames(X_cfrna) <- paste0("cfRNA|", colnames(X_cfrna))
colnames(X_meta)  <- paste0("Fecal|", colnames(X_meta))
X_combined <- cbind(X_cfrna, X_meta)
cat(sprintf("Combined features: %d\n", ncol(X_combined)))

cv_lasso <- cv.glmnet(X_combined, y_num, family = "binomial",
                      alpha = 1, nfolds = 5)
lasso_coef <- coef(cv_lasso, s = "lambda.min")
selected_combined <- rownames(lasso_coef)[which(lasso_coef[, 1] != 0)][-1]
cat(sprintf("Lasso-selected combined features: %d\n",
            length(selected_combined)))
X_use <- if (length(selected_combined) > 0) {
  X_combined[, selected_combined, drop = FALSE]
} else {
  X_combined
}

comb_results <- run_train(X_use, y, model_specs,
                          ncol_for_grid = ncol(X_use))
summary_comb <- summarise_results(comb_results,
                                  file.path(A_DIR, "03_combined_model_summary.csv"),
                                  file.path(A_DIR, "03_combined_model_results.rds"))

# Combined vs single comparison
cfrna_summary_file <- file.path(A_DIR, "01_cfrna_model_summary.csv")
meta_summary_file  <- file.path(A_DIR, "02_metagenome_model_summary.csv")
if (file.exists(cfrna_summary_file) && file.exists(meta_summary_file)) {
  cfrna_res <- read.csv(cfrna_summary_file)
  meta_res  <- read.csv(meta_summary_file)
  colnames(cfrna_res)[-1] <- paste0(colnames(cfrna_res)[-1], "_cfrna")
  colnames(meta_res)[-1]  <- paste0(colnames(meta_res)[-1],  "_meta")
  combined_compare <- merge(summary_comb, cfrna_res, by = "Model", all = TRUE)
  combined_compare <- merge(combined_compare, meta_res, by = "Model", all = TRUE)
  combined_compare$ROC_boost_vs_cfrna <- combined_compare$ROC -
    combined_compare$ROC_cfrna
  combined_compare$ROC_boost_vs_meta  <- combined_compare$ROC -
    combined_compare$ROC_meta
  write.csv(combined_compare,
            file.path(A_DIR, "03_combined_vs_single_comparison.csv"),
            row.names = FALSE)
}

# ---------------------------------------------------------------------------
# Panel a ROC heatmap + boost bar (Fig 5a)
# ---------------------------------------------------------------------------
df_compare <- read.csv(file.path(A_DIR, "03_combined_vs_single_comparison.csv"),
                       row.names = 1, check.names = FALSE)
mat_roc <- as.matrix(df_compare[, c("ROC_cfrna", "ROC_meta", "ROC")])
colnames(mat_roc) <- c("cfrna", "fecal", "Combined")
boost_vec <- df_compare$ROC_boost_vs_cfrna
names(boost_vec) <- rownames(df_compare)

ord <- order(df_compare$ROC, decreasing = TRUE)
mat_roc  <- mat_roc[ord, ]
boost_vec <- boost_vec[ord]
mat_roc   <- round(mat_roc, 3)
boost_vec <- round(boost_vec, 3)

roc_col_fun <- colorRamp2(
  breaks = c(0.55, 0.75, 0.90, 1.0),
  colors = c("#2166AC", "#92C5DE", "#FDDBC7", "#D6604D")
)

boost_max <- max(abs(boost_vec))
boost_col_fun <- colorRamp2(
  breaks = c(-0.02, 0, 0.05, 0.15, 0.35),
  colors = c("#BABABA", "#FFFFFF", "#FEE0D2", "#FC9272", "#DE2D26")
)

anno_col <- c("cfrna" = "#7F77DD", "Metagenome" = "#5DCAA5",
              "Combined" = "#D4537E")

col_ha <- HeatmapAnnotation(
  Dataset = colnames(mat_roc),
  col = list(Dataset = anno_col),
  show_annotation_name = FALSE,
  annotation_legend_param = list(
    title = "Dataset",
    title_gp = gpar(fontsize = 12, fontface = "bold"),
    labels_gp = gpar(fontsize = 11)
  )
)

row_ha <- rowAnnotation(
  "ROC boost\n(vs cfrna)" = anno_barplot(
    boost_vec,
    bar_width = 0.7,
    border = TRUE,
    gp = gpar(fill = ifelse(boost_vec >= 0, "#DE2D26", "#BABABA"),
              col = "grey50"),
    add_numbers = TRUE,
    numbers_offset = unit(1, "mm"),
    numbers_gp = gpar(fontsize = 8, col = "black"),
    axis_param = list(
      at = c(0, 0.1, 0.2, 0.3),
      labels_rot = 0,
      gp = gpar(fontsize = 9)
    ),
    width = unit(3.5, "cm")
  ),
  show_annotation_name = TRUE,
  annotation_name_gp = gpar(fontsize = 10),
  annotation_name_rot = 0
)

ht <- Heatmap(
  mat_roc,
  name = "ROC (AUC)",
  col = roc_col_fun,
  cluster_rows = FALSE,
  cluster_columns = FALSE,
  show_row_names = TRUE,
  show_column_names = FALSE,
  row_names_gp = gpar(fontsize = 9),
  row_names_side = "left",
  column_split = factor(colnames(mat_roc), levels = colnames(mat_roc)),
  top_annotation = col_ha,
  right_annotation = row_ha,
  rect_gp = gpar(col = "grey80", lwd = 0.5),
  width = unit(8, "cm"),
  height = unit(nrow(mat_roc) * 0.9, "cm"),
  heatmap_legend_param = list(
    title = "ROC (AUC)",
    title_gp = gpar(fontsize = 12, fontface = "bold"),
    labels_gp = gpar(fontsize = 11),
    direction = "vertical",
    legend_height = unit(6, "cm")
  ),
  cell_fun = function(j, i, x, y, w, h, col) {
    grid.text(
      label = format(mat_roc[i, j], nsmall = 3),
      x, y,
      gp = gpar(fontsize = 9,
                col = ifelse(mat_roc[i, j] > 0.85, "white", "black"))
    )
  }
)

n_row <- nrow(mat_roc)
pdf_w <- 4 + 5.5
pdf_h <- max(4, n_row * 0.4 + 1)

pdf(file.path(A_DIR, "04_heatmap_roc.pdf"), width = pdf_w, height = pdf_h)
draw(ht, heatmap_legend_side = "right", annotation_legend_side = "right")
invisible(dev.off())

png(file.path(A_DIR, "04_heatmap_roc.png"), width = pdf_w, height = pdf_h,
    units = "in", res = 300)
draw(ht, heatmap_legend_side = "right", annotation_legend_side = "right")
invisible(dev.off())
cat("Panel a heatmap saved\n")

# Per-modality ROC bar plots (intermediate artefacts)
plot_roc_bar <- function(df, title, file, fill_low, fill_high) {
  df <- df[order(df$ROC, decreasing = TRUE), ]
  p <- ggplot(df, aes(x = reorder(Model, ROC), y = ROC, fill = ROC)) +
    geom_bar(stat = "identity") + coord_flip() +
    scale_fill_gradient(low = fill_low, high = fill_high) +
    labs(title = title, y = "ROC (AUC)", x = "Model") +
    theme_minimal() +
    geom_text(aes(label = round(ROC, 3)), hjust = -0.1, size = 3)
  ggsave(file, p, width = 10, height = 7)
}

plot_roc_bar(summary_cfrna, "cfRNA TPM: 16 ML Models ROC Comparison",
             file.path(A_DIR, "01_cfrna_ROC_comparison.pdf"),
             "skyblue", "darkblue")
plot_roc_bar(summary_stool, "Metagenome: 16 ML Models ROC Comparison",
             file.path(A_DIR, "02_metagenome_ROC_comparison.pdf"),
             "lightgreen", "darkgreen")
plot_roc_bar(summary_comb, "Combined (cfRNA + Metagenome): 16 ML Models ROC",
             file.path(A_DIR, "03_combined_ROC_comparison.pdf"),
             "lightcoral", "darkred")

# =============================================================================
# Panel b: consensus feature heatmap (Combined omics)
# =============================================================================
cat("\n========== Panel b: consensus features ==========\n")
scenarios <- list(
  list(prefix = "01_cfrna",      label = "cfrna",      rds = "01_cfrna_model_results.rds"),
  list(prefix = "02_metagenome", label = "Metagenome", rds = "02_metagenome_model_results.rds"),
  list(prefix = "03_combined",   label = "Combined",   rds = "03_combined_model_results.rds")
)

# Symbol-prefix dispatch for varImp(): some models return a 1-column matrix
# (overall), others return per-class columns that need row-averaging.
extract_importance <- function(fit, nm) {
  if (is.null(fit)) return(NULL)
  imp <- tryCatch({
    if (nm == "LR") {
      coefs <- coef(fit$finalModel)
      imp_df <- data.frame(feature = names(coefs),
                           importance = abs(as.numeric(coefs)),
                           stringsAsFactors = FALSE)
      imp_df <- imp_df[imp_df$feature != "(Intercept)", ]
      imp_df[order(imp_df$importance, decreasing = TRUE), ]
    } else if (nm == "RF") {
      imp_df <- varImp(fit)$importance
      imp_df$feature <- rownames(imp_df); rownames(imp_df) <- NULL
      imp_df <- imp_df[order(imp_df$Overall, decreasing = TRUE), ]
      colnames(imp_df)[1] <- "importance"; imp_df
    } else if (nm %in% c("Ridge", "Lasso", "ElasticNet")) {
      s <- fit$bestTune$lambda
      coefs <- as.matrix(coef(fit$finalModel, s = s))
      imp_df <- data.frame(feature = rownames(coefs)[-1],
                           importance = abs(as.numeric(coefs[-1, 1])),
                           stringsAsFactors = FALSE)
      imp_df <- imp_df[imp_df$importance > 0, ]
      imp_df[order(imp_df$importance, decreasing = TRUE), ]
    } else if (nm == "SVM-linear") {
      imp_df <- varImp(fit)$importance
      imp_df$feature <- rownames(imp_df); rownames(imp_df) <- NULL
      imp_df <- imp_df[order(imp_df$Overall, decreasing = TRUE), ]
      colnames(imp_df)[1] <- "importance"; imp_df
    } else if (nm == "GBM") {
      imp_df <- summary(fit$finalModel, plotit = FALSE)
      data.frame(feature = as.character(imp_df$var),
                 importance = imp_df$rel.inf,
                 stringsAsFactors = FALSE)
    } else if (nm == "C5.0") {
      imp_df <- varImp(fit)$importance
      imp_df$feature <- rownames(imp_df); rownames(imp_df) <- NULL
      imp_df <- imp_df[order(imp_df$Overall, decreasing = TRUE), ]
      colnames(imp_df)[1] <- "importance"; imp_df
    } else if (nm == "PLS-DA") {
      imp_df <- varImp(fit)$importance
      imp_df$feature <- rownames(imp_df); rownames(imp_df) <- NULL
      if (ncol(imp_df) >= 2) {
        imp_df$overall <- rowMeans(imp_df[, 1:(ncol(imp_df) - 1),
                                          drop = FALSE])
        imp_df <- imp_df[order(imp_df$overall, decreasing = TRUE), ]
        data.frame(feature = imp_df$feature,
                   importance = imp_df$overall,
                   stringsAsFactors = FALSE)
      } else { NULL }
    } else if (nm == "LDA") {
      s <- fit$finalModel$scaling
      data.frame(feature = rownames(s),
                 importance = abs(as.numeric(s[, 1])),
                 stringsAsFactors = FALSE)
    } else if (nm == "DT") {
      imp_df <- varImp(fit)$importance
      imp_df$feature <- rownames(imp_df); rownames(imp_df) <- NULL
      colnames(imp_df)[1] <- "importance"
      imp_df <- imp_df[imp_df$importance > 0, ]
      imp_df[order(imp_df$importance, decreasing = TRUE), ]
    } else {
      tryCatch({
        imp_df <- varImp(fit)$importance
        imp_df$feature <- rownames(imp_df); rownames(imp_df) <- NULL
        if (ncol(imp_df) >= 2) {
          imp_df$overall <- rowMeans(imp_df[, 1:(ncol(imp_df) - 1),
                                            drop = FALSE])
          imp_df <- imp_df[order(imp_df$overall, decreasing = TRUE), ]
          data.frame(feature = imp_df$feature,
                     importance = imp_df$overall,
                     stringsAsFactors = FALSE)
        } else {
          imp_df <- imp_df[order(imp_df[[1]], decreasing = TRUE), ]
          data.frame(feature = imp_df$feature,
                     importance = imp_df[[1]],
                     stringsAsFactors = FALSE)
        }
      }, error = function(e) NULL)
    }
  }, error = function(e) NULL)
  imp
}

all_top10 <- data.frame()
all_consensus <- data.frame()

for (sc in scenarios) {
  rds_path <- file.path(A_DIR, sc$rds)
  if (!file.exists(rds_path)) {
    cat(sprintf("  RDS missing, skip: %s\n", sc$label))
    next
  }
  results_list <- readRDS(rds_path)
  cat(sprintf("\n========== %s ==========\n", sc$label))

  for (nm in names(results_list)) {
    imp <- extract_importance(results_list[[nm]], nm)
    if (!is.null(imp) && nrow(imp) > 0) {
      top10 <- head(imp, 10)
      top10$Omic  <- sc$label
      top10$Model <- nm
      top10$Rank  <- seq_len(nrow(top10))
      all_top10 <- rbind(all_top10,
                         top10[, c("Omic", "Model", "Rank",
                                   "feature", "importance")])
    }
  }

  all_imp_list <- list()
  for (nm in names(results_list)) {
    imp <- extract_importance(results_list[[nm]], nm)
    if (!is.null(imp) && nrow(imp) > 0) all_imp_list[[nm]] <- imp
  }
  all_features <- unlist(lapply(all_imp_list, function(x) x$feature))
  freq_table <- table(all_features)
  consensus <- names(freq_table[freq_table >= 2])
  if (length(consensus) > 0) {
    consensus_df <- data.frame(
      Omic = sc$label,
      feature = consensus,
      model_count = as.numeric(freq_table[consensus]),
      stringsAsFactors = FALSE
    )
    consensus_df <- consensus_df[order(consensus_df$model_count,
                                       decreasing = TRUE), ]
    all_consensus <- rbind(all_consensus, consensus_df)
  }
  cat(sprintf("  Consensus features: %d\n", length(consensus)))
}

write.csv(all_top10,     file.path(B_DIR, "markers_all_models.csv"),
          row.names = FALSE)
write.csv(all_consensus, file.path(B_DIR, "markers_consensus.csv"),
          row.names = FALSE)

# Build consensus heatmap
markers <- read.csv(file.path(B_DIR, "markers_all_models.csv"),
                    stringsAsFactors = FALSE)

combined_top5 <- markers %>%
  filter(Omic == "Combined", Rank <= 5) %>%
  mutate(feature_name = feature)

# Feature origin is resolved from the compartment tag prefixed at the
# combined-matrix stage ("cfRNA|" vs "Fecal|"), not from the taxon name,
# because both compartments use MetaPhlAn species names.
combined_top5$feature_type <- ifelse(
  grepl("^cfRNA\\|", combined_top5$feature),
  "Gene (cfrna)",
  "Species (metagenome)"
)

combined_top5$display_name <- ifelse(
  combined_top5$feature_type == "Gene (cfrna)",
  paste0(sub("^cfRNA\\|", "", combined_top5$feature_name), " [cf]"),
  paste0(sub("^Fecal\\|", "", combined_top5$feature_name), " [MG]")
)

feature_freq <- combined_top5 %>%
  group_by(display_name, feature_type) %>%
  summarise(n_models = n_distinct(Model), .groups = "drop") %>%
  arrange(desc(n_models))

cat("Consensus feature summary:\n")
print(feature_freq, n = 30)

consensus_features <- feature_freq %>%
  filter(n_models >= 2) %>%
  pull(display_name)
cat(sprintf("Consensus features (>=2 models): %d\n",
            length(consensus_features)))

if (length(consensus_features) < 3) {
  consensus_features <- feature_freq %>%
    slice_max(order_by = n_models, n = 15) %>%
    pull(display_name)
}

heatmap_data <- combined_top5 %>%
  filter(display_name %in% consensus_features) %>%
  mutate(
    display_name = factor(display_name, levels = rev(consensus_features)),
    Model = factor(Model, levels = unique(markers$Model))
  )

feature_type_map <- heatmap_data %>%
  select(display_name, feature_type) %>%
  distinct()

# Row-label colors: blue = plasma cfRNA [cf], green = fecal metagenome [MG]
type_colors <- c("Gene (cfrna)" = "#1B4F8A",
                 "Species (metagenome)" = "#5DCAA5")
row_color <- type_colors[feature_type_map$feature_type[
  match(levels(heatmap_data$display_name),
        feature_type_map$display_name)]]

pB <- ggplot(heatmap_data,
             aes(x = Model, y = display_name, fill = importance)) +
  geom_tile(colour = "grey40", linewidth = 0.5) +
  scale_fill_gradientn(
    colours = c("#F5F0FF", "#7F77DD", "#3C3489"),
    values = scales::rescale(c(0, 0.3, 1)),
    name = "Importance"
  ) +
  labs(x = NULL, y = NULL,
       title = "Consensus markers across models (Combined omics)") +
  theme_bw(base_size = 8, base_family = "Arial") +
  theme(
    panel.grid = element_blank(),
    axis.line  = element_blank(),
    axis.ticks = element_blank(),
    axis.text.x = element_text(angle = 45, hjust = 1, size = 7,
                               colour = "black"),
    axis.text.y = element_text(size = 7, colour = row_color),
    plot.title = element_text(size = 9, face = "bold"),
    legend.position = "right",
    legend.title = element_text(size = 7),
    legend.text = element_text(size = 6.5),
    legend.key.width = unit(0.3, "cm"),
    legend.key.height = unit(0.8, "cm")
  )

w <- 140 / 25.4
n_rows <- length(consensus_features)
h <- max(4.5, n_rows * 0.35 + 2)

ggsave(file.path(B_DIR, "06_panelB_heatmap.pdf"), pB,
       width = w, height = h, device = cairo_pdf, family = "Arial")
ggsave(file.path(B_DIR, "06_panelB_heatmap.png"), pB,
       width = w, height = h, dpi = 600, device = "png")
cat("Panel b saved\n")

cat("\n[DONE] Fig 5 panels generated\n")