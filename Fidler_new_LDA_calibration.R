# Evaluate the published Fidler discriminant function, refit an LDA using
# Spelling and Token in the current dataset, derive a zero-centered decision
# score, and create a calibration plot from cross-validated LDA probabilities.
# The new Spelling + Token LDA uses empirical group priors in each training set.

library(MASS)
library(dplyr)
library(pROC)
library(ggplot2)

# --------------------------- User settings ---------------------------
data_path <- "path/to/DLDA.csv" # Change to the current participant file.
outcome_var <- "DLD"
spelling_var <- "Spelling"
token_var <- "Token"
target_sensitivity <- 0.80
n_folds <- 5L
n_repeats <- 10L
n_ci_boot <- 5000L
set.seed(20261124)

# ------------------------- Read and prepare --------------------------
dat <- read.csv(data_path, stringsAsFactors = FALSE, check.names = FALSE)
needed <- c(outcome_var, spelling_var, token_var)
missing_cols <- setdiff(needed, names(dat))
if (length(missing_cols)) {
  stop("Columns not found: ", paste(missing_cols, collapse = ", "))
}

recode_dld <- function(x) {
  z <- toupper(trimws(as.character(x)))
  dplyr::case_when(
    z %in% c("1", "DLD", "TRUE") ~ "DLD",
    z %in% c("0", "TD", "NO DLD", "NO_DLD", "NODLD", "FALSE") ~ "No DLD",
    TRUE ~ NA_character_
  )
}

analysis <- data.frame(
  truth = factor(recode_dld(dat[[outcome_var]]),
                 levels = c("No DLD", "DLD")),
  Spelling = suppressWarnings(as.numeric(trimws(as.character(dat[[spelling_var]])))),
  Token = suppressWarnings(as.numeric(trimws(as.character(dat[[token_var]]))))
) %>%
  filter(!is.na(truth), !is.na(Spelling), !is.na(Token))

if (nlevels(droplevels(analysis$truth)) != 2L) {
  stop("Complete cases must include both DLD groups.")
}
cat("Complete cases for Spelling, Token, and DLD:", nrow(analysis), "\n")
print(table(analysis$truth))

# ---------------- Evaluate the published Fidler function -------------
# This is the published discriminant index, not a probability/logit.
analysis <- analysis %>%
  mutate(
    fidler_index = 6.5727 - 0.2184 * Spelling - 0.1298 * Token,
    fidler_predicted = factor(
      ifelse(fidler_index > 0, "DLD", "No DLD"),
      levels = c("No DLD", "DLD")
    )
  )

fidler_cm <- table(
  Predicted = analysis$fidler_predicted,
  Truth = analysis$truth
)
fidler_sensitivity <- unname(fidler_cm["DLD", "DLD"] / sum(fidler_cm[, "DLD"]))
fidler_specificity <- unname(fidler_cm["No DLD", "No DLD"] / sum(fidler_cm[, "No DLD"]))
fidler_sensitivity_ci <- binom.test(
  fidler_cm["DLD", "DLD"], sum(fidler_cm[, "DLD"])
)$conf.int
fidler_specificity_ci <- binom.test(
  fidler_cm["No DLD", "No DLD"], sum(fidler_cm[, "No DLD"])
)$conf.int

fidler_roc <- pROC::roc(
  response = analysis$truth,
  predictor = analysis$fidler_index,
  levels = c("No DLD", "DLD"),
  direction = "<",
  quiet = TRUE
)
fidler_auc <- as.numeric(pROC::auc(fidler_roc))
fidler_auc_ci <- as.numeric(pROC::ci.auc(fidler_roc))

cat("\nPublished Fidler-function evaluation (index > 0 = DLD):\n")
print(fidler_cm)
cat(sprintf("Sensitivity = %.3f; exact 95%% CI [%.3f, %.3f]\n",
            fidler_sensitivity, fidler_sensitivity_ci[1], fidler_sensitivity_ci[2]))
cat(sprintf("Specificity = %.3f; exact 95%% CI [%.3f, %.3f]\n",
            fidler_specificity, fidler_specificity_ci[1], fidler_specificity_ci[2]))
cat(sprintf("AUC = %.3f; DeLong 95%% CI [%.3f, %.3f]\n",
            fidler_auc, fidler_auc_ci[1], fidler_auc_ci[3]))

# ---------------- Repeated stratified CV for the new LDA -------------
# Each participant receives one held-out posterior probability per repeat.
# The average held-out probability is used for calibration and threshold
# selection.
stratified_fold_id <- function(y, k) {
  fold_id <- integer(length(y))
  for (lev in levels(y)) {
    idx <- which(y == lev)
    fold_id[idx] <- sample(rep(seq_len(k), length.out = length(idx)))
  }
  fold_id
}

class_counts <- table(analysis$truth)
k_eff <- min(n_folds, min(class_counts))
if (k_eff < 2L) stop("Too few participants in one group for cross-validation.")
cat("\nRepeated stratified CV folds per repeat:", k_eff,
    "| repeats:", n_repeats, "\n")

predictors <- c("Spelling", "Token")
oof_prob_matrix <- matrix(NA_real_, nrow = nrow(analysis), ncol = n_repeats)

for (r in seq_len(n_repeats)) {
  fold_id <- stratified_fold_id(analysis$truth, k_eff)
  for (f in seq_len(k_eff)) {
    test_idx <- which(fold_id == f)
    train_idx <- setdiff(seq_len(nrow(analysis)), test_idx)

    train_data <- analysis[train_idx, , drop = FALSE]
    test_data <- analysis[test_idx, , drop = FALSE]

    fold_model <- MASS::lda(
      x = train_data[, predictors, drop = FALSE],
      grouping = droplevels(train_data$truth)
    )
    fold_pred <- predict(
      fold_model,
      newdata = test_data[, predictors, drop = FALSE]
    )$posterior
    oof_prob_matrix[test_idx, r] <- fold_pred[, "DLD"]
  }
}

analysis$oof_probability <- rowMeans(oof_prob_matrix)
if (anyNA(analysis$oof_probability)) stop("Some OOF probabilities are missing.")

# Select the threshold maximizing specificity while achieving sensitivity
# of at least .80, using repeated-CV out-of-fold (OOF) probabilities.
threshold_table <- lapply(sort(unique(analysis$oof_probability)), function(cut) {
  pred <- ifelse(analysis$oof_probability >= cut, "DLD", "No DLD")
  truth_chr <- as.character(analysis$truth)
  data.frame(
    threshold = cut,
    sensitivity = mean(pred[truth_chr == "DLD"] == "DLD"),
    specificity = mean(pred[truth_chr == "No DLD"] == "No DLD")
  )
}) %>% bind_rows()

eligible_thresholds <- threshold_table %>%
  filter(sensitivity >= target_sensitivity) %>%
  arrange(desc(specificity), desc(threshold))
if (!nrow(eligible_thresholds)) {
  stop("No OOF probability threshold achieved the sensitivity target.")
}
selected_threshold <- eligible_thresholds$threshold[1]
selected_threshold <- min(max(selected_threshold, .Machine$double.eps),
                          1 - .Machine$double.eps)

oof_roc <- pROC::roc(
  response = analysis$truth,
  predictor = analysis$oof_probability,
  levels = c("No DLD", "DLD"), direction = "<", quiet = TRUE
)
oof_auc <- as.numeric(pROC::auc(oof_roc))
selected_oof_metrics <- eligible_thresholds[1, ]

# Conditional 95% bootstrap CIs for the repeated-CV OOF performance.
# Resample participants within outcome group; keep the OOF probabilities and
# the CV-selected threshold fixed. These intervals do not include uncertainty
# from refitting the LDA or reselecting the threshold.
y_oof <- as.character(analysis$truth)
p_oof <- analysis$oof_probability
idx_no_dld <- which(y_oof == "No DLD")
idx_dld <- which(y_oof == "DLD")

conditional_oof_metrics <- function() {
  sampled_idx <- c(
    idx_no_dld[sample.int(length(idx_no_dld), length(idx_no_dld), replace = TRUE)],
    idx_dld[sample.int(length(idx_dld), length(idx_dld), replace = TRUE)]
  )
  y_b <- y_oof[sampled_idx]
  p_b <- p_oof[sampled_idx]
  predicted_b <- p_b >= selected_threshold

  tp <- sum(y_b == "DLD" & predicted_b)
  fn <- sum(y_b == "DLD" & !predicted_b)
  tn <- sum(y_b == "No DLD" & !predicted_b)
  fp <- sum(y_b == "No DLD" & predicted_b)

  auc_b <- as.numeric(pROC::auc(pROC::roc(
    response = factor(y_b, levels = c("No DLD", "DLD")),
    predictor = p_b,
    levels = c("No DLD", "DLD"),
    direction = "<",
    quiet = TRUE
  )))

  c(
    AUC = auc_b,
    Sensitivity = tp / (tp + fn),
    Specificity = tn / (tn + fp)
  )
}

set.seed(20261125)
conditional_boot_metrics <- replicate(n_ci_boot, conditional_oof_metrics())
conditional_ci_limits <- t(apply(
  conditional_boot_metrics, 1, stats::quantile,
  probs = c(0.025, 0.975), na.rm = TRUE, names = FALSE, type = 6
))

oof_point_estimates <- c(
  AUC = oof_auc,
  Sensitivity = selected_oof_metrics$sensitivity,
  Specificity = selected_oof_metrics$specificity
)
new_lda_oof_ci <- data.frame(
  metric = names(oof_point_estimates),
  estimate = unname(oof_point_estimates),
  lower_95_CI = conditional_ci_limits[names(oof_point_estimates), 1],
  upper_95_CI = conditional_ci_limits[names(oof_point_estimates), 2],
  CI_method = "Stratified participant bootstrap; OOF predictions and threshold fixed",
  successful_bootstraps = n_ci_boot,
  row.names = NULL
)

cat("\nNew Spelling + Token LDA, repeated-CV results:\n")
cat(sprintf("Selected probability threshold = %.6f\n", selected_threshold))
cat("Conditional 95% bootstrap CIs for OOF performance:\n")
print(new_lda_oof_ci)

# ---------------- Fit final LDA and derive equations -----------------
# MASS::lda defaults to empirical class proportions in the training data.
final_model <- MASS::lda(
  x = analysis[, predictors, drop = FALSE],
  grouping = droplevels(analysis$truth)
)

mu_no <- final_model$means["No DLD", ]
mu_yes <- final_model$means["DLD", ]
x_final <- as.matrix(analysis[, predictors, drop = FALSE])
is_no <- analysis$truth == "No DLD"
is_yes <- analysis$truth == "DLD"
cov_no <- stats::cov(x_final[is_no, , drop = FALSE])
cov_yes <- stats::cov(x_final[is_yes, , drop = FALSE])
pooled_cov <- final_model$prior["No DLD"] * cov_no +
  final_model$prior["DLD"] * cov_yes

# For two-group LDA, this gives the log posterior odds for DLD versus No DLD.
lda_beta <- drop(solve(pooled_cov, mu_yes - mu_no))
names(lda_beta) <- predictors
lda_intercept <- log(final_model$prior["DLD"] / final_model$prior["No DLD"]) -
  0.5 * sum((mu_yes + mu_no) * lda_beta)
decision_intercept <- lda_intercept - qlogis(selected_threshold)

equation_terms <- paste(
  sprintf("%+.9f*%s", lda_beta, names(lda_beta)), collapse = " "
)
probability_equation <- paste0(
  "logit(P[DLD]) = ", sprintf("%.9f", lda_intercept), " ", equation_terms,
  "\nP(DLD) = plogis(logit(P[DLD]))"
)
decision_equation <- paste0(
  "Decision score = ", sprintf("%.9f", decision_intercept), " ", equation_terms,
  "\nClassify as DLD when Decision score >= 0",
  " (equivalent to P(DLD) >= ", sprintf("%.6f", selected_threshold), ")."
)

final_posterior <- predict(
  final_model,
  newdata = analysis[, predictors, drop = FALSE]
)$posterior[, "DLD"]
equation_probability <- plogis(drop(lda_intercept + x_final %*% lda_beta))
max_probability_difference <- max(abs(final_posterior - equation_probability))

cat("\nFinal LDA raw-score probability equation:\n",
    probability_equation, "\n", sep = "")
cat("\nZero-centered decision rule:\n", decision_equation, "\n", sep = "")
cat("Maximum equation-versus-LDA probability difference:",
    signif(max_probability_difference, 5), "\n")

# --------------------- LDA calibration plot --------------------------
# The plot uses held-out (cross-validated) LDA probabilities, not the
# in-sample probabilities from final_model.
calibration_data <- data.frame(
  observed = as.integer(analysis$truth == "DLD"),
  predicted = analysis$oof_probability
)
calibration_bins <- calibration_data %>%
  mutate(bin = dplyr::ntile(predicted, 10L)) %>%
  group_by(bin) %>%
  summarise(
    n = n(),
    mean_predicted = mean(predicted),
    observed_rate = mean(observed),
    .groups = "drop"
  )

calibration_plot <- ggplot(calibration_data,
                           aes(x = predicted, y = observed)) +
  geom_abline(intercept = 0, slope = 1, linetype = "dashed", color = "gray40") +
  geom_smooth(method = "loess", formula = y ~ x, se = TRUE,
              color = "steelblue", fill = "lightblue", na.rm = TRUE) +
  geom_point(
    data = calibration_bins,
    aes(x = mean_predicted, y = observed_rate, size = n),
    inherit.aes = FALSE, color = "black"
  ) +
  coord_equal(xlim = c(0, 1), ylim = c(0, 1)) +
  scale_size_continuous(name = "Participants per bin") +
  labs(
    x = "Cross-validated predicted probability of DLD",
    y = "Observed proportion with DLD",
    title = "Calibration of Spelling + Token LDA",
    subtitle = paste0(k_eff, "-fold stratified CV, repeated ", n_repeats,
                      " times; points show decile groups")
  ) +
  theme_minimal()

print(calibration_plot)
ggsave("LDA_Spelling_Token_calibration_OOF.png", calibration_plot,
       width = 7, height = 6, dpi = 300)

# ---------------- Calibration of the published Fidler score ----------
# The published Fidler rule returns a discriminant index and a binary
# classification, not a probability. Therefore, a probability calibration
# plot requires estimating a logistic mapping from the fixed Fidler index to
# DLD status in the current dataset. To limit overfitting of that mapping,
# estimate it in each training fold and predict probabilities in the held-out
# fold. These are probabilities from cross-validated logistic recalibration
# of the Fidler index; they are not probabilities supplied by the published
# Fidler rule itself.
fidler_calibration_oof_matrix <- matrix(
  NA_real_, nrow = nrow(analysis), ncol = n_repeats
)

for (r in seq_len(n_repeats)) {
  fold_id <- stratified_fold_id(analysis$truth, k_eff)
  for (f in seq_len(k_eff)) {
    test_idx <- which(fold_id == f)
    train_idx <- setdiff(seq_len(nrow(analysis)), test_idx)

    calibration_train <- data.frame(
      dld = as.integer(analysis$truth[train_idx] == "DLD"),
      fidler_index = analysis$fidler_index[train_idx]
    )
    calibration_test <- data.frame(
      fidler_index = analysis$fidler_index[test_idx]
    )

    calibration_model <- stats::glm(
      dld ~ fidler_index,
      data = calibration_train,
      family = stats::binomial()
    )
    fidler_calibration_oof_matrix[test_idx, r] <- stats::predict(
      calibration_model,
      newdata = calibration_test,
      type = "response"
    )
  }
}

analysis$fidler_recalibrated_oof_probability <- rowMeans(
  fidler_calibration_oof_matrix
)
if (anyNA(analysis$fidler_recalibrated_oof_probability)) {
  stop("Some cross-validated Fidler recalibration probabilities are missing.")
}

fidler_calibration_data <- data.frame(
  observed = as.integer(analysis$truth == "DLD"),
  predicted = analysis$fidler_recalibrated_oof_probability
)
fidler_calibration_bins <- fidler_calibration_data %>%
  mutate(bin = dplyr::ntile(predicted, 10L)) %>%
  group_by(bin) %>%
  summarise(
    n = n(),
    mean_predicted = mean(predicted),
    observed_rate = mean(observed),
    .groups = "drop"
  )

fidler_calibration_plot <- ggplot(
  fidler_calibration_data,
  aes(x = predicted, y = observed)
) +
  geom_abline(intercept = 0, slope = 1, linetype = "dashed", color = "gray40") +
  geom_smooth(method = "loess", formula = y ~ x, se = TRUE,
              color = "firebrick", fill = "mistyrose", na.rm = TRUE) +
  geom_point(
    data = fidler_calibration_bins,
    aes(x = mean_predicted, y = observed_rate, size = n),
    inherit.aes = FALSE, color = "black"
  ) +
  coord_equal(xlim = c(0, 1), ylim = c(0, 1)) +
  scale_size_continuous(name = "Participants per bin") +
  labs(
    x = "Cross-validated probability after recalibrating Fidler index",
    y = "Observed proportion with DLD",
    title = "Calibration of the published Fidler index after recalibration",
    subtitle = paste0(k_eff, "-fold stratified CV, repeated ", n_repeats,
                      " times; points show decile groups")
  ) +
  theme_minimal()

print(fidler_calibration_plot)
ggsave("Fidler_2011_index_calibration_OOF.png", fidler_calibration_plot,
       width = 7, height = 6, dpi = 300)

write.csv(
  data.frame(
    truth = analysis$truth,
    Fidler_index = analysis$fidler_index,
    Fidler_recalibrated_OOF_probability_DLD =
      analysis$fidler_recalibrated_oof_probability,
    OOF_probability_DLD = analysis$oof_probability
  ),
  "LDA_Spelling_Token_OOF_predictions.csv",
  row.names = FALSE
)
write.csv(new_lda_oof_ci, "LDA_Spelling_Token_OOF_performance_CIs.csv",
          row.names = FALSE)

# Note: The Fidler index is a discriminant score, not a probability. The
# new Fidler calibration plot is based on a cross-validated logistic
# recalibration of that index; it does not represent probabilities produced
# by the published rule. The LDA calibration plot uses held-out posterior
# probabilities from the new LDA.
# The selected threshold and OOF sensitivity/specificity use the same pooled
# OOF predictions. These conditional CIs hold both the OOF predictions and
# threshold fixed; use nested CV or full-procedure bootstrap validation to
# estimate uncertainty for the entire model-fitting and threshold-selection
# procedure.

