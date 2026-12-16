# Bootstrap optimism-corrected search for DLD LDA models
# Tests eligible 2-, 3-, and 4-measure combinations. Includes Modality and
# score-by-Modality interactions; each set may contain at most one Digit Span
# measure and at most one RAN measure.
# Each candidate is fit to its complete cases; no imputation is performed.
# The bootstrap repeats candidate and threshold selection, then estimates
# optimism by comparing bootstrap apparent performance with performance in
# the original dataset.

library(MASS)
library(dplyr)
library(purrr)
library(tibble)

if (!requireNamespace("pROC", quietly = TRUE)) {
  stop("Install pROC first: install.packages('pROC')")
}

# --------------------------- User settings ---------------------------
data_path <- "~/Desktop/RESEARCH/DiscriminantAnalysis/Final datasets and Code/FINAL/final_participant_list.csv" # Change if needed
outcome_var <- "DLD"
modality_var <- "Modality"

# Six measures are treated as alternatives within two overlapping domains:
# each candidate set can contain at most one Digit Span measure and at most
# one RAN measure. The other measures can co-occur freely, subject to the
# requested candidate size.
measure_pool <- c(
  "WordID", "WordAttack", "PassageComp", "PD", "Elision", "SWE", "Blending",
  "NWR", "DigitSpanForwards", "DigitSpanBackwards", "DigitSpanSequencing",
  "WJ_RAW_Correct", "RANNumbers", "RANLetters", "RAN2Set", "Spelling"
)
combination_sizes <- 2:4
target_sensitivity <- 0.80
n_boot <- 20L
set.seed(20261119)
output_dir <- "bootstrap_LDA_DLD_results"

# ------------------------- Read and prepare --------------------------
dat <- read.csv(data_path, stringsAsFactors = FALSE, check.names = FALSE)
needed <- c(outcome_var, modality_var, measure_pool)
missing_cols <- setdiff(needed, names(dat))
if (length(missing_cols)) {
  stop("Missing columns: ", paste(missing_cols, collapse = ", "))
}
if (anyDuplicated(measure_pool)) {
  stop("measure_pool contains duplicate column names.")
}

for (v in measure_pool) {
  x <- trimws(as.character(dat[[v]]))
  x[x == ""] <- NA_character_
  x_num <- suppressWarnings(as.numeric(x))
  if (any(!is.na(x) & is.na(x_num))) {
    warning("Nonnumeric values converted to NA in ", v)
  }
  dat[[v]] <- x_num
}

outcome_text <- toupper(trimws(as.character(dat[[outcome_var]])))
dat$.DLD <- dplyr::case_when(
  outcome_text %in% c("1", "DLD") ~ "DLD",
  outcome_text %in% c("0", "TD", "NO DLD", "NO_DLD", "NODLD") ~ "No DLD",
  TRUE ~ NA_character_
)
dat$.DLD <- factor(dat$.DLD, levels = c("No DLD", "DLD"))

modality_text <- toupper(trimws(as.character(dat[[modality_var]])))
dat$.Modality <- factor(modality_text, levels = c("INPERSON", "ONLINE"))
dat$.modality_online <- ifelse(
  is.na(dat$.Modality), NA_real_, as.numeric(dat$.Modality == "ONLINE")
)

analysis_data <- dat %>%
  filter(!is.na(.DLD), !is.na(.Modality)) %>%
  mutate(.case_id = row_number())
if (nlevels(droplevels(analysis_data$.DLD)) != 2L) {
  stop("Both DLD and No DLD participants are required.")
}
if (nlevels(droplevels(analysis_data$.Modality)) != 2L) {
  stop("Both INPERSON and ONLINE participants are required.")
}

cat("Participants with known outcome and modality:", nrow(analysis_data), "\n")
cat("DLD status by modality:\n")
print(table(analysis_data$.DLD, analysis_data$.Modality))

all_candidate_sets <- unlist(lapply(combination_sizes, function(k) {
  combn(measure_pool, k, simplify = FALSE)
}), recursive = FALSE)

mutually_exclusive_groups <- list(
  DigitSpan = c(
    "DigitSpanForwards", "DigitSpanBackwards", "DigitSpanSequencing"
  ),
  RAN = c("RANNumbers", "RANLetters", "RAN2Set")
)

candidate_sets <- Filter(function(vars) {
  all(vapply(
    mutually_exclusive_groups,
    function(group) sum(vars %in% group) <= 1L,
    logical(1)
  ))
}, all_candidate_sets)

if (!length(candidate_sets)) {
  stop("No candidate sets remain after applying the mutual-exclusion rules.")
}

names(candidate_sets) <- vapply(
  candidate_sets, paste, collapse = " + ", FUN.VALUE = character(1)
)
cat("\nCandidate measure sets after mutual-exclusion rules:",
    length(candidate_sets), "\n")

# ----------------------------- Helpers ------------------------------
make_x <- function(d, vars) {
  ints <- as.data.frame(lapply(vars, function(v) d[[v]] * d$.modality_online))
  names(ints) <- paste0(vars, "_x_online")
  as.matrix(cbind(
    d[, vars, drop = FALSE],
    .modality_online = d$.modality_online,
    ints
  ))
}

fit_lda <- function(d, vars) {
  if (length(unique(d$.DLD)) != 2L) stop("Only one outcome group in fit data.")
  x <- make_x(d, vars)
  # Turn collinearity warnings into failed fits so they can be skipped cleanly.
  withCallingHandlers(
    MASS::lda(x = x, grouping = droplevels(d$.DLD)),
    warning = function(w) {
      if (grepl("variables are collinear", conditionMessage(w), fixed = TRUE)) {
        stop("Collinear predictors: ", conditionMessage(w), call. = FALSE)
      }
    }
  )
}

predict_dld <- function(model, d, vars) {
  as.numeric(predict(model, newdata = make_x(d, vars))$posterior[, "DLD"])
}

auc_value <- function(truth, prob) {
  if (length(unique(truth)) != 2L || any(!is.finite(prob))) return(NA_real_)
  as.numeric(pROC::auc(pROC::roc(
    response = factor(truth, levels = c("No DLD", "DLD")),
    predictor = prob, levels = c("No DLD", "DLD"),
    direction = "<", quiet = TRUE
  )))
}

metric_values <- function(truth, prob, threshold) {
  truth <- as.character(truth)
  predicted <- ifelse(prob >= threshold, "DLD", "No DLD")
  tp <- sum(truth == "DLD" & predicted == "DLD")
  fn <- sum(truth == "DLD" & predicted == "No DLD")
  tn <- sum(truth == "No DLD" & predicted == "No DLD")
  fp <- sum(truth == "No DLD" & predicted == "DLD")
  sens <- if (tp + fn > 0) tp / (tp + fn) else NA_real_
  spec <- if (tn + fp > 0) tn / (tn + fp) else NA_real_
  ppv <- if (tp + fp > 0) tp / (tp + fp) else NA_real_
  npv <- if (tn + fn > 0) tn / (tn + fn) else NA_real_
  f1 <- if (2 * tp + fp + fn > 0) 2 * tp / (2 * tp + fp + fn) else NA_real_
  tibble(
    auc = auc_value(truth, prob), sensitivity = sens, specificity = spec,
    ppv = ppv, npv = npv, f1 = f1, threshold = threshold,
    n_scored = length(truth)
  )
}

select_threshold <- function(truth, prob, target = target_sensitivity) {
  cuts <- sort(unique(c(min(prob) - 1e-12, prob)))
  z <- map_dfr(cuts, function(cut) {
    predicted <- ifelse(prob >= cut, "DLD", "No DLD")
    truth_text <- as.character(truth)
    tibble(
      threshold = cut,
      sensitivity = mean(predicted[truth_text == "DLD"] == "DLD"),
      specificity = mean(predicted[truth_text == "No DLD"] == "No DLD")
    )
  })
  eligible <- z %>% filter(sensitivity >= target)
  if (!nrow(eligible)) stop("No threshold met sensitivity target.")
  eligible %>% arrange(desc(specificity), desc(threshold)) %>% slice(1)
}

# Fit and select using apparent predictions in a training sample. In a
# bootstrap replicate this repeats both the candidate search and cutoff search.
search_candidates <- function(train_data) {
  candidate_results <- imap(candidate_sets, function(vars, label) {
    safely(function() {
      cc <- train_data[complete.cases(train_data[, vars, drop = FALSE]), , drop = FALSE]
      if (nrow(cc) < 10L || length(unique(cc$.DLD)) != 2L) {
        stop("Too few complete cases or only one outcome group.")
      }
      model <- fit_lda(cc, vars)
      prob <- predict_dld(model, cc, vars)
      cut <- select_threshold(cc$.DLD, prob)
      met <- metric_values(cc$.DLD, prob, cut$threshold[[1]])
      tibble(
        candidate_set = label, vars = list(vars), model = list(model),
        n_complete = nrow(cc), apparent_auc = met$auc,
        apparent_sensitivity = met$sensitivity,
        apparent_specificity = met$specificity,
        threshold = met$threshold
      )
    }, otherwise = NULL)()
  })
  successful <- keep(candidate_results, ~ !is.null(.x$result))
  if (!length(successful)) stop("No candidate model fit successfully.")
  results <- map_dfr(successful, "result")
  results %>% arrange(
    desc(apparent_specificity), desc(apparent_auc), desc(n_complete)
  )
}

coverage_for <- function(data, vars) {
  cc <- complete.cases(data[, vars, drop = FALSE])
  n_by <- table(factor(data$.Modality, levels = c("INPERSON", "ONLINE")))
  cc_by <- table(factor(data$.Modality[cc], levels = c("INPERSON", "ONLINE")))
  tibble(
    n_complete = sum(cc), coverage = mean(cc),
    n_inperson_complete = unname(cc_by["INPERSON"]),
    coverage_inperson = unname(cc_by["INPERSON"] / n_by["INPERSON"]),
    n_online_complete = unname(cc_by["ONLINE"]),
    coverage_online = unname(cc_by["ONLINE"] / n_by["ONLINE"])
  )
}

# Stratified bootstrap resampling preserves the observed counts in the four
# DLD-by-modality groups while sampling participants with replacement.
stratified_bootstrap <- function(data) {
  strata <- interaction(data$.DLD, data$.Modality, drop = TRUE)
  idx <- unlist(lapply(split(seq_len(nrow(data)), strata), function(ii) {
    sample(ii, size = length(ii), replace = TRUE)
  }), use.names = FALSE)
  data[idx, , drop = FALSE]
}

# ---------------- Full-data model selection -------------------------
cat("\nSearching all candidate sets in the full dataset...\n")
full_search <- search_candidates(analysis_data)
full_winner <- full_search[1, , drop = FALSE]
final_vars <- full_winner$vars[[1]]
final_threshold <- full_winner$threshold[[1]]
final_cc <- analysis_data[complete.cases(analysis_data[, final_vars, drop = FALSE]), , drop = FALSE]
final_model <- fit_lda(final_cc, final_vars)
final_apparent_prob <- predict_dld(final_model, final_cc, final_vars)
final_apparent_metrics <- metric_values(
  final_cc$.DLD, final_apparent_prob, final_threshold
)
final_coverage <- coverage_for(analysis_data, final_vars)

# Derive the equivalent raw-score log-odds equation from the final LDA.
# For two-group LDA, beta = pooled_covariance^(-1) * (mean_DLD - mean_NoDLD).
x_final <- make_x(final_cc, final_vars)
mu_no <- final_model$means["No DLD", ]
mu_yes <- final_model$means["DLD", ]
group_no <- final_cc$.DLD == "No DLD"
group_yes <- final_cc$.DLD == "DLD"
cov_no <- stats::cov(x_final[group_no, , drop = FALSE])
cov_yes <- stats::cov(x_final[group_yes, , drop = FALSE])
n_no <- sum(group_no)
n_yes <- sum(group_yes)
pooled_cov <- ((n_no - 1) * cov_no + (n_yes - 1) * cov_yes) / (n_no + n_yes - 2)
lda_beta <- drop(solve(pooled_cov, mu_yes - mu_no))
names(lda_beta) <- colnames(x_final)
lda_intercept <- log(final_model$prior["DLD"] / final_model$prior["No DLD"]) -
  0.5 * sum((mu_yes + mu_no) * lda_beta)
equation_terms <- paste(
  sprintf("%+.9f*%s", lda_beta, names(lda_beta)), collapse = " "
)
raw_score_equation <- paste0(
  "logit(P[DLD]) = ", sprintf("%.9f", lda_intercept), " ", equation_terms,
  "\nP(DLD) = plogis(logit(P[DLD]))"
)
decision_intercept <- lda_intercept - qlogis(final_threshold)
decision_equation <- paste0(
  "Classification score = ", sprintf("%.9f", decision_intercept), " ", equation_terms,
  "\nClassify as DLD when Classification score >= 0; equivalently, P(DLD) >= ",
  sprintf("%.6f", final_threshold), "."
)
equation_prob <- plogis(drop(lda_intercept + x_final %*% lda_beta))
max_equation_difference <- max(abs(equation_prob - final_apparent_prob))

cat("\nFull-data selected candidate (apparent selection results):\n")
print(full_winner %>%
  dplyr::select(candidate_set, n_complete, apparent_auc, apparent_sensitivity,
         apparent_specificity, threshold))
cat("\nCoverage for selected candidate:\n")
print(final_coverage)

# ---------------- Bootstrap optimism correction --------------------
# For each resample: repeat the entire candidate/cutoff search, fit its winner,
# assess it in the bootstrap sample and in the original dataset. Optimism is
# bootstrap apparent performance minus performance in the original data.
bootstrap_rows <- vector("list", n_boot)
selection_rows <- vector("list", n_boot)

for (b in seq_len(n_boot)) {
  if (b %% 10L == 0L || b == 1L) {
    cat("Bootstrap replicate", b, "of", n_boot, "\n")
  }
  one <- tryCatch({
    boot_data <- stratified_bootstrap(analysis_data)
    boot_ranked <- search_candidates(boot_data)
    boot_winner <- boot_ranked[1, , drop = FALSE]
    vars <- boot_winner$vars[[1]]
    threshold <- boot_winner$threshold[[1]]

    boot_cc <- boot_data[complete.cases(boot_data[, vars, drop = FALSE]), , drop = FALSE]
    original_cc <- analysis_data[
      complete.cases(analysis_data[, vars, drop = FALSE]), , drop = FALSE
    ]
    model <- fit_lda(boot_cc, vars)
    boot_prob <- predict_dld(model, boot_cc, vars)
    original_prob <- predict_dld(model, original_cc, vars)
    boot_metrics <- metric_values(boot_cc$.DLD, boot_prob, threshold)
    original_metrics <- metric_values(original_cc$.DLD, original_prob, threshold)

    list(
      metrics = tibble(
        replicate = b,
        candidate_set = boot_winner$candidate_set[[1]],
        threshold = threshold,
        boot_auc = boot_metrics$auc,
        test_auc = original_metrics$auc,
        optimism_auc = boot_metrics$auc - original_metrics$auc,
        boot_sensitivity = boot_metrics$sensitivity,
        test_sensitivity = original_metrics$sensitivity,
        optimism_sensitivity = boot_metrics$sensitivity - original_metrics$sensitivity,
        boot_specificity = boot_metrics$specificity,
        test_specificity = original_metrics$specificity,
        optimism_specificity = boot_metrics$specificity - original_metrics$specificity,
        boot_ppv = boot_metrics$ppv,
        test_ppv = original_metrics$ppv,
        optimism_ppv = boot_metrics$ppv - original_metrics$ppv,
        boot_npv = boot_metrics$npv,
        test_npv = original_metrics$npv,
        optimism_npv = boot_metrics$npv - original_metrics$npv,
        boot_f1 = boot_metrics$f1,
        test_f1 = original_metrics$f1,
        optimism_f1 = boot_metrics$f1 - original_metrics$f1
      ),
      selection = tibble(replicate = b, candidate_set = boot_winner$candidate_set[[1]])
    )
  }, error = function(e) {
    message("Bootstrap replicate ", b, " failed: ", conditionMessage(e))
    NULL
  })
  if (!is.null(one)) {
    bootstrap_rows[[b]] <- one$metrics
    selection_rows[[b]] <- one$selection
  }
}

bootstrap_results <- bind_rows(bootstrap_rows)
bootstrap_selection_frequency <- bind_rows(selection_rows) %>%
  count(candidate_set, name = "times_selected") %>%
  mutate(selection_frequency = times_selected / nrow(bootstrap_results)) %>%
  arrange(desc(selection_frequency), candidate_set)

if (!nrow(bootstrap_results)) stop("All bootstrap replicates failed.")

mean_optimism <- bootstrap_results %>%
  summarise(across(starts_with("optimism_"), ~ mean(.x, na.rm = TRUE)))

# Location-shifted bootstrap confidence intervals (Noma et al., 2021): take
# percentile limits of the bootstrap apparent-performance distribution and
# shift both limits by the estimated mean optimism. These are approximate CIs.
location_shift_ci <- function(apparent_boot_values, optimism_value, level = 0.95) {
  alpha <- 1 - level
  limits <- stats::quantile(
    apparent_boot_values, probs = c(alpha / 2, 1 - alpha / 2),
    na.rm = TRUE, names = FALSE, type = 6
  ) - optimism_value
  # All measures below are proportions or AUC values on [0, 1].
  pmax(0, pmin(1, limits))
}

metric_cis <- list(
  auc = location_shift_ci(bootstrap_results$boot_auc, mean_optimism$optimism_auc),
  sensitivity = location_shift_ci(bootstrap_results$boot_sensitivity, mean_optimism$optimism_sensitivity),
  specificity = location_shift_ci(bootstrap_results$boot_specificity, mean_optimism$optimism_specificity),
  ppv = location_shift_ci(bootstrap_results$boot_ppv, mean_optimism$optimism_ppv),
  npv = location_shift_ci(bootstrap_results$boot_npv, mean_optimism$optimism_npv),
  f1 = location_shift_ci(bootstrap_results$boot_f1, mean_optimism$optimism_f1)
)

optimism_corrected <- tibble(
  candidate_set = full_winner$candidate_set[[1]],
  n_complete = nrow(final_cc),
  threshold = final_threshold,
  coverage = final_coverage$coverage,
  apparent_auc = final_apparent_metrics$auc,
  optimism_corrected_auc = final_apparent_metrics$auc - mean_optimism$optimism_auc,
  auc_lower_95_CI = metric_cis$auc[1],
  auc_upper_95_CI = metric_cis$auc[2],
  apparent_sensitivity = final_apparent_metrics$sensitivity,
  optimism_corrected_sensitivity = final_apparent_metrics$sensitivity - mean_optimism$optimism_sensitivity,
  sensitivity_lower_95_CI = metric_cis$sensitivity[1],
  sensitivity_upper_95_CI = metric_cis$sensitivity[2],
  apparent_specificity = final_apparent_metrics$specificity,
  optimism_corrected_specificity = final_apparent_metrics$specificity - mean_optimism$optimism_specificity,
  specificity_lower_95_CI = metric_cis$specificity[1],
  specificity_upper_95_CI = metric_cis$specificity[2],
  apparent_ppv = final_apparent_metrics$ppv,
  optimism_corrected_ppv = final_apparent_metrics$ppv - mean_optimism$optimism_ppv,
  ppv_lower_95_CI = metric_cis$ppv[1],
  ppv_upper_95_CI = metric_cis$ppv[2],
  apparent_npv = final_apparent_metrics$npv,
  optimism_corrected_npv = final_apparent_metrics$npv - mean_optimism$optimism_npv,
  npv_lower_95_CI = metric_cis$npv[1],
  npv_upper_95_CI = metric_cis$npv[2],
  apparent_f1 = final_apparent_metrics$f1,
  optimism_corrected_f1 = final_apparent_metrics$f1 - mean_optimism$optimism_f1,
  f1_lower_95_CI = metric_cis$f1[1],
  f1_upper_95_CI = metric_cis$f1[2],
  bootstrap_replicates_successful = nrow(bootstrap_results)
)

# --------------------------- Save outputs ----------------------------
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)
write.csv(full_search %>%
            dplyr::select(candidate_set, n_complete, apparent_auc, apparent_sensitivity,
                   apparent_specificity, threshold),
          file.path(output_dir, "full_data_candidate_results.csv"), row.names = FALSE)
write.csv(final_coverage, file.path(output_dir, "selected_candidate_coverage.csv"), row.names = FALSE)
write.csv(bootstrap_results, file.path(output_dir, "bootstrap_replicate_results.csv"), row.names = FALSE)
write.csv(bootstrap_selection_frequency,
          file.path(output_dir, "bootstrap_selection_frequency.csv"), row.names = FALSE)
write.csv(optimism_corrected,
          file.path(output_dir, "bootstrap_optimism_corrected_performance.csv"), row.names = FALSE)
write.csv(
  tibble(term = c("(Intercept)", names(lda_beta)),
         coefficient = c(lda_intercept, unname(lda_beta))),
  file.path(output_dir, "final_LDA_raw_score_equation_coefficients.csv"),
  row.names = FALSE
)
writeLines(
  c("Raw-score probability equation:", raw_score_equation, "",
    "Threshold-based classification equation:", decision_equation,
    "", paste("Maximum equation-vs-LDA probability difference:",
               signif(max_equation_difference, 5))),
  file.path(output_dir, "final_LDA_raw_score_equation.txt")
)

cat("\nBootstrap selection frequency (most frequently selected candidates):\n")
print(head(bootstrap_selection_frequency, 20))
cat("\nApparent and optimism-corrected performance for the full-data selected model:\n")
print(optimism_corrected)
cat("\nFinal raw-score probability equation:\n", raw_score_equation, "\n", sep = "")
cat("\nThreshold-based classification equation:\n", decision_equation, "\n", sep = "")
cat("Maximum equation-vs-LDA probability difference:",
    signif(max_equation_difference, 5), "\n")
cat("\nResults saved in:", normalizePath(output_dir), "\n")

# The object final_model is the LDA refit on all complete cases for the
# full-data selected candidate. The bootstrap-corrected metrics estimate the
# performance of the model-building procedure, not external validation.

