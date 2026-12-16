# anticipated DLD output based on dataset
prevalence <- 0.1899371
sensitivity <- 0.8013245
specificity <- 0.3892340
n_current <- 795

# Desired total width of each 95% CI; .10 is approximately +/- .05
target_width <- 0.10
z <- qnorm(0.975)
target_se <- target_width / (2 * z)

# Expected proportions of positive and negative model classifications
p_pred_positive <- sensitivity * prevalence +
  (1 - specificity) * (1 - prevalence)

p_pred_negative <- 1 - p_pred_positive

# Expected PPV, NPV, and F1 at the operating point
ppv <- sensitivity * prevalence / p_pred_positive
npv <- specificity * (1 - prevalence) / p_pred_negative
f1 <- 2 * ppv * sensitivity / (ppv + sensitivity)

# Whittle et al. closed-form N calculations
n_sensitivity <- sensitivity * (1 - sensitivity) /
  (target_se^2 * prevalence)

n_specificity <- specificity * (1 - specificity) /
  (target_se^2 * (1 - prevalence))

n_ppv <- ppv * (1 - ppv) /
  (target_se^2 * p_pred_positive)

n_npv <- npv * (1 - npv) /
  (target_se^2 * p_pred_negative)

# F1 standard error using the paper's variance and covariance formulas
se_f1 <- function(n) {
  se_ppv_sq <- ppv * (1 - ppv) / (n * p_pred_positive)
  se_sens_sq <- sensitivity * (1 - sensitivity) /
    (n * prevalence)
  
  cov_ppv_sens <- (
    ppv * (1 - ppv) * (1 - sensitivity) / prevalence +
      ppv * (1 - ppv) * specificity / (1 - prevalence)
  ) / n
  
  sqrt(
    4 * (
      sensitivity^4 * se_ppv_sq +
        2 * ppv^2 * sensitivity^2 * cov_ppv_sens +
        ppv^4 * se_sens_sq
    ) / (ppv + sensitivity)^4
  )
}

# Find the smallest N for which the F1 CI reaches the target width
n_f1 <- 1L
while (se_f1(n_f1) > target_se && n_f1 < 10000000L) {
  n_f1 <- n_f1 + 1L
}

# Required N for each measure, rounded up to whole participants
results <- data.frame(
  Measure = c("Sensitivity", "Specificity", "PPV", "NPV", "F1"),
  Expected_estimate = c(sensitivity, specificity, ppv, npv, f1),
  Required_N = ceiling(c(
    n_sensitivity, n_specificity, n_ppv, n_npv, n_f1
  ))
)

results$Current_N <- n_current
results$Meets_target <- results$Current_N >= results$Required_N

print(results)
cat("\nRequired N to meet all five precision targets:",
    max(results$Required_N), "\n")
cat("Current complete-case N:", n_current, "\n")