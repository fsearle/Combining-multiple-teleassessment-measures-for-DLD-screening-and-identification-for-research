library(dplyr)

# Replace this path with the location of your dataset.
dat <- read.csv(
  "data.csv",
  check.names = FALSE,
  stringsAsFactors = FALSE
)

measures <- c(
  "DigitSpanForwards", "DigitSpanBackwards", "DigitSpanSequencing",
  "Elision", "Blending", "NWR",
  "WordID", "WordAttack", "PassageComp",
  "RANNumbers", "RANLetters", "RAN2Set",
  "WJ_RAW_Correct", "Spelling"
)

criterion_var <- "DLD"
positive_value <- "DLD"
covariates <- c("Age", "Sex")

# Noninferiority margin for the online-to-in-person odds-ratio ratio.
# With higher scores expected to predict lower DLD odds, this allows the
# online odds ratio to be up to 1.25 times the in-person odds ratio.

or_ratio_margin <- 1.25
delta <- log(or_ratio_margin)
alpha <- 0.05

# Specify the expected score-DLD association direction BEFORE analyzing results.
# "negative": higher scores are expected to be associated with lower DLD odds.
# "positive": higher scores are expected to be associated with higher DLD odds.
#
# This example assumes higher raw RAN values mean slower performance/poorer
# scores. Change the RAN directions if your variables are coded differently.
score_direction <- setNames(rep("negative", length(measures)), measures)
score_direction[c("RANNumbers", "RANLetters", "RAN2Set")] <- "positive"

# Restrict to UD and the two modalities.
ud <- dat |>
  filter(
    trimws(as.character(Site)) == "UD",
    toupper(trimws(as.character(Modality))) %in% c("INPERSON", "ONLINE")
  ) |>
  mutate(
    Modality = factor(
      toupper(trimws(as.character(Modality))),
      levels = c("INPERSON", "ONLINE")
    ),
    Age = as.numeric(as.character(Age)),
    Sex = factor(Sex)
  )

# Map the selected DLD category to 1 and other observed categories to 0.
criterion_text <- toupper(trimws(as.character(ud[[criterion_var]])))
positive_text <- toupper(positive_value)

ud$criterion_binary <- ifelse(
  is.na(criterion_text),
  NA_integer_,
  as.integer(criterion_text == positive_text)
)

test_one_measure <- function(measure) {
  needed <- c("criterion_binary", "Modality", measure, covariates)
  dd <- ud[, needed, drop = FALSE]
  names(dd)[names(dd) == measure] <- "score"
  
  dd$score <- as.numeric(as.character(dd$score))
  dd <- dd[complete.cases(dd), , drop = FALSE]
  dd$Sex <- droplevels(dd$Sex)
  
  fail <- function(message) {
    data.frame(
      measure = measure,
      status = message,
      n_inperson = NA_integer_,
      n_online = NA_integer_,
      or_inperson = NA_real_,
      or_online = NA_real_,
      online_inperson_or_ratio = NA_real_,
      one_sided_ratio_bound = NA_real_,
      bound_direction = NA_character_,
      p_noninferiority = NA_real_
    )
  }
  
  if (nrow(dd) == 0 || length(unique(dd$score)) < 2) {
    return(fail("Insufficient usable score data"))
  }
  
  if (!all(c("INPERSON", "ONLINE") %in% as.character(dd$Modality))) {
    return(fail("Both modalities are not represented"))
  }
  
  # Require DLD and non-DLD participants in each modality.
  ct <- table(
    factor(dd$Modality, levels = c("INPERSON", "ONLINE")),
    factor(dd$criterion_binary, levels = c(0, 1))
  )
  if (any(ct == 0)) {
    return(fail("A criterion group is absent in a modality"))
  }
  
  score_sd <- sd(dd$score)
  if (!is.finite(score_sd) || score_sd == 0) {
    return(fail("Score has zero or invalid SD"))
  }
  
  # Standardize within this measure's complete-case sample, pooling modalities.
  dd$score_z <- (dd$score - mean(dd$score)) / score_sd
  
  # Include covariates that vary in this analytic sample.
  usable_covariates <- covariates[
    vapply(
      covariates,
      function(v) length(unique(dd[[v]])) > 1,
      logical(1)
    )
  ]
  
  rhs <- c("score_z * Modality", usable_covariates)
  model_formula <- as.formula(
    paste("criterion_binary ~", paste(rhs, collapse = " + "))
  )
  
  fit <- tryCatch(
    glm(model_formula, data = dd, family = binomial()),
    error = function(e) NULL
  )
  
  if (is.null(fit) || !isTRUE(fit$converged)) {
    return(fail("Model failed or did not converge"))
  }
  
  coef_table <- summary(fit)$coefficients
  interaction_term <- "score_z:ModalityONLINE"
  
  if (!all(c("score_z", interaction_term) %in% rownames(coef_table))) {
    return(fail("Score-by-modality interaction is unavailable"))
  }
  
  beta_inperson <- coef_table["score_z", "Estimate"]
  beta_difference <- coef_table[interaction_term, "Estimate"]
  se_difference <- coef_table[interaction_term, "Std. Error"]
  
  if (!is.finite(se_difference) || se_difference <= 0) {
    return(fail("Interaction standard error is unavailable"))
  }
  
  expected_direction <- score_direction[[measure]]
  
  # Confirm that the in-person association has the prespecified direction.
  direction_matches <- if (expected_direction == "negative") {
    beta_inperson < 0
  } else {
    beta_inperson > 0
  }
  
  if (!direction_matches) {
    out <- fail("In-person association does not match prespecified direction")
    out$n_inperson <- sum(dd$Modality == "INPERSON")
    out$n_online <- sum(dd$Modality == "ONLINE")
    out$or_inperson <- exp(beta_inperson)
    out$or_online <- exp(beta_inperson + beta_difference)
    out$online_inperson_or_ratio <- exp(beta_difference)
    return(out)
  }
  
  # One-sided noninferiority test:
  # If higher scores are expected to lower DLD odds, weakening moves the
  # online/in-person OR ratio upward; test whether it is below 1.25.
  #
  # If higher scores are expected to raise DLD odds, weakening moves the
  # ratio downward; test whether it is above 1/1.25.
  z_critical <- qnorm(1 - alpha)
  
  if (expected_direction == "negative") {
    p_ni <- pnorm(
      (beta_difference - delta) / se_difference
    )
    one_sided_bound <- exp(beta_difference + z_critical * se_difference)
    bound_direction <- "upper"
    bound_passes <- one_sided_bound < or_ratio_margin
  } else {
    p_ni <- pnorm(
      (beta_difference + delta) / se_difference,
      lower.tail = FALSE
    )
    one_sided_bound <- exp(beta_difference - z_critical * se_difference)
    bound_direction <- "lower"
    bound_passes <- one_sided_bound > (1 / or_ratio_margin)
  }
  
  data.frame(
    measure = measure,
    status = if (bound_passes) "Noninferiority bound met before Holm correction"
    else "Noninferiority bound not met before Holm correction",
    n_inperson = sum(dd$Modality == "INPERSON"),
    n_online = sum(dd$Modality == "ONLINE"),
    or_inperson = exp(beta_inperson),
    or_online = exp(beta_inperson + beta_difference),
    online_inperson_or_ratio = exp(beta_difference),
    one_sided_ratio_bound = one_sided_bound,
    bound_direction = bound_direction,
    p_noninferiority = p_ni
  )
}

results <- do.call(
  rbind,
  lapply(measures, test_one_measure)
)

# Control family-wise error across the 16 measure-specific tests.
results$p_noninferiority_holm <- p.adjust(
  results$p_noninferiority,
  method = "holm",
  n = length(measures)
)

results$noninferior_after_holm <- ifelse(
  !is.na(results$p_noninferiority_holm),
  results$p_noninferiority_holm < alpha,
  NA
)

results <- results[order(results$p_noninferiority_holm), ]
print(results, row.names = FALSE)

