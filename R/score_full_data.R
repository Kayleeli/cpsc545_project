source("R/full_data_setup.R")
hashes <- readRDS(file.path(output_dir, "freeze_hashes.rds"))
stopifnot(identical(tools::md5sum(names(hashes)), hashes))
empirical_models <- readRDS(file.path(model_dir, "empirical_models.rds"))
bayesian_models <- readRDS(file.path(model_dir, "bayesian_models.rds"))
selected <- read.csv(file.path(cv_dir, "selected_parameters.csv"))
param <- setNames(selected$parameter, selected$model)
selected_pwm_kappa <- unname(param["BayesianPWM"])
selected_dinucleotide_kappa <- unname(param["BayesianDinucleotide"])
selected_lambda <- unname(param["Combined"])
# LOAD TEST DATA
# The test dataset is accessed only after model fitting.
test <- readRDS(test_path)

if (!all(test$split == "test")) {
  stop("Unexpected records found in the test dataset.")
}

if (!all(test$label %in% c("positive", "negative"))) {
  stop("Unexpected labels in the test dataset.")
}

if (anyNA(test$sequence)) {
  stop("Missing test sequences detected.")
}

if (anyNA(test$label)) {
  stop("Missing test labels detected.")
}

cat("\nIndependent test dataset loaded.\n")
cat("Test sequences:", nrow(test), "\n")

cat(
  "Positive test sequences:",
  sum(test$label == "positive"),
  "\n"
)

cat(
  "Negative test sequences:",
  sum(test$label == "negative"),
  "\n"
)

# SCORE TEST SEQUENCES USING EMPIRICAL MODELS
cat("\nScoring test sequences using empirical models...\n")

empirical_scores <- fast_model_scores(
  sequences = test$sequence,
  pwm = empirical_models$pwm,
  background = cfg$background,
  initial_probs = empirical_models$initial,
  transition_probs = empirical_models$transitions,
  lambda_values = selected_lambda,
  batch = cfg$evaluation$batch
)

# Extract scores for the three empirical approaches
test_scores <- list(
  PWM = empirical_scores[, "PWM"],
  Markov = empirical_scores[, "Markov"],
  Empirical_mixture = empirical_scores[, paste0("lambda_", selected_lambda)]
)

cat("Empirical scoring completed.\n")


# SCORE TEST SEQUENCES USING BAYESIAN MODELS
cat("\nScoring test sequences using Bayesian models...\n")

test_scores$Bayesian_PWM <- score_bayesian_model(
  sequences = test$sequence,
  model = bayesian_models$pwm,
  batch = cfg$evaluation$batch
)

test_scores$Bayesian_Dinucleotide <- score_bayesian_model(
  sequences = test$sequence,
  model = bayesian_models$dinucleotide,
  batch = cfg$evaluation$batch
)

cat("Bayesian scoring completed.\n")


# CALCULATE FINAL TEST METRICS
cat("\nCalculating final test metrics...\n")

model_parameters <- c(
  PWM = "No hyperparameter",
  Markov = "No hyperparameter",
  Empirical_mixture = paste("lambda =", selected_lambda),
  Bayesian_PWM = paste("kappa =", selected_pwm_kappa),
  Bayesian_Dinucleotide = paste("kappa =", selected_dinucleotide_kappa)
)

final_metrics <- do.call(
  rbind,
  lapply(names(test_scores), function(model_name) {

    metrics <- calculate_metrics(
      labels = test$label,
      scores = test_scores[[model_name]]
    )

    data.frame(
      model = model_name,
      parameter = model_parameters[[model_name]],
      AUPRC = metrics$AUPRC,
      AUROC = metrics$AUROC
    )
  })
)

rownames(final_metrics) <- NULL

final_metrics <- final_metrics[
  order(-final_metrics$AUPRC),
]

print(final_metrics)


# SAVE
write.csv(
  final_metrics,
  file.path(output_dir, "final_test_metrics.csv"),
  row.names = FALSE
)

saveRDS(
  test_scores,
  file.path(output_dir, "final_test_scores.rds")
)

saveRDS(
  final_metrics,
  file.path(output_dir, "final_test_metrics.rds")
)

cat("\nResults saved in:\n")
cat(output_dir, "\n")

cat("\nFinal metrics:\n")
print(final_metrics)
