
# FINAL INDEPENDENT TEST EVALUATION
#
# Purpose:
#   1. Fit all five selected models using the full training set.
#   2. Evaluate them using the untouched test set.
#   3. Calculate AUPRC and AUROC.
#   4. Save final metrics and fitted models.
#
# IMPORTANT:
#   The test set is used ONLY for final evaluation.
#   No parameter selection is performed using test data.
# ============================================================

# CHECK REQUIRED PACKAGES
required_packages <- c("yaml", "PRROC", "Biostrings")

missing_packages <- required_packages[
  !vapply(required_packages, requireNamespace,
          logical(1), quietly = TRUE)
]

if (length(missing_packages) > 0) {
  stop(
    "Missing packages: ",
    paste(missing_packages, collapse = ", ")
  )
}

library(yaml)
library(PRROC)
library(Biostrings)

# LOAD CONFIGURATION
cfg <- read_yaml("config/config.yaml")

# Convert the YAML background list into a numeric vector
cfg$background <- unlist(cfg$background, use.names = TRUE)

cat("\nConfiguration loaded.\n")

# LOAD PROJECT FUNCTIONS
source("R/sequence_utils.R")
source("R/pwm_model.R")
source("R/dinucleotide_model.R")
source("R/combined_model.R")
source("R/data_processing.R")
source("R/cross_validation.R")
source("R/model_evaluation.R")
source("R/fast_evaluation.R")
source("R/bayesian_models.R")

cat("Project functions loaded.\n")

# DEFINE INPUT AND OUTPUT PATHS
train_path <- file.path(
  cfg$paths$splits,
  "train.rds"
)

test_path <- file.path(
  cfg$paths$splits,
  "test.rds"
)

prior_path <- file.path(
  cfg$paths$reference,
  paste0(cfg$jaspar$motif_id, ".jaspar")
)

output_dir <- file.path(
  "results",
  "final_test_evaluation"
)

model_dir <- file.path(
  output_dir,
  "models"
)

dir.create(
  model_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

if (!file.exists(train_path)) {
  stop("Training dataset not found: ", train_path)
}

if (!file.exists(test_path)) {
  stop("Test dataset not found: ", test_path)
}

if (!file.exists(prior_path)) {
  stop("JASPAR prior not found: ", prior_path)
}

cat("Input files verified.\n")


# LOAD AND VALIDATE TRAINING DATA
train <- readRDS(train_path)

require_training(train)
validate_pairs(train, cfg)

cat("\nTraining data loaded and validated.\n")
cat("Training sequences:", nrow(train), "\n")

training_positives <- train[
  train$label == "positive",
]

cat(
  "Training positive sequences:",
  nrow(training_positives),
  "\n"
)

# LOAD JASPAR PRIOR
prior <- load_jaspar_pwm(
  prior_path,
  cfg$pwm_pseudocount
)

if (nrow(prior) != cfg$motif_length) {
  stop("JASPAR motif width does not match configuration.")
}

cat("\nJASPAR prior loaded:", cfg$jaspar$motif_id, "\n")


# FIT EMPIRICAL MODELS
cat("\nAligning training positive sequences...\n")

aligned <- fast_align_motifs(
  training_positives,
  prior,
  cfg$background,
  batch = cfg$evaluation$batch
)

# Store alignments using sequence IDs
aligned_sequences <- setNames(
  aligned$aligned_motif,
  aligned$sequence_id
)

cat(
  "Aligned training positives:",
  length(aligned_sequences),
  "\n"
)

cat("\nFitting empirical models...\n")

empirical_models <- fit_fast_models(
  training = train,
  aligned = aligned_sequences,
  cfg = cfg
)

cat("Empirical models fitted.\n")

saveRDS(
  empirical_models,
  file.path(model_dir, "empirical_models.rds")
)


# FIT BAYESIAN MODELS
# Selected using cross-validation at sample size 1000
selected_pwm_kappa <- 100
selected_dinucleotide_kappa <- 20

cat("\nFitting Bayesian models...\n")

bayesian_models <- fit_bayesian_training_models(
  cfg = cfg,
  pwm_kappa = selected_pwm_kappa,
  dinucleotide_kappa = selected_dinucleotide_kappa,
  output_dir = file.path(model_dir, "bayesian")
)

saveRDS(
  bayesian_models,
  file.path(model_dir, "bayesian_models.rds")
)

cat("Bayesian models fitted.\n")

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
  lambda_values = c(0.75),
  batch = cfg$evaluation$batch
)

# Extract scores for the three empirical approaches
test_scores <- list(
  PWM = empirical_scores[, "PWM"],
  Markov = empirical_scores[, "Markov"],
  Empirical_mixture = empirical_scores[, "lambda_0.75"]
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
  Empirical_mixture = "lambda = 0.75",
  Bayesian_PWM = "kappa = 100",
  Bayesian_Dinucleotide = "kappa = 20"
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
