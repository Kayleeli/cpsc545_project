
# Empirical PWM-Markov Mixture Cross-Validation
#
# Purpose:
#   Select the mixture weight (lambda) by evaluating
#   PWM and dinucleotide Markov models using grouped
#   stratified 5-fold cross-validation.
#
# Evaluation:
#   - Training sample sizes: 50, 100, 250, 500, 1000
#   - Repetitions: 20
#   - Folds: 5
#   - Lambda values: 0, 0.25, 0.50, 0.75, 1
#   - Metrics: AUPRC and AUROC
#
# Only train.rds is used.

source("R/sequence_utils.R")
source("R/pwm_model.R")
source("R/dinucleotide_model.R")
source("R/combined_model.R")
source("R/data_processing.R")
source("R/cross_validation.R")
source("R/model_evaluation.R")
source("R/fast_evaluation.R")
message("Project functions loaded.")


# Check and load required packages
required_packages <- c(
  "yaml",
  "PRROC",
  "Biostrings"
)

missing_packages <- required_packages[
  !vapply(
    required_packages,
    requireNamespace,
    logical(1),
    quietly = TRUE
  )
]

if (length(missing_packages) > 0) {
  stop(
    "Missing required packages: ",
    paste(missing_packages, collapse = ", "),
    "\nInstall them before running this script."
  )
}

message("Required packages are available.")


# Load project configuration
cfg <- yaml::read_yaml("config/config.yaml")

# Convert background probabilities from a YAML list
# into a named numeric vector.

cfg$background <- unlist(
  cfg$background,
  use.names = TRUE
)

message("Configuration loaded.")


# Check required input files

train_path <- file.path(
  cfg$paths$splits,
  "train.rds"
)

reference_path <- file.path(
  cfg$paths$reference,
  paste0(cfg$jaspar$motif_id, ".jaspar")
)

if (!file.exists(train_path)) {
  stop("Training dataset not found: ", train_path)
}

if (!file.exists(reference_path)) {
  stop("JASPAR reference motif not found: ", reference_path)
}

message("Required input files found.")


# Load and validate training data

train <- readRDS(train_path)
require_training(train)
validate_pairs(train, cfg)

message("Training dataset loaded and validated.")

message(
  "Training sequences: ",
  nrow(train)
)

print(table(train$label))

# Display experiment settings
message("\n EXPERIMENT SETTINGS")

message(
  "Training sample sizes: ",
  paste(cfg$evaluation$sizes, collapse = ", ")
)

message(
  "Repetitions: ",
  cfg$evaluation$repetitions
)

message(
  "Cross-validation folds: ",
  cfg$evaluation$folds
)

message(
  "Lambda values: ",
  paste(cfg$evaluation$lambda, collapse = ", ")
)

message("Primary metric: AUPRC")

message("Secondary metric: AUROC")

# Define output directory
output_dir <- file.path(
  cfg$paths$comparison,
  "parameter_selection",
  "empirical_mixture"
)

dir.create(
  output_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

message(
  "Results will be saved to: ",
  output_dir
)

# Run empirical mixture cross-validation
message("\nStarting empirical mixture cross-validation...\n")

fast_results <- run_fast_comparison(
  cfg = cfg,
  output_dir = output_dir,
  families = "combined"
)

message("\nEmpirical mixture cross-validation completed.")


# Extract and display summary results
mixture_summary <- fast_results$combined_summary
mixture_fold_metrics <- fast_results$combined_fold_metrics

message("\nMIXTURE CV SUMMARY")
print(mixture_summary)

message("\nFOLD-LEVEL RESULTS")
print(head(mixture_fold_metrics))


# Identify the best lambda for each sample size
# Selection criteria:
#   1. Highest mean AUPRC
#   2. Highest mean AUROC if AUPRC is tied
#   3. Smallest lambda if both metrics are tied

summary_groups <- split(
  mixture_summary,
  mixture_summary$sample_size
)

best_lambda_by_size <- do.call(
  rbind,
  lapply(summary_groups, function(x) {

    x <- x[
      order(
        -x$mean_AUPRC,
        -x$mean_AUROC,
        x$lambda
      ),
    ]

    x[1, , drop = FALSE]
  })
)

rownames(best_lambda_by_size) <- NULL
message("\nBEST LAMBDA BY SAMPLE SIZE")

print(best_lambda_by_size)

# Save selected lambda values
write.csv(
  best_lambda_by_size,
  file.path(
    output_dir,
    "best_lambda_by_sample_size.csv"
  ),
  row.names = FALSE
)

# Identify the best lambda at the largest sample size
largest_size <- max(mixture_summary$sample_size)

best_lambda_largest <- best_lambda_by_size[
  best_lambda_by_size$sample_size == largest_size,
  ,
  drop = FALSE
]

message(
  "\nBest lambda at the largest sample size (",
  largest_size,
  "):"
)

print(best_lambda_largest)

# Save
write.csv(
  mixture_summary,
  file.path(
    output_dir,
    "combined_summary.csv"
  ),
  row.names = FALSE
)

write.csv(
  mixture_fold_metrics,
  file.path(
    output_dir,
    "combined_fold_metrics.csv"
  ),
  row.names = FALSE
)

message("Output directory: ", output_dir)