

# Bayesian PWM and Bayesian Dinucleotide Cross-Validation
#
# Purpose:
#   Evaluate different kappa values for both Bayesian models
#   using grouped, stratified 5-fold cross-validation.
#
# Models:
#   1. Bayesian PWM
#   2. Bayesian Dinucleotide
#
# Metrics:
#   - AUPRC
#   - AUROC
#
# IMPORTANT:
#   Only train.rds is used.
#   test.rds remains untouched.
#
# FIRST RUN:
#   Run a small pilot to verify that everything works.
#
# FULL RUN:
#   Change RUN_PILOT to FALSE.
# ============================================================


# Choose pilot or full experiment
RUN_PILOT <- FALSE

# TRUE:
#   50 training sequences, 1 repetition, 5 folds.
#
# FALSE:
#   Uses all configured sample sizes and repetitions.


# Check required packages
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
    "\nInstall the missing packages before continuing."
  )
}

message("Required packages are available.")


# Load configuration
cfg <- yaml::read_yaml("config/config.yaml")

# Convert background probabilities to a numeric vector.

cfg$background <- unlist(
  cfg$background,
  use.names = TRUE
)

message("Configuration loaded.")

# Load project functions in dependency order
source("R/sequence_utils.R")
source("R/pwm_model.R")
source("R/dinucleotide_model.R")
source("R/combined_model.R")
source("R/data_processing.R")
source("R/cross_validation.R")
source("R/model_evaluation.R")
source("R/fast_evaluation.R")

# Bayesian-specific functions
source("R/bayesian_models.R")
source("R/bayesian_cv.R")

message("Project functions loaded.")

# Check input files
train_path <- file.path(
  cfg$paths$splits,
  "train.rds"
)

prior_path <- file.path(
  cfg$paths$reference,
  paste0(cfg$jaspar$motif_id, ".jaspar")
)

if (!file.exists(train_path)) {
  stop("Training dataset not found: ", train_path)
}

if (!file.exists(prior_path)) {
  stop("JASPAR motif file not found: ", prior_path)
}

message("Required input files found.")

# Load and validate training data
train <- readRDS(train_path)
require_training(train)
validate_pairs(train, cfg)

message("Training dataset loaded and validated.")
message("Number of training sequences: ", nrow(train))

# Check Bayesian parameter grid
kappas <- unlist(
  cfg$shrinkage_kappa,
  use.names = FALSE
)

if (
  length(kappas) == 0 ||
  any(!is.finite(kappas)) ||
  any(kappas < 0)
) {
  stop("The configured kappa values are invalid.")
}

message("\nKappa values to evaluate:")

print(kappas)


# Configure pilot or full experiment
cfg_run <- cfg

if (RUN_PILOT) {

  cfg_run$evaluation$sizes <- 50

  cfg_run$evaluation$repetitions <- 1

  output_dir <- file.path(
    cfg$paths$comparison,
    "parameter_selection",
    "bayesian_pilot"
  )

  message("\nRunning BAYESIAN PILOT.")

} else {

  output_dir <- file.path(
    cfg$paths$comparison,
    "parameter_selection",
    "bayesian"
  )

  message("\nRunning FULL BAYESIAN CROSS-VALIDATION.")

}

dir.create(
  output_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

# Experiment settings
message("\nBAYESIAN CV SETTINGS")

message(
  "Sample sizes: ",
  paste(cfg_run$evaluation$sizes, collapse = ", ")
)

message(
  "Repetitions: ",
  cfg_run$evaluation$repetitions
)

message(
  "Folds: ",
  cfg_run$evaluation$folds
)

message(
  "Number of kappa values: ",
  length(kappas)
)

message(
  "Kappa values: ",
  paste(kappas, collapse = ", ")
)

message("Models: Bayesian PWM and Bayesian Dinucleotide")

message("Metrics: AUPRC and AUROC")

# Run Bayesian cross-validation
bayesian_results <- run_bayesian_cv(
  cfg = cfg_run,
  output_dir = output_dir
)

message("\nBayesian cross-validation completed.")

# Display returned results
if (!is.null(bayesian_results)) {

  message("\nReturned result names:")
  print(names(bayesian_results))

  if (is.list(bayesian_results)) {

    for (result_name in names(bayesian_results)) {

      message("\nResult: ", result_name)

      print(
        head(bayesian_results[[result_name]])
      )
    }
  }

} else {

  message(
    "The function did not return a visible results object. ",
    "Check the saved output files below."
  )
}

# List generated result files

message("\nGENERATED FILES")

generated_files <- list.files(
  output_dir,
  recursive = TRUE,
  full.names = TRUE
)

print(generated_files)

message("\nOutput directory: ", output_dir)


# Select the best kappa for each Bayesian model

# Load the Bayesian CV summary
bayesian_summary <- read.csv(
  "results/comparison/parameter_selection/bayesian/bayesian_summary.csv"
)

# Select the best kappa for each sample size and model.
# Primary criterion: highest mean AUPRC.
# Secondary criterion: highest mean AUROC.
# Final tie-breaker: smallest kappa.

bayesian_best_kappa <- do.call(
  rbind,
  lapply(
    split(
      bayesian_summary,
      interaction(
        bayesian_summary$sample_size,
        bayesian_summary$model,
        drop = TRUE
      )
    ),
    function(x) {

      x <- x[
        order(
          -x$mean_AUPRC,
          -x$mean_AUROC,
          x$kappa
        ),
      ]

      x[1, , drop = FALSE]
    }
  )
)

rownames(bayesian_best_kappa) <- NULL

# Display selected parameters
print(bayesian_best_kappa)

# Save selected parameters
write.csv(
  bayesian_best_kappa,
  "results/comparison/parameter_selection/bayesian/best_kappa_by_sample_size.csv",
  row.names = FALSE
)

cat("\nBest kappa values saved successfully.\n")

bayesian_best_kappa[
  bayesian_best_kappa$sample_size == 1000,
]

