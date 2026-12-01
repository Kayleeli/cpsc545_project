run_dir <- Sys.getenv("CTCF_RUN_DIR")
if (!nzchar(run_dir)) stop("set CTCF_RUN_DIR to a fresh run directory")
cv_dir <- file.path(run_dir, "cv", "full_data")
library(yaml)
library(PRROC)
library(Biostrings)

# LOAD CONFIGURATION
cfg <- read_yaml(Sys.getenv("CTCF_CONFIG", "config/config.yaml"))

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

output_dir <- file.path(run_dir, "full_data")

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


