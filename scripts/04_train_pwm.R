
# Train empirical PWM model using positive training sequences

# Load required functions
source("R/data_processing.R")
source("R/sequence_utils.R")
source("R/pwm_model.R")

# Load configuration
cfg <- read_config(Sys.getenv("CTCF_CONFIG", "config/config.yaml"))

# Load training data
train <- readRDS(file.path(cfg$paths$splits, "train.rds"))

# Extract positive sequences only
train_positive <- train[train$label == "positive", ]

if (nrow(train_positive) == 0) {
    stop("No positive training sequences found.")
}

# Load JASPAR reference PWM
jaspar_pwm <- load_jaspar_pwm(
    file.path(cfg$paths$reference, "MA0139.1.jaspar"),
    pseudocount = cfg$pwm_pseudocount
)

# Define background probabilities
background <- unlist(cfg$background)

# Align positive sequences using JASPAR PWM
aligned_train <- align_motifs(
    train_positive,
    jaspar_pwm,
    background
)

# Count aligned motifs
pwm_counts <- count_motifs(
    aligned_train$aligned_motif
)

# Estimate empirical PWM
trained_pwm <- estimate_pwm_probs(
    pwm_counts,
    pseudocount = cfg$pwm_pseudocount
)

# Create model output directory
dir.create(
    cfg$paths$models,
    recursive = TRUE,
    showWarnings = FALSE
)

# Save trained PWM
pwm_model <- list(
    pwm = trained_pwm,
    counts = pwm_counts,
    jaspar_pwm = jaspar_pwm,
    n_training = nrow(train_positive),
    motif_length = nrow(trained_pwm)
)

saveRDS(
    pwm_model,
    file.path(cfg$paths$models, "pwm_model.rds")
)

# Save aligned training sequences separately
saveRDS(
    aligned_train,
    file.path(cfg$paths$models, "aligned_train.rds")
)

cat("PWM training completed successfully.\n")
cat("Positive sequences:", nrow(train_positive), "\n")
cat("Motif length:", nrow(trained_pwm), "\n")
cat("Model saved to:", file.path(cfg$paths$models, "pwm_model.rds"), "\n")
