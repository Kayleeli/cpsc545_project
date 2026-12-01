
# train empirical pwm model using positive training sequences

# load required functions
source("R/data_processing.R")
source("R/sequence_utils.R")
source("R/pwm_model.R")

# load configuration
cfg <- read_config(Sys.getenv("CTCF_CONFIG", "config/config.yaml"))

# load training data
train <- readRDS(file.path(cfg$paths$splits, "train.rds"))

# extract positive sequences only
train_positive <- train[train$label == "positive", ]

if (nrow(train_positive) == 0) {
    stop("No positive training sequences found.")
}

# load jaspar reference pwm
jaspar_pwm <- load_jaspar_pwm(
    file.path(cfg$paths$reference, "MA0139.1.jaspar"),
    pseudocount = cfg$pwm_pseudocount
)

# define background probabilities
background <- unlist(cfg$background)

# align positive sequences using jaspar pwm
aligned_train <- align_motifs(
    train_positive,
    jaspar_pwm,
    background
)

# count aligned motifs
pwm_counts <- count_motifs(
    aligned_train$aligned_motif
)

# estimate empirical pwm
trained_pwm <- estimate_pwm_probs(
    pwm_counts,
    pseudocount = cfg$pwm_pseudocount
)

# create model output directory
dir.create(
    cfg$paths$models,
    recursive = TRUE,
    showWarnings = FALSE
)

# save trained pwm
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

# save aligned training sequences separately
saveRDS(
    aligned_train,
    file.path(cfg$paths$models, "aligned_train.rds")
)

cat("PWM training completed successfully.\n")
cat("Positive sequences:", nrow(train_positive), "\n")
cat("Motif length:", nrow(trained_pwm), "\n")
cat("Model saved to:", file.path(cfg$paths$models, "pwm_model.rds"), "\n")
