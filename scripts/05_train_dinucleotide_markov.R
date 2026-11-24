
# train position-specific markov model using positive training sequences

# load required functions
source("R/data_processing.R")
source("R/sequence_utils.R")
source("R/dinucleotide_model.R")

# load configuration
cfg <- read_config(Sys.getenv("CTCF_CONFIG", "config/config.yaml"))

# load aligned positive motifs from script 04
aligned_train <- readRDS(
    file.path(cfg$paths$models, "aligned_train.rds")
)

# extract aligned motifs
aligned_motifs <- aligned_train$aligned_motif

if (length(aligned_motifs) == 0) {
    stop("No aligned motifs found.")
}

# count nucleotide transitions
transition_counts <- count_dinucleotide_transitions(
    aligned_motifs
)

# estimate transition probabilities
transition_probs <- estimate_transition_probs(
    transition_counts,
    pseudocount = cfg$dinucleotide_pseudocount
)

# estimate initial nucleotide probabilities
initial_probs <- estimate_initial_probs(
    aligned_motifs,
    pseudocount = cfg$dinucleotide_pseudocount
)

# create markov model object
markov_model <- list(
    initial_probs = initial_probs,
    transition_probs = transition_probs,
    counts = transition_counts,
    n_training = length(aligned_motifs),
    motif_length = nchar(aligned_motifs[1])
)

# create model output directory
dir.create(
    cfg$paths$models,
    recursive = TRUE,
    showWarnings = FALSE
)

# save trained markov model
saveRDS(
    markov_model,
    file.path(cfg$paths$models, "dinuc_markov_model.rds")
)

cat("Markov model training completed successfully.\n")
cat("Positive sequences:", length(aligned_motifs), "\n")
cat("Motif length:", markov_model$motif_length, "\n")
cat("Model saved to:",
    file.path(cfg$paths$models, "dinuc_markov_model.rds"), "\n")

