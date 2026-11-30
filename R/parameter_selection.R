
# extracting the candidate values from the config
validate_parameter_grids <- function(cfg) {

  kappas <- unlist(cfg$shrinkage_kappa, use.names = FALSE)
  lambdas <- unlist(cfg$evaluation$lambda, use.names = FALSE)

  # Check the Bayesian shrinkage strengths
  if (!is.numeric(kappas) || !length(kappas) ||
      any(!is.finite(kappas)) || any(kappas < 0) ||
      anyDuplicated(kappas)) {
    stop("Invalid shrinkage_kappa grid.")
  }

  # Check the mixture weights
  if (!is.numeric(lambdas) || !length(lambdas) ||
      any(!is.finite(lambdas)) ||
      any(lambdas < 0 | lambdas > 1) ||
      anyDuplicated(lambdas)) {
    stop("Invalid mixture lambda grid.")
  }

  list(
    kappas = kappas,
    lambdas = lambdas
  )
}


# Prepare training data and motif alignments for parameter selection
prepare_parameter_selection <- function(data, prior, cfg) {

  # Validate the candidate parameter grids
  grids <- validate_parameter_grids(cfg)

  # Keep only the training partition
  training <- data[data$split == "train", ]

  # Validate matched pairs and genomic overlap groups
  validate_pairs(training, cfg)

  # Check that training data contain both classes
  if (!all(c("positive", "negative") %in% training$label)) {
    stop("Training data must contain positive and negative sequences.")
  }

  # Align positive sequences to the external JASPAR motif
  positives <- training[training$label == "positive", ]

  aligned <- fast_align_motifs(
    positives,
    prior,
    cfg$background,
    batch = cfg$evaluation$batch
  )

  # Store aligned sequences by their unique identifiers
  aligned_sequences <- setNames(
    aligned$aligned_motif,
    aligned$sequence_id
    )

  list(
    training = training,
    aligned = aligned_sequences,
    grids = grids
  )
}
