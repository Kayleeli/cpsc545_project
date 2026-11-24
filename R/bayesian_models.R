# combine observed counts, symmetric smoothing and the fixed motif prior
# normalize each row to get posterior mean probabilities
bayesian_posterior_rows <- function(counts, prior, kappa, pseudocount) {
  bases <- c("A", "C", "G", "T")
  if (length(kappa) != 1L || !is.numeric(kappa) || !is.finite(kappa) || kappa < 0 ||
      length(pseudocount) != 1L || !is.numeric(pseudocount) ||
      !is.finite(pseudocount) || pseudocount <= 0) {
    stop("use a finite non-negative kappa and a positive pseudocount")
  }
  # check that a count or prior matrix has four finite non-negative base columns
  valid <- function(x) is.matrix(x) && is.numeric(x) && nrow(x) > 0L && ncol(x) == 4L &&
    setequal(colnames(x), bases) && all(is.finite(x)) && all(x >= 0)
  if (!valid(counts) || !valid(prior) || nrow(counts) != nrow(prior) ||
      any(abs(rowSums(prior) - 1) > 1e-10)) {
    stop("counts and prior must be matching four-column matrices with normalized prior rows")
  }
  counts <- counts[, bases, drop = FALSE]
  prior <- prior[, bases, drop = FALSE]
  if (kappa == 0) {
    adjusted <- counts + pseudocount
    if (all(is.finite(adjusted)) && all(is.finite(rowSums(adjusted)))) {
      return(adjusted / rowSums(adjusted))
    }
  }
  # scale before adding to avoid overflow with very large prior strengths
  scale <- pmax(apply(counts, 1L, max), pseudocount, kappa)
  adjusted <- counts / scale + pseudocount / scale + prior * (kappa / scale)
  adjusted / rowSums(adjusted)
}

# check aligned training motifs and count bases at each position
bayesian_training_counts <- function(sequences, prior) {
  if (!is.character(sequences) || !length(sequences) || anyNA(sequences) ||
      !is.null(dim(sequences)) || !is.matrix(prior) || nrow(prior) < 2L) {
    stop("supply aligned training instances and a prior at least two positions long")
  }
  sequences <- toupper(sequences)
  if (any(nchar(sequences) != nrow(prior)) || any(!grepl("^[ACGT]+$", sequences))) {
    stop("training instances must match the prior width and contain only acgt")
  }
  count_motifs(sequences)
}

# check the background probabilities and put them in acgt order
bayesian_background <- function(background) {
  bases <- c("A", "C", "G", "T")
  if (!is.numeric(background) || length(background) != 4L || !setequal(names(background), bases) ||
      any(!is.finite(background)) || any(background <= 0) || abs(sum(background) - 1) > 1e-10) {
    stop("background must contain four named positive probabilities summing to one")
  }
  background[bases]
}

# keep the old smoothing and add jaspar mass on top
fit_bayesian_pwm <- function(sequences, prior, kappa, pseudocount = 1,
  background = c(A = 0.25, C = 0.25, G = 0.25, T = 0.25)) {
  counts <- bayesian_training_counts(sequences, prior)
  pwm <- bayesian_posterior_rows(counts, prior, kappa, pseudocount)
  structure(list(pwm = pwm, counts = counts, prior = prior[, colnames(pwm), drop = FALSE],
    kappa = kappa, pseudocount = pseudocount, background = bayesian_background(background),
    motif_length = nrow(pwm), n_training = length(sequences)), class = "bayesian_pwm")
}

# shrink the first base and each transition row toward the motif prior
# every previous base shares the next position's prior probabilities
bayesian_dinucleotide_probabilities <- function(nucleotide_counts, counts, prior, kappa, pseudocount) {
  bases <- c("A", "C", "G", "T")
  if (!is.array(counts) || length(dim(counts)) != 3L ||
      !identical(dim(counts), c(nrow(prior) - 1L, 4L, 4L)) ||
      !setequal(dimnames(counts)[[2L]], bases) || !setequal(dimnames(counts)[[3L]], bases)) {
    stop("transition counts must match the prior width and have named acgt axes")
  }
  prior <- prior[, bases, drop = FALSE]
  counts <- counts[, bases, bases, drop = FALSE]
  initial_counts <- nucleotide_counts[1L, , drop = FALSE]
  initial <- bayesian_posterior_rows(initial_counts, prior[1L, , drop = FALSE], kappa, pseudocount)
  # flatten transitions so each row has four possible next bases
  # repeat the next-position prior in the same order, then restore the array
  rows <- matrix(counts, nrow = dim(counts)[1L] * 4L,
    ncol = 4L, dimnames = list(NULL, bases))
  next_prior <- prior[rep(seq.int(2L, nrow(prior)), times = 4L), , drop = FALSE]
  posterior <- bayesian_posterior_rows(rows, next_prior, kappa, pseudocount)
  transitions <- array(posterior, dim = dim(counts), dimnames = dimnames(counts))
  list(initial_probs = setNames(as.numeric(initial[1L, ]), bases), transition_probs = transitions)
}

# use the next position's prior for every previous-base row
fit_bayesian_dinucleotide <- function(sequences, prior, kappa, pseudocount = 0.5,
  background = c(A = 0.25, C = 0.25, G = 0.25, T = 0.25)) {
  nucleotide_counts <- bayesian_training_counts(sequences, prior)
  bases <- c("A", "C", "G", "T")
  prior <- prior[, bases, drop = FALSE]
  counts <- count_dinucleotide_transitions(toupper(sequences))
  probabilities <- bayesian_dinucleotide_probabilities(nucleotide_counts, counts, prior, kappa, pseudocount)
  structure(list(initial_probs = probabilities$initial_probs, transition_probs = probabilities$transition_probs,
    initial_counts = setNames(as.numeric(nucleotide_counts[1L, ]), bases),
    counts = counts, prior = prior, kappa = kappa, pseudocount = pseudocount,
    background = bayesian_background(background), motif_length = nrow(prior), n_training = length(sequences)),
    class = "bayesian_dinucleotide")
}

# scan both strands in small batches and return the best score per window
score_bayesian_model <- function(sequences, model, batch = 128L) {
  if (!inherits(model, "bayesian_pwm") && !inherits(model, "bayesian_dinucleotide")) {
    stop("supply a fitted bayesian pwm or dinucleotide model")
  }
  if (!is.character(sequences) || anyNA(sequences) || !is.null(dim(sequences)) || !whole(batch, 1L)) {
    stop("supply character windows and a positive batch size")
  }
  if (!length(sequences)) return(setNames(numeric(), names(sequences)))
  if (length(unique(nchar(sequences))) != 1L) stop("use equal-length windows for batched scoring")
  scores <- numeric(length(sequences))
  for (start in seq.int(1L, length(sequences), by = batch)) {
    ids <- seq.int(start, min(start + batch - 1L, length(sequences)))
    windows <- toupper(sequences[ids])
    codes <- fast_candidates(windows, model$motif_length)
    candidate_scores <- if (inherits(model, "bayesian_pwm")) {
      fast_pwm_scores(codes, model$pwm, model$background)
    } else {
      fast_markov_scores(codes, model$initial_probs, model$transition_probs, model$background)
    }
    offsets <- nchar(windows[1L]) - model$motif_length + 1L
    n <- length(ids) * offsets
    scores[ids] <- apply(
      matrix(pmax(candidate_scores[seq_len(n)], candidate_scores[n + seq_len(n)]),
        nrow = offsets),
      2L, max)
  }
  setNames(scores, names(sequences))
}

# fit and save both models using training positives and supplied strengths
# choose these strengths with training cv before running this step
fit_bayesian_training_models <- function(cfg, pwm_kappa, dinucleotide_kappa,
  output_dir = file.path(cfg$paths$models, "bayesian")) {
  train_path <- file.path(cfg$paths$splits, "train.rds")
  prior_path <- file.path(cfg$paths$reference, paste0(cfg$jaspar$motif_id, ".jaspar"))
  train <- readRDS(train_path)
  require_training(train)
  validate_pairs(train, cfg)
  prior_md5 <- unname(tools::md5sum(prior_path))
  if (!is.null(cfg$jaspar$md5) && !identical(prior_md5, cfg$jaspar$md5)) {
    stop("the prior checksum differs from the prespecified motif")
  }
  prior <- load_jaspar_pwm(prior_path, cfg$pwm_pseudocount)
  if (nrow(prior) != cfg$motif_length) stop("the prior width differs from the configured motif length")
  background <- bayesian_background(unlist(cfg$background))
  positive <- train[train$label == "positive", ]
  aligned <- fast_align_motifs(positive, prior, background, cfg$evaluation$batch)$aligned_motif
  models <- list(pwm = fit_bayesian_pwm(aligned, prior, pwm_kappa, cfg$pwm_pseudocount, background),
    dinucleotide = fit_bayesian_dinucleotide(aligned, prior, dinucleotide_kappa,
      cfg$dinucleotide_pseudocount, background))
  provenance <- list(train_md5 = unname(tools::md5sum(train_path)), prior_md5 = prior_md5,
    motif_id = cfg$jaspar$motif_id, training_ids = positive$sequence_id)
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  for (name in names(models)) {
    models[[name]]$provenance <- provenance
    saveRDS(models[[name]], file.path(output_dir, paste0("bayesian_", name, "_model.rds")))
  }
  message("saved both bayesian models from ", length(aligned), " training positives in ", output_dir)
  invisible(models)
}
