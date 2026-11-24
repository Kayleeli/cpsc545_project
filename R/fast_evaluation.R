# encode all candidate motif positions on both strands as integer rows
# store forward candidates first, followed by their reverse complements
fast_candidates <- function(sequences, width) {
  if (!length(sequences) || anyNA(sequences) || any(!grepl("^[ACGT]+$", sequences)) ||
      length(unique(nchar(sequences))) != 1L || nchar(sequences[1L]) < width) {
    stop("Fast scoring requires equal-length canonical windows at least as long as the motif.")
  }
  bases <- c("A", "C", "G", "T")
  codes <- matrix(match(unlist(strsplit(sequences, "", fixed = TRUE)), bases),
    nrow = length(sequences), byrow = TRUE)
  offsets <- seq_len(ncol(codes) - width + 1L)
  forward <- vapply(seq_len(width), function(i) {
    as.vector(t(codes[, offsets + i - 1L, drop = FALSE]))
  }, integer(nrow(codes) * length(offsets)))
  dim(forward) <- c(nrow(codes) * length(offsets), width)
  rbind(forward, 5L - forward[, rev(seq_len(width)), drop = FALSE])
}

# score encoded candidates with pwm log odds against the background
fast_pwm_scores <- function(codes, pwm, background) {
  bases <- c("A", "C", "G", "T")
  log_odds <- log(sweep(pwm[, bases, drop = FALSE], 2L, background[bases], "/"))
  values <- log_odds[cbind(rep(seq_len(nrow(pwm)), each = nrow(codes)), as.vector(codes))]
  rowSums(matrix(values, nrow(codes), nrow(pwm)))
}

# score the first base and conditional transitions against the background
fast_markov_scores <- function(codes, initial_probs, transition_probs, background) {
  bases <- c("A", "C", "G", "T")
  transitions <- transition_probs[, bases, bases, drop = FALSE]
  log_odds <- log(sweep(transitions, 3L, background[bases], "/"))
  values <- vapply(seq_len(ncol(codes) - 1L), function(i) {
    log_odds[cbind(i, codes[, i], codes[, i + 1L])]
  }, numeric(nrow(codes)))
  initial <- log(initial_probs[bases] / background[bases])
  unname(initial[codes[, 1L]]) + rowSums(values)
}

# mix model likelihoods using a stable log sum
# lambda is the pwm weight and one minus lambda is the markov weight
fast_mixture_scores <- function(pwm_scores, markov_scores, lambda) {
  if (lambda == 0) return(markov_scores)
  if (lambda == 1) return(pwm_scores)
  pwm_component <- log(lambda) + pwm_scores
  markov_component <- log1p(-lambda) + markov_scores
  top <- pmax(pwm_component, markov_component)
  scores <- top
  finite <- is.finite(top)
  scores[finite] <- top[finite] + log(exp(pwm_component[finite] - top[finite]) +
    exp(markov_component[finite] - top[finite]))
  scores
}

# reuse encoded candidates for pwm, markov and mixture scoring
# return the best score over both strands and all positions per window
fast_model_scores <- function(sequences, pwm, background, initial_probs, transition_probs,
  lambda_values = c(0, 0.25, 0.5, 0.75, 1), batch = 128L) {
  lambda_values <- unlist(lambda_values, use.names = FALSE)
  if (!whole(batch, 1L) || !length(sequences) || any(!is.finite(lambda_values)) ||
      any(lambda_values < 0 | lambda_values > 1) || nrow(pwm) != dim(transition_probs)[1L] + 1L) {
    stop("Invalid batch, mixture grid or model widths.")
  }
  output <- matrix(NA_real_, length(sequences), 2L + length(lambda_values))
  for (start in seq.int(1L, length(sequences), by = batch)) {
    ids <- seq.int(start, min(start + batch - 1L, length(sequences)))
    windows <- toupper(sequences[ids])
    codes <- fast_candidates(windows, nrow(pwm))
    offsets <- nchar(windows[1L]) - nrow(pwm) + 1L
    n <- length(ids) * offsets
    # take the best strand score at each position, then the best position per window
    reduce <- function(scores) {
      apply(matrix(pmax(scores[seq_len(n)], scores[n + seq_len(n)]), nrow = offsets), 2L, max)
    }
    p <- fast_pwm_scores(codes, pwm, background)
    m <- fast_markov_scores(codes, initial_probs, transition_probs, background)
    output[ids, 1L] <- reduce(p)
    output[ids, 2L] <- reduce(m)
    for (i in seq_along(lambda_values)) {
      output[ids, i + 2L] <- reduce(fast_mixture_scores(p, m, lambda_values[i]))
    }
  }
  mixture_names <- if (length(lambda_values)) paste0("lambda_", lambda_values) else character()
  colnames(output) <- c("PWM", "Markov", mixture_names)
  output
}

# align positive windows to the fixed reference motif in batches
# keep the original leftmost position and forward strand tie preference
fast_align_motifs <- function(data, pwm, background, batch = 128L) {
  if (!nrow(data) || any(data$label != "positive") || !whole(batch, 1L)) {
    stop("Fast alignment requires positive training rows and a positive batch size.")
  }
  aligned <- character(nrow(data))
  for (start in seq.int(1L, nrow(data), by = batch)) {
    ids <- seq.int(start, min(start + batch - 1L, nrow(data)))
    windows <- toupper(data$sequence[ids])
    codes <- fast_candidates(windows, nrow(pwm))
    offsets <- nchar(windows[1L]) - nrow(pwm) + 1L
    n <- length(ids) * offsets
    scores <- fast_pwm_scores(codes, pwm, background)
    for (j in seq_along(ids)) {
      span <- (j - 1L) * offsets + seq_len(offsets)
      best <- which.max(as.vector(rbind(scores[span], scores[n + span])))
      position <- (best + 1L) %/% 2L
      instance <- substr(windows[j], position, position + nrow(pwm) - 1L)
      if (best %% 2L == 0L) instance <- reverse_complement(instance)
      aligned[ids[j]] <- instance
    }
  }
  data$aligned_motif <- aligned
  data
}

# give identical sequences and reverse complements the same group id
fast_sequence_groups <- function(data) {
  reverse <- as.character(Biostrings::reverseComplement(Biostrings::DNAStringSet(data$sequence)))
  canonical <- pmin(data$sequence, reverse)
  setNames(match(canonical, unique(canonical)), data$sequence_id)
}

# reject overlap between training and validation ids, pairs and groups
# also reject shared sequences, including reverse complements
validate_fast_fold <- function(training, validation, sequence_groups = NULL) {
  require_training(training)
  require_training(validation)
  for (field in c("sequence_id", "pair_id", "cv_group")) {
    if (!field %in% names(training) || !field %in% names(validation) ||
        anyNA(training[[field]]) || anyNA(validation[[field]]) ||
        length(intersect(training[[field]], validation[[field]]))) {
      stop("Training and validation share or lack ", field, ".")
    }
  }
  if (is.null(sequence_groups)) sequence_groups <- fast_sequence_groups(rbind(training, validation))
  training_groups <- sequence_groups[training$sequence_id]
  validation_groups <- sequence_groups[validation$sequence_id]
  if (anyNA(c(training_groups, validation_groups)) || length(intersect(training_groups, validation_groups))) {
    stop("Training and validation share duplicate sequences or lack sequence-group identifiers.")
  }
  invisible(TRUE)
}

# fit empirical models using only this fold's positive training motifs
# look up their cached alignments by sequence id
fit_fast_models <- function(training, aligned, cfg) {
  require_training(training)
  ids <- training$sequence_id[training$label == "positive"]
  if (!length(ids) || anyDuplicated(ids) || is.null(names(aligned)) ||
      anyDuplicated(names(aligned)) || anyNA(match(ids, names(aligned)))) {
    stop("Fitting requires unique training-positive identifiers with cached alignments.")
  }
  instances <- unname(aligned[ids])
  list(pwm = estimate_pwm_probs(count_motifs(instances), cfg$pwm_pseudocount),
    initial = estimate_initial_probs(instances, cfg$dinucleotide_pseudocount),
    transitions = estimate_transition_probs(count_dinucleotide_transitions(instances), cfg$dinucleotide_pseudocount))
}

# compare empirical models using grouped cv within the training set
# reuse fixed reference alignments and keep the final test set separate
run_fast_comparison <- function(cfg, output_dir = file.path(cfg$paths$comparison, "fast"),
  families = c("baseline", "combined")) {
  if (!length(families) || any(!families %in% c("baseline", "combined"))) {
    stop("Comparison families must be baseline, combined or both.")
  }
  started <- proc.time()[["elapsed"]]
  train_path <- file.path(cfg$paths$splits, "train.rds")
  reference_path <- file.path(cfg$paths$reference, paste0(cfg$jaspar$motif_id, ".jaspar"))
  train <- readRDS(train_path)
  validate_pairs(train, cfg)
  require_training(train)
  sequence_groups <- fast_sequence_groups(train)
  reference_md5 <- unname(tools::md5sum(reference_path))
  if (!is.null(cfg$jaspar$md5) && !identical(reference_md5, cfg$jaspar$md5)) {
    stop("Reference motif checksum differs from the prespecified configuration.")
  }
  reference <- load_jaspar_pwm(reference_path, cfg$pwm_pseudocount)
  background <- unlist(cfg$background)
  positive <- train[train$label == "positive", ]
  cached <- fast_align_motifs(positive, reference, background, cfg$evaluation$batch)
  aligned <- setNames(cached$aligned_motif, cached$sequence_id)
  records <- list()
  index <- 0L
  lambda_values <- if ("combined" %in% families) unlist(cfg$evaluation$lambda, use.names = FALSE) else numeric()
  for (size in cfg$evaluation$sizes) {
    for (repetition in seq_len(cfg$evaluation$repetitions)) {
      sample_seed <- cfg$seed + size * 1000L + repetition
      sample <- sample_training_groups(train, size, sample_seed)
      folds <- assign_cv_folds(sample, cfg$evaluation$folds, sample_seed + 100000L)
      for (fold in seq_len(cfg$evaluation$folds)) {
        training <- sample[folds != fold, ]
        validation <- sample[folds == fold, ]
        validate_fast_fold(training, validation, sequence_groups)
        models <- fit_fast_models(training, aligned, cfg)
        scores <- fast_model_scores(validation$sequence, models$pwm, background, models$initial, models$transitions,
          lambda_values, cfg$evaluation$batch)
        model_indices <- if ("baseline" %in% families) seq_len(ncol(scores)) else seq.int(3L, ncol(scores))
        for (i in model_indices) {
          index <- index + 1L
          records[[index]] <- data.frame(sample_size = size, repetition, fold,
            model = c("PWM", "Markov", rep("Combined", length(lambda_values)))[i],
            lambda = c(NA_real_, NA_real_, lambda_values)[i],
            calculate_metrics(validation$label, scores[, i]),
            n_training = sum(training$label == "positive"), n_validation = nrow(validation))
        }
      }
      message("sample size ", size, ", repetition ", repetition, " completed")
    }
  }
  results <- do.call(rbind, records)
  baseline <- results[results$model != "Combined", setdiff(names(results), "lambda")]
  combined <- results[results$model == "Combined", ]
  # summarize fold metrics for each sample size and model setting
  summarize <- function(data, fields) {
    groups <- unique(data[fields])
    do.call(rbind, lapply(seq_len(nrow(groups)), function(i) {
      selected <- rep(TRUE, nrow(data))
      for (field in fields) selected <- selected & data[[field]] == groups[[field]][i]
      x <- data[selected, ]
      data.frame(groups[i, , drop = FALSE], mean_AUPRC = mean(x$AUPRC), sd_AUPRC = sd(x$AUPRC),
        mean_AUROC = mean(x$AUROC), sd_AUROC = sd(x$AUROC))
    }))
  }
  tables <- list()
  if ("baseline" %in% families) {
    tables <- c(tables, list(all_fold_metrics = baseline, pwm_metrics = baseline[baseline$model == "PWM", ],
      markov_metrics = baseline[baseline$model == "Markov", ],
      comparison_summary = summarize(baseline, c("sample_size", "model"))))
  }
  if ("combined" %in% families) {
    tables <- c(tables, list(combined_fold_metrics = combined,
      combined_summary = summarize(combined, c("sample_size", "lambda"))))
  }
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  for (name in names(tables)) write.csv(tables[[name]], file.path(output_dir, paste0(name, ".csv")), row.names = FALSE)
  elapsed <- proc.time()[["elapsed"]] - started
  message("fast comparison completed in ", round(elapsed, 2), " seconds; outputs: ", output_dir)
  invisible(tables)
}
