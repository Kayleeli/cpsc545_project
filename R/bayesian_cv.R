# count motifs from this fold's training positives once
# reuse those counts to fit both models at every shrinkage strength
fit_bayesian_cv_grid <- function(training, aligned, prior, cfg, kappas) {
  require_training(training)
  ids <- training$sequence_id[training$label == "positive"]
  if (!length(ids) || anyDuplicated(ids) || is.null(names(aligned)) ||
      anyDuplicated(names(aligned)) || anyNA(match(ids, names(aligned)))) {
    stop("the grid needs unique training-positive ids with cached alignments")
  }
  instances <- unname(aligned[ids])
  counts <- bayesian_training_counts(instances, prior)
  transitions <- count_dinucleotide_transitions(instances)
  models <- list()
  for (kappa in kappas) {
    models[[length(models) + 1L]] <- list(model = "BayesianPWM", kappa = kappa,
      pwm = bayesian_posterior_rows(counts, prior, kappa, cfg$pwm_pseudocount))
    probabilities <- bayesian_dinucleotide_probabilities(counts, transitions, prior, kappa, cfg$dinucleotide_pseudocount)
    models[[length(models) + 1L]] <- c(list(model = "BayesianDinucleotide", kappa = kappa), probabilities)
  }
  models
}

# encode each batch once and score every fitted model
# keep the best score across positions and both strands for each window
score_bayesian_cv_grid <- function(sequences, models, background, width, batch = 128L) {
  if (!length(models) || !length(sequences) || !whole(batch, 1L)) stop("supply models, windows and a positive batch size")
  output <- matrix(NA_real_, length(sequences), length(models))
  for (start in seq.int(1L, length(sequences), by = batch)) {
    ids <- seq.int(start, min(start + batch - 1L, length(sequences)))
    windows <- toupper(sequences[ids])
    codes <- fast_candidates(windows, width)
    offsets <- nchar(windows[1L]) - width + 1L
    n <- length(ids) * offsets
    for (i in seq_along(models)) {
      model <- models[[i]]
      scores <- if (model$model == "BayesianPWM")
        fast_pwm_scores(codes, model$pwm, background) else {
        fast_markov_scores(codes, model$initial_probs, model$transition_probs, background)
      }
      output[ids, i] <- apply(
        matrix(pmax(scores[seq_len(n)], scores[n + seq_len(n)]), nrow = offsets),
        2L, max)
    }
  }
  output
}

# copy the configuration with portable paths for the saved run record
# keep the original configuration unchanged for reading and writing files
bayesian_manifest_config <- function(cfg, layout = yaml::read_yaml("config/config.yaml")) {
  # keep relative paths and replace machine-specific paths with the repo layout
  portable <- function(path, fallback) {
    if (!is.character(path) || length(path) != 1L || is.na(path) || !nzchar(path)) {
      stop("manifest paths need a single non-empty string")
    }
    path <- gsub("\\\\", "/", path)
    if (grepl("^([A-Za-z]:|/|~)|(^|/)\\.\\.(/|$)", path)) {
      if (is.null(fallback)) stop("add a repository-relative location for this manifest path")
      return(fallback)
    }
    sub("^\\./", "", path)
  }
  clean <- cfg
  for (name in names(clean$paths)) clean$paths[[name]] <- portable(cfg$paths[[name]], layout$paths[[name]])
  fasta_name <- basename(gsub("\\\\", "/", cfg$genome$fasta))
  clean$genome$fasta <- portable(cfg$genome$fasta, file.path(clean$paths$reference, fasta_name))
  clean
}

# compare both bayesian models using grouped folds from the training set
# fit each fold separately and save metrics without opening the final test set
run_bayesian_cv <- function(cfg, output_dir = cfg$paths$comparison) {
  started <- proc.time()[["elapsed"]]
  kappas <- unlist(cfg$shrinkage_kappa, use.names = FALSE)
  if (!length(kappas) || !is.numeric(kappas) || any(!is.finite(kappas)) || any(kappas < 0) || anyDuplicated(kappas)) {
    stop("shrinkage_kappa must be a non-empty grid of unique finite non-negative strengths")
  }
  manifest_config <- bayesian_manifest_config(cfg)
  train_path <- file.path(cfg$paths$splits, "train.rds")
  prior_path <- file.path(cfg$paths$reference, paste0(cfg$jaspar$motif_id, ".jaspar"))
  train <- readRDS(train_path)
  require_training(train)
  validate_pairs(train, cfg)
  prior_md5 <- unname(tools::md5sum(prior_path))
  if (!is.null(cfg$jaspar$md5) && !identical(prior_md5, cfg$jaspar$md5)) stop("the prior checksum differs from the fixed motif")
  prior <- load_jaspar_pwm(prior_path, cfg$pwm_pseudocount)
  if (nrow(prior) != cfg$motif_length) stop("the prior width differs from the configured motif length")
  background <- bayesian_background(unlist(cfg$background))
  positive <- train[train$label == "positive", ]
  cached <- fast_align_motifs(positive, prior, background, cfg$evaluation$batch)
  aligned <- setNames(cached$aligned_motif, cached$sequence_id)
  sequence_groups <- fast_sequence_groups(train)
  records <- list()
  index <- 0L
  # use the same subsamples and fold seeds as the empirical model comparison
  # fit on each training fold and score only its held-out validation rows
  for (size in cfg$evaluation$sizes) {
    for (repetition in seq_len(cfg$evaluation$repetitions)) {
      seed <- cfg$seed + size * 1000L + repetition
      sample <- sample_training_groups(train, size, seed)
      folds <- assign_cv_folds(sample, cfg$evaluation$folds, seed + 100000L)
      for (fold in seq_len(cfg$evaluation$folds)) {
        training <- sample[folds != fold, ]
        validation <- sample[folds == fold, ]
        validate_fast_fold(training, validation, sequence_groups)
        models <- fit_bayesian_cv_grid(training, aligned, prior, cfg, kappas)
        scores <- score_bayesian_cv_grid(validation$sequence, models, background, nrow(prior), cfg$evaluation$batch)
        for (i in seq_along(models)) {
          index <- index + 1L
          records[[index]] <- data.frame(sample_size = size, repetition, fold,
            model = models[[i]]$model, kappa = models[[i]]$kappa,
            calculate_metrics(validation$label, scores[, i]),
            n_training = sum(training$label == "positive"), n_validation = nrow(validation))
        }
      }
      message("bayesian cv: size ", size, ", repetition ", repetition, " done")
    }
  }
  # summarize cv scores by sample size, model and prior strength
  # these tables describe training cv rather than final test performance
  results <- do.call(rbind, records)
  groups <- unique(results[c("sample_size", "model", "kappa")])
  summary <- do.call(rbind, lapply(seq_len(nrow(groups)), function(i) {
    group <- groups[i, ]
    x <- results[results$sample_size == group$sample_size & results$model == group$model & results$kappa == group$kappa, ]
    data.frame(group, mean_AUPRC = mean(x$AUPRC), sd_AUPRC = sd(x$AUPRC),
      mean_AUROC = mean(x$AUROC), sd_AUROC = sd(x$AUROC))
  }))
  tables <- list(bayesian_fold_metrics = results,
    bayesian_pwm_metrics = results[results$model == "BayesianPWM", ],
    bayesian_dinucleotide_metrics = results[results$model == "BayesianDinucleotide", ], bayesian_summary = summary)
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  for (name in names(tables)) write.csv(tables[[name]], file.path(output_dir, paste0(name, ".csv")), row.names = FALSE)
  elapsed <- proc.time()[["elapsed"]] - started
  code_files <- sort(list.files("R", pattern = "[.]R$", full.names = TRUE))
  manifest <- list(stage = "training_cv_only", config = manifest_config,
    path_representation = "repository-relative layout; external run locations omitted",
    train_md5 = unname(tools::md5sum(train_path)),
    prior_md5 = prior_md5, kappa_grid = kappas, collation = Sys.getlocale("LC_COLLATE"),
    seed_formula = "seed + sample_size * 1000 + repetition; fold seed adds 100000",
    model_definition = "posterior means with existing symmetric smoothing plus kappa times normalized jaspar probabilities",
    code_md5 = as.list(tools::md5sum(code_files)),
    git_commit = system2("git", c("rev-parse", "HEAD"), stdout = TRUE),
    elapsed_seconds = elapsed, r_version = R.version.string,
    metric_package = paste0("PRROC ", packageVersion("PRROC")))
  jsonlite::write_json(manifest, file.path(output_dir, "bayesian_cv_manifest.json"), pretty = TRUE, auto_unbox = TRUE)
  message("bayesian cv finished in ", round(elapsed, 2), " seconds; tables are in ", output_dir)
  invisible(tables)
}
