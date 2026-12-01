# load the freeze record and reject changed settings, code, inputs or saved models
load_frozen_experiment <- function(cfg, output_dir) {
  digest <- readRDS(file.path(output_dir, "freeze_digest.rds"))
  verify_experiment_hashes(output_dir, digest)
  frozen <- readRDS(file.path(output_dir, "frozen_manifest.rds"))
  if (!identical(frozen$stage, "all_models_frozen_before_test_access") ||
      !identical(frozen$config, bayesian_manifest_config(cfg))) {
    stop("the configuration differs from the frozen experiment")
  }
  if (!identical(experiment_code_hashes(names(frozen$code)), frozen$code)) {
    stop("code changed after the models were frozen")
  }
  inputs <- c(file.path(cfg$paths$splits, "train.rds"),
    file.path(cfg$paths$reference, paste0(cfg$jaspar$motif_id, ".jaspar")))
  hashes <- setNames(unname(tools::md5sum(inputs)), c("train", "prior"))
  if (!identical(hashes, frozen$inputs)) stop("training data or motif changed after freezing")
  verify_experiment_hashes(output_dir, frozen$artifacts)
  frozen
}

# audit the entire train/test boundary without changing any frozen choices
validate_final_partition <- function(train, test, cfg) {
  require_training(train)
  if (!is.data.frame(test) || !nrow(test) || !"split" %in% names(test) ||
      !all(test$split %in% "test")) stop("evaluation requires reserved test rows only")
  combined <- rbind(train, test)
  validate_sequences(combined, cfg$positive$window_length)
  validate_pairs(combined, cfg)
  for (field in c("sequence_id", "pair_id", "cv_group", "chromosome")) {
    if (length(intersect(train[[field]], test[[field]]))) {
      stop("training and test share ", field)
    }
  }
  groups <- fast_sequence_groups(combined)
  if (length(intersect(groups[train$sequence_id], groups[test$sequence_id]))) {
    stop("training and test share identical or reverse-complement windows")
  }
  data.frame(partition = c("train", "test"), rows = c(nrow(train), nrow(test)),
    positives = c(sum(train$label == "positive"), sum(test$label == "positive")),
    chromosomes = c(length(unique(train$chromosome)), length(unique(test$chromosome))))
}

# score all five frozen models while encoding each batch of test windows just once
score_frozen_models <- function(sequences, models, batch = 128L) {
  if (!length(sequences) || !whole(batch, 1L)) stop("supply windows and a positive batch size")
  model_names <- c("PWM", "Markov", "Combined", "BayesianPWM", "BayesianDinucleotide")
  output <- matrix(NA_real_, length(sequences), length(model_names), dimnames = list(NULL, model_names))
  for (start in seq.int(1L, length(sequences), by = batch)) {
    ids <- seq.int(start, min(start + batch - 1L, length(sequences)))
    windows <- toupper(sequences[ids])
    codes <- fast_candidates(windows, models$motif_length)
    offsets <- nchar(windows[1L]) - models$motif_length + 1L
    n <- length(ids) * offsets
    pwm <- fast_pwm_scores(codes, models$pwm, models$background)
    markov <- fast_markov_scores(codes, models$initial_probs, models$transition_probs, models$background)
    bpwm <- models$bayesian_pwm
    bdinuc <- models$bayesian_dinucleotide
    candidates <- list(pwm, markov, fast_mixture_scores(pwm, markov, models$lambda),
      fast_pwm_scores(codes, bpwm$pwm, models$background),
      fast_markov_scores(codes, bdinuc$initial_probs, bdinuc$transition_probs, models$background))

    # first compare strands at each position, then keep the best position per window
    for (i in seq_along(candidates)) {
      scores <- candidates[[i]]
      both <- pmax(scores[seq_len(n)], scores[n + seq_len(n)])
      output[ids, i] <- apply(matrix(both, nrow = offsets), 2L, max)
    }
  }
  output
}

# summarize variation across training subsamples without treating the shared test set as independent repeats
summarize_final_metrics <- function(metrics) {
  groups <- unique(metrics[c("sample_size", "model")])
  do.call(rbind, lapply(seq_len(nrow(groups)), function(i) {
    group <- groups[i, ]
    rows <- metrics[metrics$sample_size == group$sample_size & metrics$model == group$model, ]
    data.frame(group, repetitions = nrow(rows), mean_AUPRC = mean(rows$AUPRC),
      sd_AUPRC = sd(rows$AUPRC), mean_AUROC = mean(rows$AUROC), sd_AUROC = sd(rows$AUROC))
  }))
}

# evaluate the already frozen models and save scores for later figures without refitting
run_frozen_evaluation <- function(cfg, output_dir = "results/final_evaluation") {
  started <- proc.time()[["elapsed"]]
  frozen <- load_frozen_experiment(cfg, output_dir)
  evaluation_dir <- file.path(output_dir, "test_evaluation")
  if (dir.exists(evaluation_dir)) stop("test evaluation already exists; do not overwrite a completed or partial run")

  # the test file is opened only after every freeze check has passed
  train <- readRDS(file.path(cfg$paths$splits, "train.rds"))
  test_path <- file.path(cfg$paths$splits, "test.rds")
  test_hash <- unname(tools::md5sum(test_path))
  test_opened <- format(Sys.time(), tz = "UTC", usetz = TRUE)
  test <- readRDS(test_path)
  partition <- validate_final_partition(train, test, cfg)
  dir.create(evaluation_dir)
  dir.create(file.path(evaluation_dir, "scores"))
  records <- list()
  score_files <- character()
  index <- 0L
  for (path in frozen$model_files) {
    bundle <- readRDS(file.path(output_dir, path))
    scores <- score_frozen_models(test$sequence, bundle$models, cfg$evaluation$batch)
    for (model in colnames(scores)) {
      index <- index + 1L
      setting <- bundle$settings[bundle$settings$model == model, ]
      records[[index]] <- data.frame(sample_size = bundle$sample_size, repetition = bundle$repetition,
        model = model, parameter_name = if (nrow(setting)) setting$parameter_name else NA_character_,
        parameter = if (nrow(setting)) setting$parameter else NA_real_,
        calculate_metrics(test$label, scores[, model]), n_test = nrow(test))
    }
    score_path <- paste0("scores/", basename(path))
    saveRDS(list(sequence_id = test$sequence_id, label = test$label, scores = scores),
      file.path(evaluation_dir, score_path), version = 3)
    score_files <- c(score_files, score_path)
    message("test scoring: size ", bundle$sample_size, ", repetition ", bundle$repetition, " done")
  }
  metrics <- do.call(rbind, records)
  summary <- summarize_final_metrics(metrics)
  write.csv(metrics, file.path(evaluation_dir, "test_metrics.csv"), row.names = FALSE)
  write.csv(summary, file.path(evaluation_dir, "test_summary.csv"), row.names = FALSE)
  write.csv(partition, file.path(evaluation_dir, "partition_audit.csv"), row.names = FALSE)
  if (!identical(unname(tools::md5sum(test_path)), test_hash)) stop("test data changed while scoring")
  verify_experiment_hashes(output_dir, frozen$artifacts)
  manifest <- list(stage = "reserved_test_evaluation_complete", test_md5 = test_hash,
    frozen_manifest_md5 = unname(tools::md5sum(file.path(output_dir, "frozen_manifest.rds"))),
    test_opened_at_utc = test_opened, input_rows = nrow(test), positive_fraction = mean(test$label == "positive"),
    models_scored = nrow(metrics), both_strands = TRUE,
    selection_metric = frozen$protocol$primary_metric,
    interpretation = "sd describes training-subsample variation on one shared test set, not independent test replicates or confidence intervals",
    artifacts = experiment_hashes(evaluation_dir,
      c("test_metrics.csv", "test_summary.csv", "partition_audit.csv", score_files)),
    elapsed_seconds = proc.time()[["elapsed"]] - started,
    r_version = R.version.string, metric_package = paste0("PRROC ", packageVersion("PRROC")))
  jsonlite::write_json(manifest, file.path(evaluation_dir, "test_manifest.json"), pretty = TRUE, auto_unbox = TRUE)
  message("finished final evaluation of ", nrow(metrics), " frozen models")
  invisible(list(metrics = metrics, summary = summary))
}
