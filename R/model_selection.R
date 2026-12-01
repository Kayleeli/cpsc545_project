# check the final experiment settings before any model is fitted
final_protocol <- function(cfg) {
  sizes <- unlist(cfg$evaluation$sizes, use.names = FALSE)
  kappas <- unlist(cfg$shrinkage_kappa, use.names = FALSE)
  lambdas <- unlist(cfg$evaluation$lambda, use.names = FALSE)
  if (!length(sizes) || anyDuplicated(sizes) || any(!is.finite(sizes) | sizes < 1 | sizes != floor(sizes)) ||
      !whole(cfg$evaluation$repetitions, 1) || !whole(cfg$evaluation$folds, 2) ||
      !whole(cfg$evaluation$batch, 1) || !length(kappas) || anyDuplicated(kappas) ||
      any(!is.finite(kappas) | kappas < 0) || !length(lambdas) || anyDuplicated(lambdas) ||
      any(!is.finite(lambdas) | lambdas < 0 | lambdas > 1)) {
    stop("invalid training sizes, folds, repetitions, batch or parameter grids")
  }
  if (!is.character(cfg$evaluation$collation) || length(cfg$evaluation$collation) != 1L ||
      is.na(cfg$evaluation$collation) || !nzchar(cfg$evaluation$collation)) {
    stop("set evaluation.collation to the recorded training-run locale")
  }
  list(primary_metric = "mean fold AUPRC", tie_tolerance = 1e-12,
    tie_rule = "smallest parameter within tolerance of the best mean AUPRC",
    selection_unit = "one training sample size and repetition",
    refit_unit = "all positives in the same training subsample",
    test_policy = "score the same reserved test set only after every model is frozen",
    sizes = sizes, repetitions = cfg$evaluation$repetitions, folds = cfg$evaluation$folds,
    kappa_grid = kappas, lambda_grid = lambdas, collation = cfg$evaluation$collation)
}

# use the recorded string ordering so group sampling matches the earlier cv runs
use_experiment_collation <- function(cfg) {
  previous <- Sys.getlocale("LC_COLLATE")
  applied <- suppressWarnings(Sys.setlocale("LC_COLLATE", cfg$evaluation$collation))
  if (!nzchar(applied)) stop("the recorded collation is unavailable; install it before reproducing this experiment")
  previous
}

# record hashes with relative names so saved experiments remain portable
experiment_hashes <- function(root, paths) {
  hashes <- tools::md5sum(file.path(root, paths))
  if (anyNA(hashes)) stop("an experiment file is missing")
  setNames(unname(hashes), paths)
}

# verify that saved experiment files still match the freeze record
verify_experiment_hashes <- function(root, expected) {
  if (!identical(experiment_hashes(root, names(expected)), expected)) {
    stop("experiment files changed after they were recorded")
  }
  invisible(TRUE)
}

# normalize line endings before hashing code so windows and other laptops agree
experiment_code_hashes <- function(paths) {
  temporary <- tempfile()
  on.exit(unlink(temporary))
  hashes <- vapply(paths, function(path) {
    lines <- readLines(path, encoding = "UTF-8", warn = FALSE)
    writeBin(charToRaw(paste0(paste(lines, collapse = "\n"), "\n")), temporary)
    unname(tools::md5sum(temporary))
  }, character(1))
  setNames(hashes, paths)
}

# validate a complete parameter grid and choose using training cv only
select_cv_parameter <- function(data, values, folds, tolerance = 1e-12) {
  expected <- expand.grid(parameter = values, fold = seq_len(folds))
  key <- paste(data$parameter, data$fold, sep = ":")
  expected_key <- paste(expected$parameter, expected$fold, sep = ":")
  if (nrow(data) != nrow(expected) || anyDuplicated(key) || !setequal(key, expected_key) ||
      any(!is.finite(data$AUPRC) | data$AUPRC < 0 | data$AUPRC > 1)) {
    stop("selection needs one valid AUPRC per candidate and cv fold")
  }
  means <- vapply(values, function(value) mean(data$AUPRC[data$parameter == value]), numeric(1))
  chosen <- min(values[means >= max(means) - tolerance])
  c(parameter = chosen, cv_AUPRC = means[match(chosen, values)])
}

# select the mixture weight and both prior strengths within each training subsample
select_training_settings <- function(combined, bayesian, protocol) {
  records <- list()
  index <- 0L
  grids <- list(Combined = protocol$lambda_grid,
    BayesianPWM = protocol$kappa_grid, BayesianDinucleotide = protocol$kappa_grid)
  for (size in protocol$sizes) {
    for (repetition in seq_len(protocol$repetitions)) {
      for (model in names(grids)) {
        data <- if (model == "Combined") combined else bayesian
        data <- data[data$sample_size == size & data$repetition == repetition & data$model == model, ]
        data$parameter <- if (model == "Combined") data$lambda else data$kappa
        selected <- select_cv_parameter(data, grids[[model]], protocol$folds, protocol$tie_tolerance)
        index <- index + 1L
        records[[index]] <- data.frame(sample_size = size, repetition, model,
          parameter_name = if (model == "Combined") "lambda" else "kappa",
          parameter = unname(selected["parameter"]), cv_AUPRC = unname(selected["cv_AUPRC"]))
      }
    }
  }
  do.call(rbind, records)
}

# refit the five models from the same positive training instances
refit_selected_models <- function(instances, prior, settings, cfg) {
  parameter <- setNames(settings$parameter, settings$model)
  pwm <- estimate_pwm_probs(count_motifs(instances), cfg$pwm_pseudocount)
  initial <- estimate_initial_probs(instances, cfg$dinucleotide_pseudocount)
  transitions <- estimate_transition_probs(count_dinucleotide_transitions(instances), cfg$dinucleotide_pseudocount)
  background <- bayesian_background(unlist(cfg$background))
  bpwm <- fit_bayesian_pwm(instances, prior, parameter[["BayesianPWM"]], cfg$pwm_pseudocount, background)
  bdinuc <- fit_bayesian_dinucleotide(instances, prior, parameter[["BayesianDinucleotide"]],
    cfg$dinucleotide_pseudocount, background)
  list(pwm = pwm, initial_probs = initial, transition_probs = transitions,
    lambda = parameter[["Combined"]], bayesian_pwm = bpwm, bayesian_dinucleotide = bdinuc,
    background = background, motif_length = nrow(prior))
}

# select from saved training cv and freeze every refit before opening the test set
run_select_refit_freeze <- function(cfg, output_dir = "results/final_evaluation") {
  started <- proc.time()[["elapsed"]]
  protocol <- final_protocol(cfg)
  previous_collation <- use_experiment_collation(cfg)
  on.exit(Sys.setlocale("LC_COLLATE", previous_collation), add = TRUE)
  cv_record <- read_cv_inputs(cfg)
  if (dir.exists(output_dir)) stop("use a new output directory so an existing experiment is not overwritten")
  train_path <- file.path(cfg$paths$splits, "train.rds")
  prior_path <- file.path(cfg$paths$reference, paste0(cfg$jaspar$motif_id, ".jaspar"))
  train <- readRDS(train_path)
  require_training(train)
  validate_pairs(train, cfg)
  input_hashes <- setNames(unname(tools::md5sum(c(train_path, prior_path))), c("train", "prior"))
  if (anyNA(input_hashes) || !identical(unname(input_hashes["prior"]), cfg$jaspar$md5)) {
    stop("the training input or fixed motif checksum is invalid")
  }
  prior <- load_jaspar_pwm(prior_path, cfg$pwm_pseudocount)
  if (nrow(prior) != cfg$motif_length) stop("the motif width differs from the configuration")
  code_paths <- c(sort(list.files("R", pattern = "[.]R$", full.names = TRUE)),
    "scripts/10_freeze_low_data_models.R", "scripts/13_score_frozen_models.R",
    "renv.lock")
  code_hashes <- experiment_code_hashes(code_paths)
  dir.create(output_dir, recursive = TRUE)
  jsonlite::write_json(list(protocol = protocol, config = bayesian_manifest_config(cfg)),
    file.path(output_dir, "protocol.json"), pretty = TRUE, auto_unbox = TRUE)

  # snapshot verified cv outputs; final refits still use each complete training subsample
  cv_dir <- file.path(output_dir, "training_cv")
  dir.create(cv_dir)
  files <- c(names(cv_record$files), "bayesian_cv_manifest.json", "cv_inputs.json")
  if (!all(file.copy(file.path(cfg$paths$comparison, files), cv_dir))) stop("could not snapshot cv inputs")
  jsonlite::write_json(cv_record, file.path(cv_dir, "upstream_training.json"), pretty = TRUE, auto_unbox = TRUE)
  combined <- read.csv(file.path(cv_dir, "combined_fold_metrics.csv"))
  bayesian <- read.csv(file.path(cv_dir, "bayesian_fold_metrics.csv"))
  selected <- select_training_settings(combined, bayesian, protocol)
  write.csv(selected, file.path(output_dir, "selected_parameters.csv"), row.names = FALSE)
  background <- bayesian_background(unlist(cfg$background))
  positive <- train[train$label == "positive", ]
  cached <- fast_align_motifs(positive, prior, background, cfg$evaluation$batch)
  aligned <- setNames(cached$aligned_motif, cached$sequence_id)
  dir.create(file.path(output_dir, "frozen_models"))
  files <- character()
  for (size in protocol$sizes) {
    for (repetition in seq_len(protocol$repetitions)) {
      seed <- cfg$seed + size * 1000L + repetition
      sample <- sample_training_groups(train, size, seed)
      ids <- sample$sequence_id[sample$label == "positive"]
      settings <- selected[selected$sample_size == size & selected$repetition == repetition, ]
      bundle <- list(sample_size = size, repetition = repetition, seed = seed,
        training_ids = ids, settings = settings,
        models = refit_selected_models(unname(aligned[ids]), prior, settings, cfg))
      path <- sprintf("frozen_models/size_%s_rep_%02d.rds", size, repetition)
      saveRDS(bundle, file.path(output_dir, path), version = 3)
      files <- c(files, path)
    }
  }

  # reject input or code changes during the run and write the freeze record last
  current_inputs <- setNames(unname(tools::md5sum(c(train_path, prior_path))), c("train", "prior"))
  if (!identical(input_hashes, current_inputs)) stop("training inputs changed during the run")
  if (!identical(experiment_code_hashes(code_paths), code_hashes)) stop("code changed during the run")
  artifacts <- c("protocol.json", "selected_parameters.csv",
    paste0("training_cv/", list.files(cv_dir, full.names = FALSE)), files)
  frozen <- list(stage = "all_models_frozen_before_test_access", protocol = protocol,
    config = bayesian_manifest_config(cfg), inputs = input_hashes, code = code_hashes,
    artifacts = experiment_hashes(output_dir, artifacts), model_files = files,
    git_commit = system2("git", c("rev-parse", "HEAD"), stdout = TRUE),
    frozen_at_utc = format(Sys.time(), tz = "UTC", usetz = TRUE),
    elapsed_seconds = proc.time()[["elapsed"]] - started, r_version = R.version.string,
    metric_package = paste0("PRROC ", packageVersion("PRROC")),
    collation = Sys.getlocale("LC_COLLATE"))
  saveRDS(frozen, file.path(output_dir, "frozen_manifest.rds"), version = 3)
  frozen$config <- bayesian_manifest_config(cfg)
  jsonlite::write_json(frozen, file.path(output_dir, "frozen_manifest.json"), pretty = TRUE, auto_unbox = TRUE)
  digest <- experiment_hashes(output_dir, c("frozen_manifest.rds", "frozen_manifest.json"))
  saveRDS(digest, file.path(output_dir, "freeze_digest.rds"))
  message("selected and froze ", length(files) * 5L, " models without opening the test set")
  invisible(selected)
}
