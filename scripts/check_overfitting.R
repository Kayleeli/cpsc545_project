modules <- c(
  "data_processing", "sequence_utils", "pwm_model", "dinucleotide_model",
  "cross_validation", "model_evaluation", "fast_evaluation", "bayesian_models",
  "bayesian_cv", "model_selection"
)
sources <- file.path("R", paste0(modules, ".R"))
for (path in sources) source(path)

cfg_path <- Sys.getenv("CTCF_CONFIG", "config/config.yaml")
cfg <- read_config(cfg_path)
protocol <- final_protocol(cfg)
previous <- use_experiment_collation(cfg)
args <- commandArgs(trailingOnly = TRUE)
out <- if (length(args)) args[[1]] else "results/runs/overfitting"
workers <- if (length(args) == 2L) as.numeric(args[[2]]) else 1L
if (length(args) > 2L || !whole(workers, 1L) || file.exists(out)) {
  stop("supply a new output directory and an optional positive worker count")
}
started <- proc.time()[["elapsed"]]

train_path <- file.path(cfg$paths$splits, "train.rds")
prior_path <- file.path(cfg$paths$reference, paste0(cfg$jaspar$motif_id, ".jaspar"))
inputs <- c(config = cfg_path, train = train_path, prior = prior_path)
hashes <- unname(tools::md5sum(inputs))
if (anyNA(hashes) || !identical(hashes[3], cfg$jaspar$md5)) {
  stop("check the prepared training input and the pinned jaspar motif")
}
train <- readRDS(train_path)
require_training(train)
validate_pairs(train, cfg)
prior <- load_jaspar_pwm(prior_path, cfg$pwm_pseudocount)
if (nrow(prior) != cfg$motif_length) stop("the prior width differs from the configured motif length")
bg <- bayesian_background(unlist(cfg$background))
groups <- fast_sequence_groups(train)

# join cv groups that share a complete window on either strand
links <- unique(data.frame(key = unname(groups[train$sequence_id]), group = train$cv_group))
original_groups <- train$cv_group
for (key in unique(links$key[duplicated(links$key)])) {
  linked <- links$group[links$key == key]
  merged <- unique(train$cv_group[original_groups %in% linked])
  train$cv_group[train$cv_group %in% merged] <- min(merged)
}

# fix the validation panels before drawing any fitted subset
n_val <- 250L
folds <- protocol$folds
reps <- protocol$repetitions
outer <- assign_cv_folds(train, folds, cfg$seed + 200000L)
validation <- lapply(seq_len(folds), function(fold) {
  sample_training_groups(train[outer == fold, ], n_val, cfg$seed + 300000L + fold)
})

dinu_grid <- function(dat, aligned, kappas) {
  grid <- fit_bayesian_cv_grid(dat, aligned, prior, cfg, kappas)
  Filter(function(model) model$model == "BayesianDinucleotide", grid)
}

score_models <- function(dat, models) {
  scores <- score_bayesian_cv_grid(dat$sequence, models, bg, nrow(prior), cfg$evaluation$batch)
  do.call(rbind, lapply(seq_along(models), function(i) calculate_metrics(dat$label, scores[, i])))
}

run_draw <- function(n_train, rep) {
  fold <- (rep - 1L) %% folds + 1L
  seed <- cfg$seed + n_train * 1000L + rep
  fit <- sample_training_groups(train[outer != fold, ], n_train, seed)
  val <- validation[[fold]]
  validate_fast_fold(fit, val, groups)

  pos <- fast_align_motifs(fit[fit$label == "positive", ], prior, bg, cfg$evaluation$batch)
  aligned <- setNames(pos$aligned_motif, pos$sequence_id)
  inner <- assign_cv_folds(fit, folds, seed + 100000L)
  cv <- do.call(rbind, lapply(seq_len(folds), function(j) {
    inner_fit <- fit[inner != j, ]
    inner_val <- fit[inner == j, ]
    validate_fast_fold(inner_fit, inner_val, groups)
    grid <- dinu_grid(inner_fit, aligned, protocol$kappa_grid)
    data.frame(fold = j, parameter = protocol$kappa_grid, score_models(inner_val, grid))
  }))
  selection <- select_cv_parameter(cv, protocol$kappa_grid, folds, protocol$tie_tolerance)
  kappa <- unname(selection["parameter"])
  tuning <- data.frame(n_train_positive = n_train, repetition = rep, outer_fold = fold, cv)

  # verify the zero prior endpoint against the project's standalone model
  plain <- fit_fast_models(fit, aligned, cfg)
  models <- dinu_grid(fit, aligned, c(0, kappa))
  initial <- all.equal(as.numeric(plain$initial), as.numeric(models[[1]]$initial_probs), tolerance = 1e-12)
  transitions <- all.equal(as.numeric(plain$transitions), as.numeric(models[[1]]$transition_probs), tolerance = 1e-12)
  if (!isTRUE(initial) || !isTRUE(transitions)) {
    stop("zero shrinkage differs from the standalone model: ", initial, "; ", transitions)
  }
  models[[1]] <- list(model = "Dinucleotide", initial_probs = plain$initial, transition_probs = plain$transitions)

  tr <- score_models(fit, models)
  va <- score_models(val, models)
  gap <- tr - va
  paired <- data.frame(
    repetition = rep, outer_fold = fold, seed, n_train_positive = n_train,
    n_validation_positive = n_val, kappa, inner_AUPRC = unname(selection["cv_AUPRC"]),
    metric = names(tr), dinucleotide_train = unlist(tr[1, ], use.names = FALSE),
    dinucleotide_validation = unlist(va[1, ], use.names = FALSE),
    bayesian_train = unlist(tr[2, ], use.names = FALSE),
    bayesian_validation = unlist(va[2, ], use.names = FALSE),
    dinucleotide_gap = unlist(gap[1, ], use.names = FALSE),
    bayesian_gap = unlist(gap[2, ], use.names = FALSE),
    gap_reduction = unlist(gap[1, ] - gap[2, ], use.names = FALSE),
    validation_gain = unlist(va[2, ] - va[1, ], use.names = FALSE)
  )
  list(paired = paired, tuning = tuning)
}

tasks <- expand.grid(n_train = protocol$sizes, rep = seq_len(reps))
run_task <- function(i) run_draw(tasks$n_train[i], tasks$rep[i])

run_tasks <- function(workers) {
  rows <- seq_len(nrow(tasks))
  if (workers == 1L) return(lapply(rows, run_task))

  # distribute whole draws and keep each draw's seed independent of worker order
  cluster <- parallel::makeCluster(min(workers, length(rows)), rscript_args = "--vanilla")
  on.exit(parallel::stopCluster(cluster))
  parallel::clusterCall(cluster, function(root, sources, collation, libs) {
    setwd(root)
    .libPaths(libs)
    for (path in sources) source(path)
    if (!nzchar(Sys.setlocale("LC_COLLATE", collation))) stop("the recorded collation is unavailable")
    invisible(NULL)
  }, getwd(), sources, cfg$evaluation$collation, .libPaths())
  parallel::clusterExport(cluster, c(
    "cfg", "protocol", "train", "prior", "bg", "groups", "n_val", "folds",
    "outer", "validation", "dinu_grid", "score_models", "run_draw", "tasks"
  ))
  parallel::parLapplyLB(cluster, rows, run_task)
}

runs <- run_tasks(workers)
paired <- do.call(rbind, lapply(runs, "[[", "paired"))
paired <- paired[order(paired$n_train_positive, paired$repetition, paired$metric), ]
tuning <- do.call(rbind, lapply(runs, "[[", "tuning"))
tuning <- tuning[order(tuning$n_train_positive, tuning$repetition, tuning$fold, tuning$parameter), ]
by_size <- split(paired, list(paired$n_train_positive, paired$metric))
summary <- do.call(rbind, lapply(by_size, function(x) {
  data.frame(
    n_train_positive = x$n_train_positive[1], metric = x$metric[1], draws = nrow(x),
    mean_dinucleotide_train = mean(x$dinucleotide_train),
    mean_dinucleotide_validation = mean(x$dinucleotide_validation),
    mean_bayesian_train = mean(x$bayesian_train),
    mean_bayesian_validation = mean(x$bayesian_validation),
    mean_dinucleotide_gap = mean(x$dinucleotide_gap),
    mean_bayesian_gap = mean(x$bayesian_gap),
    mean_gap_reduction = mean(x$gap_reduction),
    mean_validation_gain = mean(x$validation_gain),
    draws_smaller_gap = sum(x$gap_reduction > 0),
    draws_higher_validation = sum(x$validation_gain > 0),
    draws_both = sum(x$gap_reduction > 0 & x$validation_gain > 0)
  )
}))
summary <- summary[order(summary$n_train_positive, summary$metric), ]
if (!identical(unname(tools::md5sum(inputs)), hashes)) stop("an input changed during the run")

if (!dir.create(out, recursive = TRUE)) stop("could not create the new output directory")
write.csv(paired, file.path(out, "paired_gaps.csv"), row.names = FALSE)
write.csv(summary, file.path(out, "summary.csv"), row.names = FALSE)
write.csv(tuning, file.path(out, "inner_cv.csv"), row.names = FALSE)
jsonlite::write_json(
  list(
    scope = "exploratory training-only overfitting diagnostic",
    final_test_accessed = FALSE,
    training_sizes = protocol$sizes,
    validation_positives_per_panel = n_val,
    panel_count = folds,
    draws_per_size = reps,
    draws_per_panel_per_size = tabulate((seq_len(reps) - 1L) %% folds + 1L, nbins = folds),
    grouping = "matched pairs and overlap groups joined by exact or reverse-complement window duplicates",
    outer_checks_passed = nrow(tasks),
    inner_checks_passed = nrow(tasks) * folds,
    prior = cfg$jaspar$motif_id,
    kappa_grid = protocol$kappa_grid,
    selection = protocol[c("primary_metric", "tie_rule", "tie_tolerance")],
    seed = cfg$seed,
    collation = Sys.getlocale("LC_COLLATE"),
    input_md5 = as.list(setNames(hashes, names(inputs))),
    git_base_commit = system2("git", c("rev-parse", "HEAD"), stdout = TRUE),
    code_md5 = as.list(experiment_code_hashes(c(sources, "scripts/check_overfitting.R", "renv.lock"))),
    workers = workers,
    packages = as.list(vapply(c("Biostrings", "PRROC", "yaml", "jsonlite"), function(pkg) {
      as.character(packageVersion(pkg))
    }, character(1))),
    r_version = R.version.string,
    elapsed_seconds = unname(proc.time()[["elapsed"]] - started)
  ),
  file.path(out, "manifest.json"), pretty = TRUE, auto_unbox = TRUE
)
invisible(Sys.setlocale("LC_COLLATE", previous))
