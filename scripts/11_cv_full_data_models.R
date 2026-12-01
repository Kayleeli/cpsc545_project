source("R/full_data_setup.R")
dir.create(cv_dir, recursive = TRUE, showWarnings = FALSE)
# LOAD AND VALIDATE TRAINING DATA
train <- readRDS(train_path)

require_training(train)
validate_pairs(train, cfg)

cat("\nTraining data loaded and validated.\n")
cat("Training sequences:", nrow(train), "\n")

training_positives <- train[
  train$label == "positive",
]

cat(
  "Training positive sequences:",
  nrow(training_positives),
  "\n"
)

# LOAD JASPAR PRIOR
prior <- load_jaspar_pwm(
  prior_path,
  cfg$pwm_pseudocount
)

if (nrow(prior) != cfg$motif_length) {
  stop("JASPAR motif width does not match configuration.")
}

cat("\nJASPAR prior loaded:", cfg$jaspar$motif_id, "\n")


# FIT EMPIRICAL MODELS
cat("\nAligning training positive sequences...\n")

aligned <- fast_align_motifs(
  training_positives,
  prior,
  cfg$background,
  batch = cfg$evaluation$batch
)

# Store alignments using sequence IDs
aligned_sequences <- setNames(
  aligned$aligned_motif,
  aligned$sequence_id
)

cat(
  "Aligned training positives:",
  length(aligned_sequences),
  "\n"
)

source("R/bayesian_cv.R")
stopifnot(nzchar(Sys.setlocale("LC_COLLATE", cfg$evaluation$collation)))
n <- nrow(training_positives)
seed <- cfg$seed + n * 1000L + 1L + 100000L
groups <- fast_sequence_groups(train)
# keep whole genomic groups together when they share either strand of a window
fold_data <- train
links <- unique(data.frame(key = unname(groups[train$sequence_id]), group = train$cv_group))
for (key in unique(links$key[duplicated(links$key)])) {
  linked <- links$group[links$key == key]
  merged <- unique(fold_data$cv_group[train$cv_group %in% linked])
  fold_data$cv_group[fold_data$cv_group %in% merged] <- min(as.character(merged))
}
folds <- assign_cv_folds(fold_data, cfg$evaluation$folds, seed)
write.csv(data.frame(sequence_id = train$sequence_id, fold = folds),
  file.path(cv_dir, "fold_assignments.csv"), row.names = FALSE)
lambda <- unlist(cfg$evaluation$lambda)
kappa <- unlist(cfg$shrinkage_kappa)
records <- list()
for (fold in seq_len(cfg$evaluation$folds)) {
  fit <- train[folds != fold, ]
  val <- train[folds == fold, ]
  validate_fast_fold(fit, val, groups)
  emp <- fit_fast_models(fit, aligned_sequences, cfg)
  grid <- fit_bayesian_cv_grid(fit, aligned_sequences, prior, cfg, kappa)
  a <- fast_model_scores(val$sequence, emp$pwm, cfg$background, emp$initial,
    emp$transitions, lambda, cfg$evaluation$batch)
  b <- score_bayesian_cv_grid(val$sequence, grid, cfg$background, nrow(prior), cfg$evaluation$batch)
  scores <- cbind(a, b)
  names <- c("PWM", "Markov", rep("Combined", length(lambda)), vapply(grid, "[[", "", "model"))
  values <- c(NA, NA, lambda, vapply(grid, "[[", 0, "kappa"))
  records[[fold]] <- do.call(rbind, lapply(seq_len(ncol(scores)), function(i) {
    data.frame(fold, model = names[i], parameter = values[i], calculate_metrics(val$label, scores[, i]))
  }))
}
cv <- do.call(rbind, records)
write.csv(cv, file.path(cv_dir, "fold_metrics.csv"), row.names = FALSE)
avg <- aggregate(AUPRC ~ model + parameter, cv, mean)
selected <- do.call(rbind, lapply(split(avg, avg$model), function(x) {
  best <- x[x$AUPRC >= max(x$AUPRC) - 1e-12, ]
  best[which.min(best$parameter), ]
}))
write.csv(selected, file.path(cv_dir, "selected_parameters.csv"), row.names = FALSE)
writeLines(c(paste("fold seed", seed), capture.output(sessionInfo())), file.path(cv_dir, "run_info.txt"))

# keep the exact alignments used for tuning and verify them before refitting
alignment_path <- file.path(model_dir, "aligned_full.rds")
saveRDS(aligned_sequences, alignment_path)
inputs <- c(train_path, prior_path, alignment_path, file.path(cv_dir, "selected_parameters.csv"))
saveRDS(tools::md5sum(inputs), file.path(cv_dir, "refit_inputs.rds"))
