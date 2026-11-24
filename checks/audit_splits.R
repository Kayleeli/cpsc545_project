for (name in c("data_processing", "sequence_utils", "pwm_model", "dinucleotide_model",
  "cross_validation", "fast_evaluation")) source(file.path("R", paste0(name, ".R")))
cfg <- read_config(Sys.getenv("CTCF_CONFIG", "config/config.yaml"))
train <- readRDS(file.path(cfg$paths$splits, "train.rds"))
test <- readRDS(file.path(cfg$paths$splits, "test.rds"))
require_training(train)
validate_sequences(rbind(train, test), cfg$positive$window_length)
validate_pairs(rbind(train, test), cfg)
groups <- fast_sequence_groups(rbind(train, test))
shared <- intersect(groups[train$sequence_id], groups[test$sequence_id])
if (length(shared)) stop("Training and final test share identical or reverse-complement windows.")
counts <- list(training_rows = nrow(train), final_test_rows = nrow(test),
  duplicated_training_window_groups = sum(table(groups[train$sequence_id]) > 1L), audited_folds = 0L)
for (size in cfg$evaluation$sizes) {
  for (repetition in seq_len(cfg$evaluation$repetitions)) {
    seed <- cfg$seed + size * 1000L + repetition
    sample <- sample_training_groups(train, size, seed)
    folds <- assign_cv_folds(sample, cfg$evaluation$folds, seed + 100000L)
    for (fold in seq_len(cfg$evaluation$folds)) {
      validate_fast_fold(sample[folds != fold, ], sample[folds == fold, ], groups)
      counts$audited_folds <- counts$audited_folds + 1L
    }
  }
}
print(counts)
