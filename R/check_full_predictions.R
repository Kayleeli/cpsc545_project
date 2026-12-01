source("R/model_evaluation.R")
run <- Sys.getenv("CTCF_RUN_DIR")
out <- file.path(run, "full_data")
old <- read.csv("results/history/full_training_original/final_test_metrics.csv")
res <- read.csv(file.path(out, "final_test_metrics.csv"))
old_scores <- readRDS("results/history/full_training_original/final_test_scores.rds")
scores <- readRDS(file.path(out, "final_test_scores.rds"))
cfg <- yaml::read_yaml(Sys.getenv("CTCF_CONFIG", "config/config.yaml"))
test_path <- file.path(cfg$paths$splits, "test.rds")
test <- readRDS(test_path)
same <- unname(tools::md5sum(test_path)) == "0d164b162de4b31c5711efc14a155115"
ids <- c("PWM", "Markov", "Empirical_mixture", "Bayesian_PWM", "Bayesian_Dinucleotide")
res <- res[match(ids, res$model), ]
old <- old[match(ids, old$model), ]
for (i in seq_along(ids)) {
  met <- calculate_metrics(test$label, scores[[ids[i]]])
  if (same) {
    old_met <- calculate_metrics(test$label, old_scores[[ids[i]]])
    stopifnot(max(abs(unlist(old[i, c("AUPRC", "AUROC")]) - unlist(old_met))) < 1e-12)
  }
  stopifnot(max(abs(unlist(res[i, c("AUPRC", "AUROC")]) - unlist(met))) < 1e-12)
}
tab <- data.frame(res, original_parameter = old$parameter, original_AUPRC = old$AUPRC,
  original_AUROC = old$AUROC, delta_AUPRC = res$AUPRC - old$AUPRC,
  delta_AUROC = res$AUROC - old$AUROC)
if (same) write.csv(tab, file.path(run, "comparisons", "full_training_comparison.csv"), row.names = FALSE)
write.csv(data.frame(test[c("sequence_id", "label")], scores), gzfile(file.path(out, "predictions.csv.gz")), row.names = FALSE)
