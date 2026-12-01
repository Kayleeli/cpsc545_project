# score the reserved test set using the already frozen models and settings
for (name in c("data_processing", "sequence_utils", "pwm_model", "dinucleotide_model",
  "cross_validation", "model_evaluation", "fast_evaluation", "bayesian_models", "bayesian_cv",
  "model_selection", "final_evaluation")) {
  source(file.path("R", paste0(name, ".R")))
}
cfg <- read_config(Sys.getenv("CTCF_CONFIG", "config/config.yaml"))
run_frozen_evaluation(cfg, Sys.getenv("CTCF_FINAL_DIR", "results/final_evaluation"))

source("R/score_full_data.R", local = new.env())
