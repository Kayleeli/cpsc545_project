# choose settings with training cv and freeze all five models for final evaluation
for (name in c("data_processing", "sequence_utils", "pwm_model", "dinucleotide_model",
  "cross_validation", "model_evaluation", "fast_evaluation", "bayesian_models", "bayesian_cv",
  "model_selection", "final_evaluation")) {
  source(file.path("R", paste0(name, ".R")))
}
cfg <- read_config(Sys.getenv("CTCF_CONFIG", "config/config.yaml"))
run_select_refit_freeze(cfg, Sys.getenv("CTCF_FINAL_DIR", "results/final_evaluation"))
