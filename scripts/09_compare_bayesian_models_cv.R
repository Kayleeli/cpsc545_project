for (name in c("data_processing", "sequence_utils", "pwm_model", "dinucleotide_model",
  "cross_validation", "model_evaluation", "fast_evaluation", "bayesian_models", "bayesian_cv")) {
  source(file.path("R", paste0(name, ".R")))
}
cfg <- read_config(Sys.getenv("CTCF_CONFIG", "config/config.yaml"))
run_bayesian_cv(cfg)
