# compare bayesian shrinkage strengths with grouped training cv
# keep the final test set separate from fitting and model selection

for (name in c("data_processing", "sequence_utils", "pwm_model", "dinucleotide_model",
  "cross_validation", "model_evaluation", "fast_evaluation", "bayesian_models", "bayesian_cv")) {
  source(file.path("R", paste0(name, ".R")))
}
source("R/model_selection.R")
source("R/cv_inputs.R")
cfg <- read_config(Sys.getenv("CTCF_CONFIG", "config/config.yaml"))
previous <- use_experiment_collation(cfg)
run_bayesian_cv(cfg)
record_cv_inputs(cfg)
Sys.setlocale("LC_COLLATE", previous)
