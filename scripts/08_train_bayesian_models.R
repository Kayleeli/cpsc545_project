# fit both bayesian models using strengths chosen from training cv
# supply the pwm strength first and the dinucleotide strength second

for (name in c("data_processing", "sequence_utils", "pwm_model", "dinucleotide_model",
  "cross_validation", "fast_evaluation", "bayesian_models")) {
  source(file.path("R", paste0(name, ".R")))
}
args <- commandArgs(TRUE)
if (length(args) != 2L) {
  stop("usage: 08_train_bayesian_models.R pwm_kappa dinucleotide_kappa; choose strengths using training cv")
}
strengths <- suppressWarnings(as.numeric(args))
if (any(!is.finite(strengths)) || any(strengths < 0)) stop("both strengths must be finite and non-negative")
cfg <- read_config(Sys.getenv("CTCF_CONFIG", "config/config.yaml"))
fit_bayesian_training_models(cfg, strengths[1L], strengths[2L])
