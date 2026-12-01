# fit both bayesian models using strengths chosen from training cv
# supply the pwm strength first and the dinucleotide strength second

for (name in c("data_processing", "sequence_utils", "pwm_model", "dinucleotide_model",
  "cross_validation", "fast_evaluation", "bayesian_models")) {
  source(file.path("R", paste0(name, ".R")))
}
source("R/model_selection.R")
cfg <- read_config(Sys.getenv("CTCF_CONFIG", "config/config.yaml"))
args <- commandArgs(TRUE)
if (length(args) == 0) {
  dat <- read.csv(file.path(cfg$paths$comparison, "bayesian_fold_metrics.csv"))
  dat <- dat[dat$sample_size == max(dat$sample_size), ]
  strengths <- vapply(c("BayesianPWM", "BayesianDinucleotide"), function(model) {
    x <- aggregate(AUPRC ~ kappa + fold, dat[dat$model == model, ], mean)
    names(x)[names(x) == "kappa"] <- "parameter"
    select_cv_parameter(x, unlist(cfg$shrinkage_kappa), cfg$evaluation$folds)[["parameter"]]
  }, numeric(1))
} else {
  if (length(args) != 2) stop("supply both prior strengths or neither")
  strengths <- as.numeric(args)
}
fit_bayesian_training_models(cfg, strengths[1], strengths[2])
