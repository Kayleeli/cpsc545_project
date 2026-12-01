source("R/full_data_setup.R")
inputs <- readRDS(file.path(cv_dir, "refit_inputs.rds"))
stopifnot(identical(tools::md5sum(names(inputs)), inputs))
train <- readRDS(train_path)
aligned_sequences <- readRDS(file.path(model_dir, "aligned_full.rds"))
cat("\nFitting empirical models...\n")

empirical_models <- fit_fast_models(
  training = train,
  aligned = aligned_sequences,
  cfg = cfg
)

cat("Empirical models fitted.\n")

saveRDS(
  empirical_models,
  file.path(model_dir, "empirical_models.rds")
)


selected <- read.csv(file.path(cv_dir, "selected_parameters.csv"))
param <- setNames(selected$parameter, selected$model)
selected_pwm_kappa <- unname(param["BayesianPWM"])
selected_dinucleotide_kappa <- unname(param["BayesianDinucleotide"])
selected_lambda <- unname(param["Combined"])
cat("\nFitting Bayesian models...\n")

bayesian_models <- fit_bayesian_training_models(
  cfg = cfg,
  pwm_kappa = selected_pwm_kappa,
  dinucleotide_kappa = selected_dinucleotide_kappa,
  output_dir = file.path(model_dir, "bayesian")
)

saveRDS(
  bayesian_models,
  file.path(model_dir, "bayesian_models.rds")
)

cat("Bayesian models fitted.\n")

frozen <- c(file.path(model_dir, c("empirical_models.rds", "bayesian_models.rds")), file.path(cv_dir, "selected_parameters.csv"), train_path, prior_path)
saveRDS(tools::md5sum(frozen), file.path(output_dir, "freeze_hashes.rds"))
