# saved cv is reused only when its inputs, settings and endpoint models agree
record_cv_inputs <- function(cfg) {
  root <- cfg$paths$comparison
  base <- read.csv(file.path(root, "all_fold_metrics.csv"))
  mix <- read.csv(file.path(root, "combined_fold_metrics.csv"))
  bayes <- read.csv(file.path(root, "bayesian_fold_metrics.csv"))
  keys <- c("sample_size", "repetition", "fold")
  for (model in c("PWM", "Markov")) {
    x <- base[base$model == model, c(keys, "AUPRC", "AUROC")]
    y <- bayes[bayes$model == paste0("Bayesian", if (model == "PWM") "PWM" else "Dinucleotide") &
      bayes$kappa == 0, c(keys, "AUPRC", "AUROC")]
    z <- mix[mix$lambda == if (model == "PWM") 1 else 0, c(keys, "AUPRC", "AUROC")]
    order_rows <- function(dat) dat[do.call(order, dat[keys]), ]
    if (!isTRUE(all.equal(order_rows(x), order_rows(y), tolerance = 1e-12, check.attributes = FALSE)) ||
        !isTRUE(all.equal(order_rows(x), order_rows(z), tolerance = 1e-12, check.attributes = FALSE))) {
      stop("cv endpoints disagree; rerun scripts 06-08 with the same inputs and settings")
    }
  }
  files <- sort(list.files(root, pattern = "[.]csv$"))
  inputs <- c(file.path(cfg$paths$splits, "train.rds"),
    file.path(cfg$paths$reference, paste0(cfg$jaspar$motif_id, ".jaspar")))
  record <- list(config = bayesian_manifest_config(cfg),
    inputs = as.list(setNames(unname(tools::md5sum(inputs)), c("train", "prior"))),
    files = as.list(experiment_hashes(root, files)),
    code = as.list(experiment_code_hashes(c(sort(list.files("R", pattern = "[.]R$", full.names = TRUE)),
      "scripts/06_compare_pwm_dinucmarkov.R", "scripts/07_combined_evaluation.R",
      "scripts/08_compare_bayesian_models_cv.R", "renv.lock"))))
  jsonlite::write_json(record, file.path(root, "cv_inputs.json"), pretty = TRUE, auto_unbox = TRUE)
}

# verify provenance before copying the cv tables into a new frozen experiment
read_cv_inputs <- function(cfg) {
  root <- cfg$paths$comparison
  record <- jsonlite::fromJSON(file.path(root, "cv_inputs.json"))
  if (!identical(record$config, jsonlite::fromJSON(jsonlite::toJSON(bayesian_manifest_config(cfg), auto_unbox = TRUE)))) stop("cv configuration changed")
  paths <- c(file.path(cfg$paths$splits, "train.rds"),
    file.path(cfg$paths$reference, paste0(cfg$jaspar$motif_id, ".jaspar")))
  if (!identical(setNames(unname(tools::md5sum(paths)), c("train", "prior")), unlist(record$inputs))) {
    stop("cv inputs changed; rerun scripts 04-09")
  }
  verify_experiment_hashes(root, unlist(record$files))
  if (!identical(experiment_code_hashes(names(record$code)), unlist(record$code))) stop("cv source changed")
  required <- c("pwm_model.rds", "dinuc_markov_model.rds", "aligned_train.rds",
    "bayesian/bayesian_pwm_model.rds", "bayesian/bayesian_dinucleotide_model.rds")
  if (!all(file.exists(file.path(cfg$paths$models, required)))) stop("run standalone training scripts 04, 05 and 09 first")
  record$standalone_models <- as.list(experiment_hashes(cfg$paths$models, required))
  record
}
