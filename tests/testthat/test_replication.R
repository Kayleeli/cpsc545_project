source("../../R/cross_validation.R")
source("../../R/fast_evaluation.R")

# run model scripts in clean processes with isolated synthetic inputs and outputs
test_that("model scripts reproduce without workspace objects or production data", {
  root <- normalizePath("../..", winslash = "/")
  scratch <- tempfile("model-smoke-")
  dir.create(scratch)
  on.exit(unlink(scratch, recursive = TRUE), add = TRUE)
  cfg <- read_config(file.path(root, "config/config.yaml"))
  cfg$seed <- 73L
  cfg$evaluation$sizes <- 10L
  cfg$evaluation$repetitions <- 1L
  cfg$evaluation$folds <- 2L
  cfg$evaluation$lambda <- c(0, 0.5, 1)
  for (name in names(cfg$paths)) cfg$paths[[name]] <- file.path(scratch, name)
  for (name in c("splits", "reference")) dir.create(cfg$paths[[name]])
  config <- file.path(scratch, "config.yaml")
  yaml::write_yaml(cfg, config)
  motif <- "TGGCCACCAGGGGGCGCTA"
  counts <- vapply(strsplit(motif, "")[[1]], function(base) 1L + 20L * (c("A", "C", "G", "T") == base), integer(4))
  writeLines(c(">MA0139.1 synthetic fixture", vapply(seq_len(4), function(i) {
    paste0(c("A", "C", "G", "T")[i], " [ ", paste(counts[i, ], collapse = " "), " ]")
  }, character(1))), file.path(cfg$paths$reference, "MA0139.1.jaspar"))
  cfg$jaspar$md5 <- unname(tools::md5sum(file.path(cfg$paths$reference, "MA0139.1.jaspar")))
  yaml::write_yaml(cfg, config)
  holdout <- file.path(cfg$paths$splits, "test.rds")
  writeLines("unreadable holdout sentinel", holdout)
  holdout_digest <- tools::md5sum(holdout)
  set.seed(73)
  train <- do.call(rbind, lapply(seq_len(12), function(i) {
    positive <- paste0(paste(sample(c("A", "C", "G", "T"), 41, TRUE), collapse = ""), motif,
      paste(sample(c("A", "C", "G", "T"), 41, TRUE), collapse = ""))
    negative <- paste(sample(strsplit(positive, "")[[1]]), collapse = "")
    start <- i * 1000 + c(0, 200)
    data.frame(sequence_id = paste0(i, c("p", "n")), sequence = c(positive, negative),
      label = c("positive", "negative"), chromosome = "chr1", start = start, end = start + 100,
      strand = ".", group = "chr1", source = "synthetic", pair_id = paste0("pair", i),
      cv_group = paste0("group", i), split = "train")
  }))
  saveRDS(train, file.path(cfg$paths$splits, "train.rds"))
  tampered <- cfg
  tampered$jaspar$md5 <- strrep("0", 32)
  expect_error(run_fast_comparison(tampered, file.path(scratch, "rejected")), "checksum")
  old <- Sys.getenv("CTCF_CONFIG", unset = NA_character_)
  Sys.setenv(CTCF_CONFIG = config)
  on.exit(if (is.na(old)) Sys.unsetenv("CTCF_CONFIG") else Sys.setenv(CTCF_CONFIG = old), add = TRUE)
  scripts <- c("04_train_pwm.R", "05_train_dinucleotide_markov.R",
    "06_compare_pwm_dinucmarkov.R", "07_combined_evaluation.R", "08_compare_models_fast.R")
  committed <- list.files(file.path(root, "results/comparison"), full.names = TRUE)
  before <- tools::md5sum(committed)
  run <- function(script) {
    log <- file.path(scratch, paste0(script, ".log"))
    executable <- if (.Platform$OS.type == "windows") "Rscript.exe" else "Rscript"
    status <- system2(file.path(R.home("bin"), executable), shQuote(file.path(root, "scripts", script)),
      stdout = log, stderr = log)
    expect_equal(status, 0L, info = paste(readLines(log, warn = FALSE), collapse = "\n"))
  }
  previous <- getwd()
  setwd(root)
  on.exit(setwd(previous), add = TRUE)
  for (script in scripts) run(script)
  pwm <- readRDS(file.path(cfg$paths$models, "pwm_model.rds"))
  markov <- readRDS(file.path(cfg$paths$models, "dinuc_markov_model.rds"))
  expect_equal(pwm$n_training, 12)
  expect_equal(markov$n_training, 12)
  expect_equal(unname(apply(markov$transition_probs, c(1, 2), sum)), matrix(1, 18, 4))
  separate <- read.csv(file.path(cfg$paths$comparison, "all_fold_metrics.csv"))
  combined <- read.csv(file.path(cfg$paths$comparison, "combined_fold_metrics.csv"))
  fast <- file.path(cfg$paths$comparison, "fast")
  expect_equal(read.csv(file.path(fast, "all_fold_metrics.csv")), separate, tolerance = 1e-12)
  expect_equal(read.csv(file.path(fast, "combined_fold_metrics.csv")), combined, tolerance = 1e-12)
  expect_equal(nrow(separate), 4)
  expect_equal(nrow(combined), 6)
  for (metric in c("AUPRC", "AUROC")) {
    expect_true(all(is.finite(separate[[metric]])))
    expect_equal(combined[combined$lambda == 0, metric], separate[separate$model == "Markov", metric])
    expect_equal(combined[combined$lambda == 1, metric], separate[separate$model == "PWM", metric])
  }
  run("06_compare_pwm_dinucmarkov.R")
  expect_identical(read.csv(file.path(cfg$paths$comparison, "all_fold_metrics.csv")), separate)
  expect_identical(tools::md5sum(committed), before)
  expect_identical(tools::md5sum(holdout), holdout_digest)
})
