source("../../R/cross_validation.R")
source("../../R/fast_evaluation.R")

test_that("cv rejects shared pairs, groups and duplicate windows", {
  # distinct genomic groups can still contain the same sequence on either strand
  fit <- data.frame(split = "train", label = "positive", sequence_id = "a", pair_id = "p1",
    cv_group = "g1", sequence = "AAAAC")
  val <- data.frame(split = "train", label = "positive", sequence_id = "b", pair_id = "p2",
    cv_group = "g2", sequence = "AACCG")
  expect_invisible(validate_fast_fold(fit, val))
  expect_error(validate_fast_fold(fit, transform(val, pair_id = "p1")), "pair_id")
  expect_error(validate_fast_fold(fit, transform(val, cv_group = "g1")), "cv_group")
  expect_error(validate_fast_fold(fit, transform(val, sequence = "AAAAC")), "duplicate sequences")
  expect_error(validate_fast_fold(fit, transform(val, sequence = "GTTTT")), "duplicate sequences")
})

test_that("mixture endpoints match standalone window scores", {
  # asymmetric probabilities exercise the strand scan with distinct model scores
  bases <- c("A", "C", "G", "T")
  bg <- setNames(rep(0.25, 4), bases)
  pwm <- rbind(c(0.7, 0.1, 0.1, 0.1), c(0.1, 0.7, 0.1, 0.1))
  colnames(pwm) <- bases
  transitions <- array(0.25, c(1, 4, 4), dimnames = list(NULL, bases, bases))
  scores <- fast_model_scores(c("AACG", "TTTT"), pwm, bg, bg, transitions,
    lambda_values = c(0, 1))
  expect_false(identical(scores[, "PWM"], scores[, "Markov"]))
  expect_identical(scores[, "lambda_1"], scores[, "PWM"])
  expect_identical(scores[, "lambda_0"], scores[, "Markov"])
})
