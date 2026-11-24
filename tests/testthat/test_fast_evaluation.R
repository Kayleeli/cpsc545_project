for (name in c("sequence_utils", "pwm_model", "dinucleotide_model", "combined_model", "model_evaluation", "fast_evaluation")) {
  source(paste0("../../R/", name, ".R"))
}

# compare batch scores against the original scanners with asymmetric background
test_that("fast scores preserve both-strand model likelihoods", {
  set.seed(42)
  instances <- replicate(20, paste(sample(c("A", "C", "G", "T"), 4, TRUE), collapse = ""))
  windows <- replicate(9, paste(sample(c("A", "C", "G", "T"), 13, TRUE), collapse = ""))
  pwm <- estimate_pwm_probs(count_motifs(instances))
  initial <- estimate_initial_probs(instances)
  transitions <- estimate_transition_probs(count_dinucleotide_transitions(instances))
  background <- c(A = 0.1, C = 0.2, G = 0.3, T = 0.4)
  weights <- c(0, 0.25, 0.5, 0.75, 1)
  expected <- cbind(score_pwm_dataset(windows, pwm, background),
    score_markov_dataset(windows, initial, transitions, background),
    sapply(weights, function(weight) score_combined_dataset(windows, pwm, background, initial, transitions, weight)))
  for (batch in c(1, 2, 128)) {
    actual <- fast_model_scores(windows, pwm, background, initial, transitions, weights, batch)
    expect_equal(unname(actual), unname(expected), tolerance = 1e-12)
  }
  baseline <- fast_model_scores(windows, pwm, background, initial, transitions, numeric())
  expect_equal(unname(baseline), unname(expected[, 1:2]), tolerance = 1e-12)
})

# preserve the original leftmost and forward-strand tie rules
test_that("fast alignments preserve instances and tie handling", {
  pwm <- matrix(0.25, 4, 4, dimnames = list(NULL, c("A", "C", "G", "T")))
  background <- c(A = 0.25, C = 0.25, G = 0.25, T = 0.25)
  data <- data.frame(label = "positive", sequence = c("ACGTACGT", "TTTTAACG", "CGTTTTTT"))
  expect_identical(fast_align_motifs(data, pwm, background, 1), align_motifs(data, pwm, background))
  pwm <- estimate_pwm_probs(count_motifs(rep("AACG", 5)))
  expect_identical(fast_align_motifs(data, pwm, background), align_motifs(data, pwm, background))
})

# preserve impossible-sequence scores without changing mixture endpoints
test_that("fast mixtures retain negative infinity", {
  pwm <- matrix(c(1, 0, 0, 0), 2, 4, byrow = TRUE, dimnames = list(NULL, c("A", "C", "G", "T")))
  background <- c(A = 0.25, C = 0.25, G = 0.25, T = 0.25)
  initial <- c(A = 1, C = 0, G = 0, T = 0)
  transitions <- array(rep(c(1, 0, 0, 0), each = 4), c(1, 4, 4),
    dimnames = list(NULL, names(initial), names(initial)))
  scores <- fast_model_scores(c("CCCC", "AAAA"), pwm, background, initial, transitions)
  expect_true(all(scores[1, ] == -Inf))
  expect_equal(unname(scores[2, ]), rep(log(16), 7))
})

# reject inputs that cannot be evaluated by fixed-width batches
test_that("fast batches validate widths and canonical bases", {
  expect_error(fast_candidates(c("ACGT", "ACG"), 2), "equal-length")
  expect_error(fast_candidates("ACNT", 2), "canonical")
  expect_error(fast_candidates("AC", 4), "at least")
})
