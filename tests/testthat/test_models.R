source("../../R/sequence_utils.R")
source("../../R/pwm_model.R")
source("../../R/dinucleotide_model.R")
source("../../R/combined_model.R")
source("../../R/model_evaluation.R")

# check that nucleotide labels control pfm parsing
test_that("pfm rows retain their nucleotide identities", {
  path <- tempfile()
  writeLines(c(">fixture", "T [ 0 4 ]", "G [ 0 0 ]", "C [ 0 0 ]", "A [ 4 0 ]"), path)
  pwm <- load_jaspar_pwm(path, pseudocount = 0)
  expect_equal(unname(pwm[, "A"]), c(1, 0))
  expect_equal(unname(pwm[, "T"]), c(0, 1))
  expect_error(load_jaspar_pwm(path, pseudocount = -1), "[Pp]seudocount")
})

# check configurable widths and conditional probability normalization
test_that("markov training supports the configured motif width", {
  counts <- count_dinucleotide_transitions(c("ACGT", "ACGA"))
  expect_equal(dim(counts), c(3L, 4L, 4L))
  expect_equal(unname(counts[3, "G", c("A", "T")]), c(1, 1))
  expect_equal(unname(apply(estimate_transition_probs(counts), c(1, 2), sum)), matrix(1, 3, 4))
  expect_error(count_dinucleotide_transitions(c("ACG", "ACGT")), "length")
  expect_error(estimate_transition_probs(counts, -1), "[Pp]seudocount")
})

# check mixture endpoints and impossible observations against analytic scores
test_that("mixture scores handle zero probabilities and endpoints", {
  pwm <- matrix(c(1, 0, 0, 0), 2, 4, byrow = TRUE, dimnames = list(NULL, c("A", "C", "G", "T")))
  background <- setNames(rep(0.25, 4), colnames(pwm))
  initial <- setNames(c(1, 0, 0, 0), colnames(pwm))
  transition <- array(rep(c(1, 0, 0, 0), each = 4), c(1, 4, 4), dimnames = list(NULL, names(initial), names(initial)))
  expect_equal(score_combined("AA", pwm, background, initial, transition, 0), log(16))
  expect_equal(score_combined("AA", pwm, background, initial, transition, 1), log(16))
  expect_identical(score_combined("CC", pwm, background, initial, transition, 0.5), -Inf)
  expect_identical(score_combined("CC", pwm, background, initial, transition, 1), -Inf)
})

# check reverse-strand scanning and orientation of aligned motifs
test_that("pwm scanning aligns reverse complements", {
  counts <- count_motifs(rep("AACG", 4))
  pwm <- estimate_pwm_probs(counts)
  background <- setNames(rep(0.25, 4), colnames(pwm))
  hit <- scan_pwm("TTCGTTT", pwm, background)
  expect_equal(hit$position, 3)
  expect_equal(hit$strand, "-")
  aligned <- align_motifs(data.frame(label = "positive", sequence = "TTCGTTT"), pwm, background)
  expect_equal(aligned$aligned_motif, "AACG")
})

# check that the restored metric dependency computes known classifications
test_that("evaluation computes perfect and tied rankings", {
  expect_true(requireNamespace("PRROC", quietly = TRUE))
  labels <- c("positive", "positive", "negative", "negative")
  perfect <- calculate_metrics(labels, c(4, 3, 2, 1))
  expect_equal(perfect$AUROC, 1)
  expect_equal(perfect$AUPRC, 1)
  tied <- calculate_metrics(labels, rep(1, 4))
  expect_equal(tied$AUROC, 0.5)
})
