for (name in c("sequence_utils", "pwm_model", "dinucleotide_model", "cross_validation", "fast_evaluation")) {
  source(paste0("../../R/", name, ".R"))
}

leakage_fixture <- function() {
  data <- data.frame(sequence_id = paste0("row", 1:8), label = rep(c("positive", "negative"), 4),
    sequence = c("AACGTACG", "TGCATGCA", "TTTTAACG", "CCGGTTAA", "CGTTACCC", "GGCCTTAA", "TTAACGTT", "ATGCCGTA"),
    pair_id = rep(paste0("pair", 1:4), each = 2), cv_group = rep(paste0("group", 1:4), each = 2), split = "train")
  cfg <- list(pwm_pseudocount = 1, dinucleotide_pseudocount = 0.5)
  background <- c(A = 0.25, C = 0.25, G = 0.25, T = 0.25)
  reference <- estimate_pwm_probs(count_motifs(rep("AACG", 5)))
  cache <- function(x) {
    x <- x[x$label == "positive", ]
    hits <- fast_align_motifs(x, reference, background)
    setNames(hits$aligned_motif, hits$sequence_id)
  }
  list(data = data, cfg = cfg, background = background, reference = reference, cache = cache)
}

# poison validation sequences, labels and cached entries without changing fitted parameters
test_that("validation information cannot change a fold model", {
  x <- leakage_fixture()
  training <- x$data[1:4, ]
  validation <- x$data[5:8, ]
  baseline <- fit_fast_models(training, x$cache(x$data), x$cfg)
  poisoned <- x$data
  poisoned$sequence[5:8] <- c("TTTTTTTT", "AAAAAAAA", "CCCCCCCC", "GGGGGGGG")
  poisoned$label[5:8] <- rev(poisoned$label[5:8])
  expect_identical(fit_fast_models(training, x$cache(poisoned), x$cfg), baseline)
  cache <- x$cache(x$data)
  cache[names(cache) %in% validation$sequence_id] <- "TTTT"
  expect_identical(fit_fast_models(training, cache, x$cfg), baseline)
  validate_fast_fold(training, validation)
  changed <- training
  changed$sequence[1] <- "CCCCCCCC"
  expect_false(identical(fit_fast_models(changed, x$cache(changed), x$cfg), baseline))
})

# reject shared identifiers, matched pairs and overlap groups across a fold boundary
test_that("fold guards reject leakage and final-test rows", {
  x <- leakage_fixture()
  training <- x$data[1:4, ]
  validation <- x$data[5:8, ]
  expect_true(validate_fast_fold(training, validation))
  for (field in c("sequence_id", "pair_id", "cv_group")) {
    bad <- validation
    bad[[field]][1] <- training[[field]][1]
    expect_error(validate_fast_fold(training, bad), field)
  }
  bad <- training
  bad$split[1] <- "test"
  expect_error(fit_fast_models(bad, x$cache(x$data), x$cfg), "training rows only")
  expect_error(validate_fast_fold(training, bad), "training rows only")
  cache <- x$cache(x$data)
  expect_error(fit_fast_models(training, cache[-1], x$cfg), "cached alignments")
  bad <- validation
  bad$sequence[1] <- training$sequence[1]
  expect_error(validate_fast_fold(training, bad), "duplicate sequences")
  bad$sequence[1] <- reverse_complement(training$sequence[1])
  expect_error(validate_fast_fold(training, bad), "duplicate sequences")
})

# verify cached alignment is a pointwise transform under a fixed external reference
test_that("cached reference alignment is independent of other rows and labels", {
  x <- leakage_fixture()
  positive <- x$data[x$data$label == "positive", ]
  together <- fast_align_motifs(positive, x$reference, x$background)$aligned_motif
  alone <- vapply(seq_len(nrow(positive)), function(i) {
    fast_align_motifs(positive[i, ], x$reference, x$background)$aligned_motif
  }, character(1))
  expect_identical(together, unname(alone))
  reordered <- fast_align_motifs(positive[4:1, ], x$reference, x$background)$aligned_motif
  expect_identical(together, rev(reordered))
})
