args <- commandArgs(TRUE)
if (length(args) != 2L) stop("Usage: verify_outputs.R actual_directory expected_directory")
files <- c("all_fold_metrics", "pwm_metrics", "markov_metrics", "comparison_summary",
  "combined_fold_metrics", "combined_summary")
summary <- lapply(files, function(name) {
  actual <- read.csv(file.path(args[1], paste0(name, ".csv")))
  expected <- read.csv(file.path(args[2], paste0(name, ".csv")))
  if (!isTRUE(all.equal(actual, expected, tolerance = 1e-12, check.attributes = FALSE))) {
    stop("Results differ: ", name)
  }
  numeric <- names(actual)[vapply(actual, is.numeric, logical(1))]
  difference <- max(abs(as.matrix(actual[numeric]) - as.matrix(expected[numeric])))
  data.frame(file = paste0(name, ".csv"), rows = nrow(actual), maximum_absolute_difference = difference)
})
print(do.call(rbind, summary), row.names = FALSE)
