library(jsonlite)
library(testthat)

if (!file.exists("config/config.yaml")) stop("Run tests from the repository root.")
test_dir("tests/testthat", stop_on_failure = TRUE)
