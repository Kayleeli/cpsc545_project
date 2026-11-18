if (!file.exists("config/config.yaml")) stop("Run tests from the repository root.")
testthat::test_dir("tests/testthat", stop_on_failure = TRUE)
