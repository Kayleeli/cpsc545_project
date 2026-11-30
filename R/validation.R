# chromosome-level intervals describe sensitivity conditional on the already frozen fits
plot_chromosome_effects <- function(intervals, size = max(intervals$sample_size)) {
  par(mfrow = c(1, 2), family = "sans", mar = c(4, 9, 2, 1), mgp = c(2.6, .6, 0), las = 1)
  models <- setdiff(names(model_labels), "PWM")
  for (metric in c("delta_auprc", "delta_auroc")) {
    rows <- intervals[intervals$sample_size == size & intervals$metric == metric, ]
    rows <- rows[match(models, rows$model), ]
    plot(range(rows$lower_95, rows$upper_95, 0), c(.5, 4.5), type = "n", yaxt = "n",
      xlab = paste("Difference in", toupper(sub("delta_", "", metric))), ylab = "", bty = "n",
      main = paste(if (metric == "delta_auprc") "A  AUPRC" else "B  AUROC",
        "(n =", size, ")"))
    axis(2, at = 1:4, labels = model_labels[models], tick = FALSE, cex.axis = .85)
    abline(v = 0, lty = 2, col = "#8A99A6")
    segments(rows$lower_95, 1:4, rows$upper_95, 1:4, col = model_colors[models], lwd = 2)
    points(rows$effect, 1:4, col = model_colors[models], pch = model_points[models], cex = 1.1)
  }
}

# reconstruct saved metrics before calculating chromosome sensitivity
audit_cached_scores <- function(experiment, frozen, test, catalog, saved) {
  evaluation <- file.path(experiment, "test_evaluation")
  chromosomes <- sort(unique(test$chromosome))
  results <- list()
  index <- 0L
  for (path in frozen$model_files) {
    score_path <- paste0("scores/", basename(path))
    hash <- catalog$md5[catalog$root == "test_evaluation" & catalog$path == score_path]
    if (length(hash) != 1L) {
      stop("missing score hash")
    }
    if (unname(md5sum(file.path(evaluation, score_path))) != hash) {
      stop("score cache changed")
    }
    cache <- readRDS(file.path(evaluation, score_path))
    if (!identical(cache$sequence_id, test$sequence_id) || !identical(cache$label, test$label)) {
      stop("score rows differ")
    }
    if (!is.matrix(cache$scores) || nrow(cache$scores) != nrow(test) ||
        !setequal(colnames(cache$scores),
          names(model_labels)) || any(!is.finite(cache$scores))) stop("invalid score cache")
    bundle <- readRDS(file.path(experiment, path))
    for (model in colnames(cache$scores)) {
      measured <- calculate_metrics(test$label, cache$scores[, model])
      expected <- saved[saved$sample_size == bundle$sample_size &
        saved$repetition == bundle$repetition & saved$model == model, c("AUPRC", "AUROC")]
      if (nrow(expected) != 1L || max(abs(as.numeric(measured[1, ]) - as.numeric(expected[1,
        ]))) > 1e-12) {
        stop("cached metrics differ")
      }
      for (chromosome in chromosomes) {
        ids <- test$chromosome == chromosome
        index <- index + 1L
        results[[index]] <- data.frame(sample_size = bundle$sample_size,
          repetition = bundle$repetition,
          model, chromosome, n_positive = sum(ids & test$label == "positive"),
          n_negative = sum(ids & test$label == "negative"), calculate_metrics(test$label[ids],
            cache$scores[ids, model]))
      }
    }
  }
  do.call(rbind, results)
}

# average repetitions within chromosomes before forming paired effects
summarize_chromosome_effects <- function(chromosome_metrics) {
  chromosome_means <- aggregate(cbind(AUPRC, AUROC) ~ sample_size + model + chromosome,
    chromosome_metrics, mean)
  baseline <- chromosome_means[chromosome_means$model == "PWM", ]
  paired <- merge(chromosome_means[chromosome_means$model != "PWM", ], baseline,
    by = c("sample_size", "chromosome"), suffixes = c("", "_pwm"))
  paired$delta_auprc <- paired$AUPRC - paired$AUPRC_pwm
  paired$delta_auroc <- paired$AUROC - paired$AUROC_pwm
  list(means = chromosome_means, differences = paired)
}

# reuse the same chromosome resamples across every comparison
bootstrap_chromosome_effects <- function(paired, chromosomes) {
  set.seed(20261129)
  draws <- matrix(replicate(2000, sample(seq_along(chromosomes), replace = TRUE)),
    nrow = length(chromosomes))
  intervals <- list()
  index <- 0L
  for (size in sort(unique(paired$sample_size))) {
    for (model in unique(paired$model)) {
      rows <- paired[paired$sample_size == size & paired$model == model, ]
      rows <- rows[match(chromosomes, rows$chromosome), ]
      for (metric in c("delta_auprc", "delta_auroc")) {
        values <- rows[[metric]]
        boot <- colMeans(matrix(values[draws], nrow = length(chromosomes)))
        bounds <- quantile(boot, c(.025, .975), names = FALSE)
        index <- index + 1L
        intervals[[index]] <- data.frame(sample_size = size, model, metric, effect = mean(values),
          lower_95 = bounds[1], upper_95 = bounds[2], chromosomes = length(values),
            bootstrap_draws = ncol(draws))
      }
    }
  }
  do.call(rbind, intervals)
}

# keep the unchanged motif and theoretical chance references separate
audit_reference_models <- function(test, cfg) {
  prior_path <- file.path(cfg$paths$reference, paste0(cfg$jaspar$motif_id, ".jaspar"))
  prior <- load_jaspar_pwm(prior_path, cfg$pwm_pseudocount)
  fixed <- structure(list(pwm = prior, background = unlist(cfg$background),
    motif_length = nrow(prior)), class = "bayesian_pwm")
  scores <- score_bayesian_model(test$sequence, fixed, cfg$evaluation$batch)
  reference <- calculate_metrics(test$label, scores)
  reference$model <- "fixed JASPAR"
  constant <- calculate_metrics(test$label, rep(0, nrow(test)))
  chance <- data.frame(model = "constant score", expected_AUPRC = mean(test$label == "positive"),
    measured_AUROC = constant$AUROC, davis_goadrich_defined = is.finite(constant$AUPRC),
      n_test = nrow(test))
  reference$n_test <- nrow(test)
  list(reference = reference, chance = chance, prior_path = prior_path)
}

# retain filtering and gc summaries without changing the prepared data
audit_preprocessing <- function(train, test, cfg) {
  raw_path <- file.path(cfg$paths$raw, paste0(cfg$encode$peak_file, ".bed.gz"))
  if (unname(md5sum(raw_path)) != cfg$encode$md5) {
    stop("raw peak input changed")
  }
  peaks <- read_peaks(raw_path)
  peak_counts <- data.frame(stage = c("raw peak rows", "primary chromosome peaks",
    "unique primary summits", "retained positive windows"),
    n = c(nrow(read.delim(raw_path, header = FALSE)), nrow(peaks),
      nrow(unique(peaks[c("chromosome", "summit")])),
        sum(train$label == "positive") + sum(test$label == "positive")))
  all_windows <- rbind(train, test)
  qc <- do.call(rbind, lapply(split(all_windows, interaction(all_windows$split,
    all_windows$label)), function(rows) {
    gc <- gc_count(rows$sequence) / nchar(rows$sequence)
    data.frame(partition = rows$split[1], label = rows$label[1], n = nrow(rows),
      mean_gc = mean(gc), sd_gc = sd(gc), chromosomes = length(unique(rows$chromosome)))
  }))
  list(peak_counts = peak_counts, qc = qc)
}

# old experiments retain their original source hashes after the orchestration change
load_recorded_experiment <- function(cfg, experiment) {
  record <- readRDS(file.path(experiment, "frozen_manifest.rds"))
  loader <- load_frozen_experiment
  scope <- new.env(parent = environment(loader))
  scope$experiment_code_hashes <- function(paths) {
    hashes <- experiment_code_hashes(paths)
    for (path in paths) {
      archive <- file.path("R/frozen_source", path)
      if (hashes[[path]] != record$code[[path]] && file.exists(archive)) {
        old <- experiment_code_hashes(archive)[[1]]
        if (identical(old, record$code[[path]])) hashes[[path]] <- old
      }
    }
    hashes
  }
  environment(loader) <- scope
  loader(cfg, experiment)
}
