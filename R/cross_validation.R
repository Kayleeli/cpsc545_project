#' validate one positive/negative pair per match and intact overlap groups
#' @param data prepared windows including pair_id and cv_group
#' @param cfg project configuration
#' @return invisibly true or a validation error
validate_pairs <- function(data, cfg) {
  validate_sequences(data[setdiff(names(data), "split")], cfg$positive$window_length)
  cells <- c("pair_id", "cv_group")

  # check required identifier columns exist and are non-empty
  if (!all(cells %in% names(data)) || anyNA(data[cells]) ||
      !all(vapply(data[cells], function(x) is.character(x) && all(nzchar(x)), logical(1)))) {
    stop("Missing matched-pair or overlap-group identifiers. Rerun preparation.")
  }
  positive <- data[data$label == "positive", ]
  negative <- data[data$label == "negative", ]
  matched <- match(positive$pair_id, negative$pair_id)

  # check matched pairs alignment and properties
  if (anyDuplicated(positive$pair_id) || anyDuplicated(negative$pair_id) || anyNA(matched) ||
      !identical(positive$cv_group, negative$cv_group[matched]) ||
      !identical(positive$chromosome, negative$chromosome[matched]) ||
      ("split" %in% names(data) && !identical(positive$split, negative$split[matched]))) {
    stop("Matched pairs disagree on counts, chromosome, overlap group or partition.")
  }

  # verify gc content tolerance between pairs
  if (any(abs(gc_count(positive$sequence) - gc_count(negative$sequence[matched])) /
          cfg$positive$window_length > cfg$negative$gc_tolerance + 1e-9)) {
    stop("At least one pair exceeds the configured GC tolerance.")
  }

  # ensure cv groups do not span multiple chromosomes
  if (anyDuplicated(unique(data[c("cv_group", "chromosome")])$cv_group)) {
    stop("A CV group spans multiple chromosomes.")
  }
  sorted <- positive[order(positive$chromosome, positive$start), ]
  i <- seq_len(nrow(sorted) - 1L)
  overlaps <- sorted$chromosome[i] == sorted$chromosome[i + 1L] &
    sorted$end[i] >= sorted$start[i + 1L]

  # verify cv groups do not split overlapping windows
  if (any(overlaps & sorted$cv_group[i] != sorted$cv_group[i + 1L])) {
    stop("CV groups divide overlapping positive windows.")
  }
  invisible(TRUE)
}

# stop if any rows come from outside the training partition
require_training <- function(data) {

  # check that data contains only training rows
  if (!is.data.frame(data) || !nrow(data) || !all(c("split", "label", "cv_group") %in% names(data)) ||
      !all(data$split %in% "train")) stop("This operation requires training rows only.")
}

#' draw a seeded exact-size subset of complete balanced training groups
#' @param data training windows validated by validate_pairs()
#' @param size requested positive count
#' @param seed integer seed
#' @return data frame containing complete training groups
sample_training_groups <- function(data, size, seed) {
  require_training(data)
  sizes <- table(data$cv_group[data$label == "positive"])

  # validate training size and seed parameters
  if (!whole(size, 1L) || size > sum(sizes) || !whole(seed, 0L)) stop("Invalid training size or seed.")
  set.seed(seed, kind = "Mersenne-Twister", normal.kind = "Inversion", sample.kind = "Rejection")
  groups <- sample(names(sizes))

  # record first path to each reachable sum
  previous <- rep(NA_integer_, size + 1L)
  previous[1L] <- 0L
  chosen <- character(size + 1L)
  for (group in groups) {
    step <- sizes[[group]]
    reachable <- which(!is.na(previous)) - 1L
    next_sum <- reachable[reachable + step <= size] + step
    next_sum <- next_sum[is.na(previous[next_sum + 1L])]
    previous[next_sum + 1L] <- next_sum - step
    chosen[next_sum + 1L] <- group
    if (!is.na(previous[size + 1L])) break
  }

  # check if exact training size is feasible
  if (is.na(previous[size + 1L])) stop("Exact requested training size is infeasible with complete groups: ", size)
  selected <- character()
  remaining <- size

  # reconstruct selected groups from dynamic programming table
  while (remaining > 0L) {
    selected <- c(selected, chosen[remaining + 1L])
    remaining <- previous[remaining + 1L]
  }
  data[data$cv_group %in% selected, ]
}

#' assign whole balanced training groups to stratified validation folds
#' @param data training windows validated by validate_pairs()
#' @param folds number of folds, at least two
#' @param seed integer seed for group and fold ties
#' @return integer fold id for each row
assign_cv_folds <- function(data, folds = 5L, seed = 2026L) {
  require_training(data)
  sizes <- table(data$cv_group[data$label == "positive"])

  # validate fold count and seed parameters
  if (!whole(folds, 2L) || folds > length(sizes) || !whole(seed, 0L)) {
    stop("Insufficient overlap groups for the requested cross-validation folds or invalid seed.")
  }
  set.seed(seed, kind = "Mersenne-Twister", normal.kind = "Inversion", sample.kind = "Rejection")
  groups <- sample(names(sizes))
  groups <- groups[order(sizes[groups], decreasing = TRUE)]
  load <- integer(folds)
  order <- sample.int(folds)
  fold_by_group <- setNames(integer(length(groups)), groups)

  # greedily assign groups to balance fold loads
  for (group in groups) {
    fold <- order[which.min(load[order])]
    fold_by_group[group] <- fold
    load[fold] <- load[fold] + sizes[[group]]
  }
  unname(fold_by_group[data$cv_group])
}
