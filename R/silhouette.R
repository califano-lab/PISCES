#' Silhouette Scores of Clusterings, as Used to Choose the Resolution
#'
#' @description
#' Scores one or more clusterings (or any labellings) of the same cells by
#' mean silhouette width, with the procedure [Clusterer]`$calc_silhouette_scores()`
#' uses to choose the clustering resolution: for each labelling in turn,
#' `n_subsamples` times, `subsample_size` cells (all cells if fewer) are drawn
#' at random without replacement, the distance between two cells is
#' 1 - the Pearson correlation of their coordinates in `embeddings`, and the
#' silhouette widths of the drawn cells are averaged. A draw in which the
#' cells carry a single label scores 0. The result is the mean and standard
#' deviation over the draws.
#'
#' Called with the PCA embeddings (PCs `dims`) and the `<assay>_snn_res.*`
#' columns of the object's metadata, after `set.seed(seed)` or with
#' `seed = seed`, it returns the scores the [Clusterer] computes with that
#' seed.
#'
#' @param embeddings     Numeric matrix, cells x dimensions (e.g.
#'                       `Embeddings(object, "pca")[, 1:50]`).
#' @param labels         One labelling (a vector or factor with one value per
#'                       cell), or a data frame or matrix with one column per
#'                       labelling, in the row order of `embeddings`. Missing
#'                       values are not allowed.
#' @param n_subsamples   Number of random draws per labelling.
#' @param subsample_size Cells per draw.
#' @param seed           Seed set before the first draw; the caller's random
#'                       number stream is restored afterwards. NULL (default):
#'                       draw from the current stream.
#'
#' @return A list with `means` and `sd`: the mean and standard deviation of
#'         the mean silhouette width over the draws, one value per labelling
#'         (named by the columns of `labels`, if it has column names).
#' @examples
#' set.seed(1)
#' emb <- rbind(matrix(rnorm(200, mean = 0), 40), matrix(rnorm(200, mean = 3), 40))
#' emb[, 1] <- emb[, 1] * c(rep(1, 40), rep(-1, 40))
#' labels <- data.frame(two = rep(c("a", "b"), each = 40),
#'                      random = sample(c("a", "b"), 80, replace = TRUE))
#' silhouette_scores(emb, labels, n_subsamples = 10, subsample_size = 50,
#'                   seed = 42)
#' @export
silhouette_scores <- function(embeddings, labels, n_subsamples = 100,
                              subsample_size = 1000, seed = NULL) {
  if (is.data.frame(embeddings)) embeddings <- as.matrix(embeddings)
  if (!is.matrix(embeddings) || !is.numeric(embeddings) || ncol(embeddings) < 2) {
    stop("`embeddings` must be a numeric matrix, cells x dimensions, with at least 2 dimensions.",
         call. = FALSE)
  }
  label_names <- if (is.data.frame(labels) || is.matrix(labels)) colnames(labels) else NULL
  labels <- if (is.data.frame(labels)) as.list(labels) else
    if (is.matrix(labels)) lapply(seq_len(ncol(labels)), function(j) labels[, j]) else list(labels)
  if (length(labels) == 0) stop("`labels` has no labelling.", call. = FALSE)
  if (any(lengths(labels) != nrow(embeddings))) {
    stop("`labels` must have one value per cell (row of `embeddings`, ",
         nrow(embeddings), " cells).", call. = FALSE)
  }
  if (any(vapply(labels, anyNA, logical(1)))) stop("`labels` has missing values.", call. = FALSE)
  check_whole_number(n_subsamples, "n_subsamples")
  check_whole_number(subsample_size, "subsample_size", minimum = 2)
  if (!is.null(seed)) {
    check_whole_number(seed, "seed", minimum = 0)
    restore_rng <- seed_rng(seed)
    on.exit(restore_rng(), add = TRUE)
  }
  # Integer codes of each labelling (for a factor, its level codes); the
  # silhouette depends only on which cells share a code.
  codes <- lapply(labels, function(x) as.numeric(if (is.factor(x)) x else factor(x)))
  coords <- t(embeddings)   # dimensions x cells
  n_cells <- ncol(coords)
  scores <- matrix(NA_real_, n_subsamples, length(codes))
  for (j in seq_along(codes)) {
    for (i in seq_len(n_subsamples)) {
      idx <- sample(seq_len(n_cells), min(subsample_size, n_cells))
      scores[i, j] <- mean_silhouette_width(codes[[j]][idx],
                                            pearson_distance(coords[, idx, drop = FALSE]))
    }
  }
  means <- colMeans(scores, na.rm = TRUE)
  sds <- apply(scores, 2, sd, na.rm = TRUE)
  names(means) <- names(sds) <- label_names
  list(means = means, sd = sds)
}

# Mean Silhouette Width of One Labelling
#
# @param codes    Integer cluster codes of the cells.
# @param distance A `dist` object between the same cells.
#
# @return         The mean silhouette width; 0 for a single cluster, NA when
#                 the silhouette is undefined (every cell its own cluster).
mean_silhouette_width <- function(codes, distance) {
  if (length(unique(codes)) <= 1) return(0)
  widths <- silhouette(codes, distance)
  if (!is.matrix(widths)) return(NA_real_)
  mean(widths[, "sil_width"])
}
