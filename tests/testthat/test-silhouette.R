# Tests for silhouette_scores(): the procedure the Clusterer uses to choose
# the clustering resolution, exposed for any labelling of the cells.

sil_data <- function(seed = 1, cells = 150, dims = 10) {
  set.seed(seed)
  grp <- rep(1:3, length.out = cells)
  emb <- matrix(rnorm(cells * dims), cells, dims,
                dimnames = list(paste0("c", seq_len(cells)), paste0("d", seq_len(dims))))
  emb[, 1:3] <- emb[, 1:3] + 2 * outer(grp, 1:3, function(g, k) (g == k) * 1)
  labels <- data.frame(res.0.1 = factor(ifelse(grp == 1, 0, 1)),
                       res.0.2 = factor(grp - 1),
                       res.0.3 = factor(sample(0:4, cells, replace = TRUE)),
                       row.names = rownames(emb))
  list(emb = emb, labels = labels)
}

# The Clusterer's silhouette procedure as implemented before it was made a
# function, kept here as an independent reference.
reference_silhouette <- function(emb, clust, n_sub = 100, size = 1000) {
  mat <- as.data.frame(t(emb))
  scores <- matrix(NA, n_sub, ncol(clust))
  for (j in seq_len(ncol(clust))) {
    for (i in seq_len(n_sub)) {
      idx <- sample(seq_len(ncol(mat)), min(size, ncol(mat)))
      d <- as.dist(1 - cor(as.matrix(mat[, idx]), method = "pearson"))
      cl <- clust[idx, j]
      scores[i, j] <- if (length(unique(cl)) <= 1) 0 else
        mean(cluster::silhouette(as.numeric(cl), d)[, "sil_width"])
    }
  }
  list(means = colMeans(scores, na.rm = TRUE), sd = apply(scores, 2, sd, na.rm = TRUE))
}

test_that("silhouette scores equal the reference procedure exactly", {
  d <- sil_data()
  for (size in c(40, 1000)) {
    set.seed(7)
    ref <- reference_silhouette(d$emb, d$labels, n_sub = 20, size = size)
    set.seed(7)
    got <- silhouette_scores(d$emb, d$labels, n_subsamples = 20, subsample_size = size)
    expect_identical(unname(got$means), ref$means)
    expect_identical(unname(got$sd), ref$sd)
    expect_named(got$means, names(d$labels))
  }
})

test_that("`seed` gives the scores of set.seed(seed) and leaves the caller's random numbers unchanged", {
  d <- sil_data()
  set.seed(11)
  ref <- silhouette_scores(d$emb, d$labels, n_subsamples = 10, subsample_size = 50)
  set.seed(99)
  before <- .Random.seed
  got <- silhouette_scores(d$emb, d$labels, n_subsamples = 10, subsample_size = 50, seed = 11)
  expect_identical(got, ref)
  expect_identical(.Random.seed, before)
})

test_that("labels can be a vector, a factor, characters or a matrix, with the same result", {
  d <- sil_data()
  s <- function(lab) silhouette_scores(d$emb, lab, n_subsamples = 5, subsample_size = 60, seed = 1)
  ref <- s(d$labels["res.0.2"])
  expect_identical(unname(s(d$labels$res.0.2)$means), unname(ref$means))
  expect_identical(unname(s(as.character(d$labels$res.0.2))$means), unname(ref$means))
  expect_identical(unname(s(paste0("k", d$labels$res.0.2))$means), unname(ref$means))
  m <- s(as.matrix(d$labels))
  expect_identical(unname(m$means), unname(s(d$labels)$means))
  expect_named(m$means, names(d$labels))
  expect_null(names(s(d$labels$res.0.2)$means))
})

test_that("a single cluster scores 0", {
  d <- sil_data()
  expect_identical(unname(silhouette_scores(d$emb, rep("a", nrow(d$emb)), n_subsamples = 3,
                                            subsample_size = 20, seed = 1)$means), 0)
})

test_that("invalid input is rejected", {
  d <- sil_data()
  expect_error(silhouette_scores(d$emb, d$labels[-1, ]), "one value per cell")
  lab <- d$labels
  lab$res.0.1[3] <- NA
  expect_error(silhouette_scores(d$emb, lab), "missing values")
  expect_error(silhouette_scores(d$emb[, 1, drop = FALSE], d$labels), "at least 2")
  expect_error(silhouette_scores(d$emb, d$labels, n_subsamples = 0), "n_subsamples")
  expect_error(silhouette_scores(d$emb, d$labels, subsample_size = 1), "subsample_size")
  expect_error(silhouette_scores(d$emb, d$labels, seed = -1), "seed")
})

test_that("the Clusterer's silhouette scores are those of silhouette_scores() with its seed", {
  d <- sil_data(cells = 120)
  m <- t(d$emb)   # features x cells: the dimensions double as features
  o <- suppressWarnings(CreateSeuratObject(as(abs(m) * 10, "CsparseMatrix")))
  o <- SetAssayData(o, layer = "scale.data", new.data = m)
  VariableFeatures(o) <- rownames(m)
  cl <- Clusterer$new(o, resolutions = c(0.4, 0.8, 1.2), dims = 1:9, seed = 5)
  suppressWarnings(cl$run_clustering())
  res <- cl$calc_silhouette_scores()
  cols <- paste0("RNA_snn_res.", c(0.4, 0.8, 1.2))
  direct <- silhouette_scores(Embeddings(cl$seurat_obj, "pca")[, 1:9], cl$seurat_obj@meta.data[, cols],
                              seed = 5)
  expect_identical(res$mean_scores, unname(direct$means))
  expect_identical(res$sd_scores, unname(direct$sd))
  expect_identical(res$best_resolution, c(0.4, 0.8, 1.2)[max(which(direct$means == max(direct$means)))])
  # and those of the reference procedure
  set.seed(5)
  ref <- reference_silhouette(Embeddings(cl$seurat_obj, "pca")[, 1:9], cl$seurat_obj@meta.data[, cols])
  expect_identical(res$mean_scores, ref$means)
})

test_that("the Clusterer ignores resolutions without a defined score, and stops if none has one", {
  d <- sil_data(cells = 60)
  o <- suppressWarnings(CreateSeuratObject(as(abs(t(d$emb)) * 10, "CsparseMatrix")))
  emb <- d$emb
  colnames(emb) <- paste0("PC_", seq_len(ncol(emb)))
  o[["pca"]] <- SeuratObject::CreateDimReducObject(embeddings = emb, key = "PC_", assay = "RNA")
  singletons <- factor(seq_len(ncol(o)))            # every cell its own cluster: undefined
  o$RNA_snn_res.0.5 <- singletons
  o$RNA_snn_res.1 <- d$labels$res.0.2
  cl <- Clusterer$new(o, resolutions = c(0.5, 1), dims = 1:10, seed = 3)
  expect_warning(res <- cl$calc_silhouette_scores(), "resolution\\(s\\) 0.5; they are not considered")
  expect_true(is.na(res$mean_scores[1]))
  expect_identical(res$best_resolution, 1)
  cl$seurat_obj$RNA_snn_res.1 <- singletons
  expect_error(cl$calc_silhouette_scores(), "No resolution has a defined mean silhouette score")
})
