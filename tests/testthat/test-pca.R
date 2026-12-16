# Tests for orient_pca(): the signs of the principal components are fixed, so
# results that depend on them (the Clusterer's silhouette scores) do not
# depend on the signs the PCA happens to return.

pca_object <- function(seed = 1, genes = 80, cells = 60, npcs = 8) {
  set.seed(seed)
  counts <- matrix(rpois(genes * cells, 4), genes, cells,
                   dimnames = list(paste0("g", seq_len(genes)), paste0("c", seq_len(cells))))
  counts[1:20, 1:30] <- counts[1:20, 1:30] + rpois(600, 6)
  o <- suppressWarnings(CreateSeuratObject(counts))
  o <- NormalizeData(o, verbose = FALSE)
  o <- ScaleData(o, features = rownames(o), verbose = FALSE)
  suppressWarnings(RunPCA(o, features = rownames(o), npcs = npcs, verbose = FALSE))
}

# Multiply the components in `which` by -1, as the SVD may do.
flip_pcs <- function(o, which, reduction = "pca") {
  red <- o[[reduction]]
  s <- rep(1, ncol(Embeddings(red)))
  s[which] <- -1
  red@cell.embeddings <- sweep(Embeddings(red), 2, s, `*`)
  red@feature.loadings <- sweep(SeuratObject::Loadings(red), 2, s, `*`)
  o[[reduction]] <- red
  o
}

test_that("orienting makes the largest loading of every component positive, and is idempotent", {
  o <- orient_pca(pca_object())
  l <- SeuratObject::Loadings(o, "pca")
  expect_true(all(apply(l, 2, function(v) v[which.max(abs(v))]) > 0))
  expect_identical(orient_pca(o), o)
})

test_that("orientation gives the same reduction whatever signs the PCA returned", {
  o <- pca_object()
  ref <- orient_pca(o)
  for (which in list(1, c(2, 5), 1:8, c(1, 3, 4, 7))) {
    flipped <- flip_pcs(o, which)
    expect_false(identical(Embeddings(flipped, "pca"), Embeddings(o, "pca")))
    oriented <- orient_pca(flipped)
    expect_identical(Embeddings(oriented, "pca"), Embeddings(ref, "pca"))
    expect_identical(SeuratObject::Loadings(oriented, "pca"), SeuratObject::Loadings(ref, "pca"))
  }
})

test_that("orientation changes signs only: distances between cells are unchanged exactly", {
  o <- pca_object()
  oriented <- orient_pca(flip_pcs(o, c(1, 2, 6)))
  expect_identical(abs(Embeddings(oriented, "pca")), abs(Embeddings(o, "pca")))
  expect_identical(as.matrix(dist(Embeddings(oriented, "pca"))), as.matrix(dist(Embeddings(o, "pca"))))
})

test_that("a reduction without loadings is oriented by its embeddings; bad input is rejected", {
  o <- pca_object()
  emb <- -Embeddings(o, "pca")
  colnames(emb) <- paste0("NOLD_", seq_len(ncol(emb)))
  o[["nold"]] <- SeuratObject::CreateDimReducObject(embeddings = emb, key = "NOLD_", assay = "RNA")
  e <- Embeddings(orient_pca(o, "nold"), "nold")
  expect_true(all(apply(e, 2, function(v) v[which.max(abs(v))]) > 0))
  expect_identical(abs(e), abs(emb))
  expect_error(orient_pca(o, "umap"), "No reduction")
  expect_error(orient_pca(emb), "Seurat object")
})

test_that("silhouette scores do not depend on the PC signs after orientation, but do before", {
  o <- pca_object()
  labels <- data.frame(a = rep(c("x", "y"), each = 30), b = rep(c("x", "y", "z"), 20))
  sil <- function(obj) {
    silhouette_scores(Embeddings(obj, "pca"), labels, n_subsamples = 5, subsample_size = 40, seed = 3)
  }
  ref <- sil(orient_pca(o))
  flipped <- flip_pcs(o, c(1, 3))
  expect_false(isTRUE(all.equal(sil(flipped), sil(o))))   # the silhouette distance is sign-dependent
  for (which in list(1, c(1, 3), 2:7)) {
    expect_identical(sil(orient_pca(flip_pcs(o, which))), ref)
  }
})

test_that("the Clusterer's PCA is oriented, so its silhouette scores do not depend on the PC signs", {
  o <- pca_object(cells = 80)
  VariableFeatures(o) <- rownames(o)
  cl <- Clusterer$new(o, resolutions = c(0.5, 1), dims = 1:8)
  suppressWarnings(cl$run_clustering())
  expect_identical(cl$seurat_obj, orient_pca(cl$seurat_obj))
  ref <- cl$calc_silhouette_scores()
  # The same object with some PC signs flipped and oriented again scores the same.
  cl$seurat_obj <- orient_pca(flip_pcs(cl$seurat_obj, c(1, 2, 4)))
  expect_identical(cl$calc_silhouette_scores(), ref)
})

test_that("the sign rule: the largest absolute loading, the first of exact ties; missing values", {
  m <- cbind(c(0.1, -0.9, 0.3), c(0.5, -0.5, 0.2), c(-0.5, 0.5, 0.2), c(0, 0, 0), c(NA, -2, 1))
  expect_identical(pc_signs(m), c(-1, 1, -1, 1, -1))
  expect_error(pc_signs(cbind(c(1, 2), c(NA, NA))), "Cannot orient component\\(s\\) 2")
  expect_error(pc_signs(cbind(c(1, 2), c(NaN, Inf))), "Cannot orient component\\(s\\) 2")
})
