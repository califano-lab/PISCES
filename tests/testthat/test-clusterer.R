# Unit tests for the Clusterer: PCA on small inputs and master regulators per class.
# Run from the repository root: Rscript -e 'testthat::test_dir("tests/testthat")'
suppressMessages({library(R6); library(Seurat); library(Matrix)})
local({ owd <- setwd(normalizePath(testthat::test_path("..", ".."))); on.exit(setwd(owd)); source("classes/clusterer.r", local = globalenv()) })

toy_activity <- function(n = 45, genes = 120, seed = 1) {
  set.seed(seed)
  grp <- rep(1:3, length.out = n)
  m <- matrix(rnorm(genes * n), genes, n, dimnames = list(paste0("r", 1:genes), paste0("c", 1:n)))
  m[1:30, grp != 1] <- m[1:30, grp != 1] + 3          # r1-r30 higher in groups 2 and 3
  m[31:60, grp == 1] <- m[31:60, grp == 1] + 3        # r31-r60 higher in group 1
  o <- CreateSeuratObject(as(abs(m) * 10, "CsparseMatrix"))
  o[["VIPER"]] <- CreateAssayObject(data = as(m, "CsparseMatrix"))
  DefaultAssay(o) <- "VIPER"
  o <- SetAssayData(o, assay = "VIPER", layer = "scale.data", new.data = m)
  VariableFeatures(o) <- rownames(m)
  Idents(o) <- factor(grp); o$seurat_clusters <- Idents(o)
  o
}

test_that("clustering runs on fewer than 50 cells", {
  cl <- Clusterer$new(toy_activity(n = 40), verbose = FALSE)
  expect_no_error(suppressWarnings(cl$run_clustering()))
  expect_lte(ncol(Embeddings(cl$seurat_obj, "pca")), 39)
})

test_that("top regulators: per class in the given order, each regulator once per cluster", {
  cl <- Clusterer$new(toy_activity(), verbose = FALSE)
  classes <- list(tfs = paste0("r", c(1:10, 31:40)), sig = paste0("r", c(11:20, 41:50)))
  res <- suppressMessages(cl$find_top_regulators(n_top_genes = 3, regulator_classes = classes))
  top <- res$top
  expect_false(anyDuplicated(paste(top$cluster, top$gene)) > 0)
  # a regulator that marks two clusters is kept for both (as on main)
  expect_true(any(duplicated(top$gene)))
  expect_equal(levels(top$class), c("tfs", "sig", "other"))
  for (k in unique(as.character(top$cluster))) {
    ck <- as.character(top$class[top$cluster == k])
    expect_equal(ck, ck[order(match(ck, c("tfs", "sig", "other")))])   # TFs first within a cluster
  }
  expect_true(all(top$gene[top$class == "tfs"] %in% classes$tfs))
  plain <- suppressMessages(cl$find_top_regulators(n_top_genes = 3))$top
  expect_false(anyDuplicated(paste(plain$cluster, plain$gene)) > 0)
  expect_equal(as.vector(table(plain$cluster)), rep(3, 3))
})
