# Unit tests for pooling of samples too small to normalize and integrate separately.
# Run from the repository root: Rscript -e 'testthat::test_dir("tests/testthat")'
suppressMessages({library(R6); library(Seurat); library(Matrix)})
local({ owd <- setwd(normalizePath(testthat::test_path("..", ".."))); on.exit(setwd(owd)); source("classes/preprocessor.r", local = globalenv()) })

toy_obj <- function(id, n, seed) {
  set.seed(seed)
  m <- Matrix(rpois(200 * n, 2), 200, n, sparse = TRUE,
              dimnames = list(paste0("g", 1:200), paste0(id, "_c", seq_len(n))))
  o <- CreateSeuratObject(m); o$id <- id; o
}
pp <- function(objs, min_cells = 100) {
  testthat::local_mocked_bindings(BlueprintEncodeData = function(...) NULL, .package = "celldex", .env = parent.frame())
  p <- Preprocessor$new(objs, do_filter = FALSE, min_sample_cells = min_cells)
  p$.__enclos_env__$private
}

test_that("small samples are pooled into one, large ones kept", {
  objs <- list(toy_obj("A", 300, 1), toy_obj("B", 40, 2), toy_obj("C", 80, 3), toy_obj("D", 250, 4))
  out <- pp(objs)$pool_small_samples(objs)
  expect_equal(sort(vapply(out, function(o) unique(o$id), "")), c("A", "D", "pooled_small_samples"))
  pooled <- out[[which(vapply(out, function(o) unique(o$id), "") == "pooled_small_samples")]]
  expect_equal(ncol(pooled), 120)
  expect_setequal(unique(pooled$orig_sample), c("B", "C"))
  expect_equal(sum(vapply(out, ncol, 1)), 670)
})

test_that("a pool that is still small joins the smallest large sample", {
  objs <- list(toy_obj("A", 300, 1), toy_obj("B", 30, 2), toy_obj("D", 150, 4))
  out <- pp(objs)$pool_small_samples(objs)
  ids <- vapply(out, function(o) unique(o$id), "")
  expect_equal(sort(ids), c("A", "D"))
  expect_equal(ncol(out[[which(ids == "D")]]), 180)
})

test_that("nothing changes without small samples, with one sample, or when disabled", {
  objs <- list(toy_obj("A", 300, 1), toy_obj("D", 150, 4))
  expect_equal(vapply(pp(objs)$pool_small_samples(objs), ncol, 1), c(300, 150))
  one <- list(toy_obj("A", 20, 1))
  expect_equal(ncol(pp(one)$pool_small_samples(one)[[1]]), 20)
  objs <- list(toy_obj("A", 300, 1), toy_obj("B", 40, 2))
  expect_length(pp(objs, min_cells = 0)$pool_small_samples(objs), 2)
})

test_that("a two-cell sample is pooled", {
  objs <- list(toy_obj("A", 300, 1), toy_obj("B", 2, 2), toy_obj("C", 200, 3))
  out <- pp(objs)$pool_small_samples(objs)
  expect_equal(sum(vapply(out, ncol, 1)), 502)
  expect_false("B" %in% vapply(out, function(o) unique(o$id), ""))
})

test_that("a sample with no cell passing the filters is dropped; none at all stops", {
  testthat::local_mocked_bindings(BlueprintEncodeData = function(...) NULL, .package = "celldex")
  shallow <- toy_obj("S", 50, 5)                     # ~400 UMIs per cell
  deep <- toy_obj("D", 150, 6); deep[["RNA"]]$counts <- deep[["RNA"]]$counts * 10
  deep <- CreateSeuratObject(deep[["RNA"]]$counts); deep$id <- "D"
  p <- Preprocessor$new(list(shallow, deep), do_filter = TRUE, min_rna = 1000)
  pr <- p$.__enclos_env__$private
  unlockBinding("normalize_and_annotate", pr); pr$normalize_and_annotate <- function(o) o   # skip SCTransform/SingleR
  out <- suppressMessages(p$preprocess_data())
  expect_equal(vapply(out, function(o) unique(o$id), ""), "D")
  p2 <- Preprocessor$new(list(shallow), do_filter = TRUE, min_rna = 1000)
  expect_error(suppressMessages(p2$preprocess_data()), "No cell of any sample passes filtering")
})
