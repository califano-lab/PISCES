# Tests for TableGenerator$generate_cell_count_summary().

# Builds a Seurat object in which every cell's UMI count and mitochondrial
# fraction are set exactly: an "MT-A" gene carries the mitochondrial counts and
# "GENE1" the rest. Genes "GENE2"-"GENE5" stay zero.
cells_with_depth <- function(id, total, mt_fraction) {
  mt <- round(total * mt_fraction)
  counts <- rbind(`MT-A` = mt, GENE1 = total - mt,
                  matrix(0, 4, length(total),
                         dimnames = list(paste0("GENE", 2:5), NULL)))
  colnames(counts) <- paste0(id, "_cell", seq_along(total))
  obj <- suppressWarnings(
    CreateSeuratObject(Matrix::Matrix(counts, sparse = TRUE)))
  obj$id <- id
  obj
}

# Sample A: one cell passes the default filter; the others fail on low depth,
# high depth, mitochondrial content, and the strict lower bound (1000 UMIs).
# Sample B: two cells pass; one fails on the strict upper bound (15000 UMIs).
two_samples <- function() {
  a <- cells_with_depth("A", c(2000, 500, 20000, 2000, 1000),
                        c(0.1, 0.1, 0.1, 0.5, 0.1))
  b <- cells_with_depth("B", c(5000, 14999, 15000), c(0.05, 0.2, 0))
  merge(a, b)
}

test_that("counts cells per sample before and after the default filter", {
  out <- tempfile("tables_")
  dir.create(out)
  tables <- TableGenerator$new(two_samples(), base_output_path = out)
  res <- tables$generate_cell_count_summary()
  expect_equal(res, data.frame(Patient = c("A", "B"), PreQC = c(5L, 3L),
                               PostQC = c(1L, 2L)))
})

test_that("uses the thresholds it is given", {
  out <- tempfile("tables_")
  dir.create(out)
  tables <- TableGenerator$new(two_samples(), base_output_path = out)
  res <- tables$generate_cell_count_summary(mt_threshold = 60, min_rna = 400,
                                            max_rna = 30000)
  expect_equal(res$PostQC, c(5L, 3L))
})

test_that("PostQC matches the cells Preprocessor's filter keeps", {
  testthat::local_mocked_bindings(BlueprintEncodeData = function(...) NULL,
                                  .package = "celldex")
  obj <- two_samples()
  out <- tempfile("tables_")
  dir.create(out)
  for (thr in list(c(25, 1000, 15000), c(15, 600, 10000))) {
    res <- TableGenerator$new(obj, base_output_path = out)$
      generate_cell_count_summary(mt_threshold = thr[1], min_rna = thr[2],
                                  max_rna = thr[3])
    p <- Preprocessor$new(list(obj), mt_threshold = thr[1], min_rna = thr[2],
                          max_rna = thr[3])
    priv <- p$.__enclos_env__$private
    kept <- priv$filter_cells(priv$calculate_percent_mt(obj))
    expect_equal(res$PostQC,
                 as.vector(table(factor(kept$id, levels = c("A", "B")))))
  }
})

test_that("matches Preprocessor when the layers are split by sample", {
  testthat::local_mocked_bindings(BlueprintEncodeData = function(...) NULL,
                                  .package = "celldex")
  # Samples interleaved in cell order, so each split layer's cells are not
  # contiguous. A cells are 90% mitochondrial and fail; B cells pass.
  ids <- rep(c("A", "B"), 4)
  counts <- rbind(`MT-A` = ifelse(ids == "A", 1800, 0),
                  GENE1 = ifelse(ids == "A", 200, 2000))
  colnames(counts) <- paste0(ids, "_c", seq_along(ids))
  obj <- suppressWarnings(
    CreateSeuratObject(Matrix::Matrix(counts, sparse = TRUE)))
  obj$id <- ids
  obj[["RNA"]] <- split(obj[["RNA"]], f = obj$id)

  res <- TableGenerator$new(obj, base_output_path = tempdir())$
    generate_cell_count_summary()
  p <- Preprocessor$new(list(obj))
  priv <- p$.__enclos_env__$private
  kept <- priv$filter_cells(priv$calculate_percent_mt(obj))
  expect_equal(res$PostQC, c(0L, 4L))
  expect_equal(res$PostQC,
               as.vector(table(factor(kept$id, levels = c("A", "B")))))
})

test_that("writes the table to the object's output path", {
  out <- tempfile("tables_")
  dir.create(out)
  # A global variable of the same name must not be used.
  expect_false(exists("base_output_path", envir = globalenv()))
  res <- TableGenerator$new(two_samples(), base_output_path = out)$
    generate_cell_count_summary()
  written <- read.csv(file.path(out, "cell_counts_summary.csv"))
  expect_equal(written, res)
})

test_that("stops when there is no sample id column", {
  obj <- two_samples()
  obj$id <- NULL
  tables <- TableGenerator$new(obj, base_output_path = tempdir())
  expect_error(tables$generate_cell_count_summary(), "'id'")
})

test_that("stops when a cell has no sample id", {
  obj <- two_samples()
  obj$id[2] <- NA
  tables <- TableGenerator$new(obj, base_output_path = tempdir())
  expect_error(tables$generate_cell_count_summary(), "'id'")
})
