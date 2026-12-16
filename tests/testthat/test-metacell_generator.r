# Tests for MetacellGenerator: depth-based metacell size, membership (checked
# against an independent recomputation), overlap limits, seeding, files and
# input validation. Run with the rest of the suite: see tests/testthat.R.

# Clusters of 500, 300 and 80 cells; Poisson counts with variable depth.
sim <- suppressWarnings(simulate_seurat())

#' A Seurat Object With Two Groups of Different UMI Depth
#'
#' @param n_lo,n_hi Cells in the shallow ("lo") and deep ("hi") group.
#' @param mu_lo,mu_hi Mean count per gene in each group (200 genes).
depth_groups <- function(n_lo = 600, n_hi = 600, mu_lo = 0.5, mu_hi = 4,
                         seed = 1) {
  set.seed(seed)
  g <- 200
  counts <- cbind(matrix(rpois(g * n_lo, mu_lo), g),
                  matrix(rpois(g * n_hi, mu_hi), g))
  dimnames(counts) <- list(paste0("g", seq_len(g)),
                           paste0("c", seq_len(n_lo + n_hi)))
  counts <- Matrix::Matrix(counts, sparse = TRUE)
  obj <- suppressWarnings(CreateSeuratObject(counts = counts))
  obj[["SCT"]] <- CreateAssayObject(counts = counts)
  obj$seurat_clusters <- factor(rep(c("lo", "hi"), c(n_lo, n_hi)))
  obj
}

#' Independent Recomputation of One Metacell
#'
#' Sums a seed cell and its k most correlated cells (Pearson correlation of
#' counts within the group, computed with cor()).
expected_metacell <- function(counts, seed_name, k) {
  r <- cor(as.matrix(counts))[seed_name, ]
  r[seed_name] <- -Inf
  members <- c(seed_name, names(sort(r, decreasing = TRUE))[seq_len(k)])
  rowSums(as.matrix(counts[, members, drop = FALSE]))
}

gen <- function(obj, seed = 42) MetacellGenerator$new(obj, tempfile("mc_"), seed = seed)

test_that("without a floor, metacell size is ceiling(target_depth / mean UMIs per cell), per group", {
  obj <- depth_groups()
  g <- gen(obj)
  mats <- suppressMessages(g$generate_metacell_matrices(target_depth = 2000,
                                                        min_metacells = 10,
                                                        min_cells_per_metacell = 1))
  depth <- obj$nCount_RNA
  for (cl in c("lo", "hi")) {
    expected <- ceiling(2000 / mean(depth[obj$seurat_clusters == cl]))
    row <- g$summary[g$summary$group == cl, ]
    expect_equal(row$cells_per_metacell, expected)
    expect_equal(row$mean_cell_umis, mean(depth[obj$seurat_clusters == cl]))
    # each cell used at most once on average: n / cells_per_metacell metacells
    expect_equal(ncol(mats[[cl]]), floor(600 / expected))
    expect_lte(row$mean_reuse, 1)
  }
  # shallow cells are pooled into larger metacells
  expect_gt(g$summary$cells_per_metacell[g$summary$group == "lo"],
            g$summary$cells_per_metacell[g$summary$group == "hi"])
})

test_that("metacells reach the target depth on average", {
  obj <- depth_groups()
  g <- gen(obj)
  suppressMessages(g$generate_metacell_matrices(target_depth = 2000,
                                                min_metacells = 10))
  # ceiling() guarantees cells_per_metacell * mean depth >= target; the
  # realised depth of the drawn metacells is close to that.
  expect_true(all(g$summary$cells_per_metacell * g$summary$mean_cell_umis >= 2000))
  expect_true(all(g$summary$mean_metacell_umis > 0.9 * 2000))
})

test_that("each metacell sums its seed and the right number of most similar cells", {
  obj <- depth_groups(n_lo = 300, n_hi = 300)
  g <- gen(obj)
  mats <- suppressMessages(g$generate_metacell_matrices(
    target_depth = 2000, min_metacells = 10, sub_size = 40))
  counts <- LayerData(obj, assay = "SCT", layer = "counts")
  for (cl in c("lo", "hi")) {
    k <- g$summary$cells_per_metacell[g$summary$group == cl] - 1
    cc <- counts[, obj$seurat_clusters == cl]
    cc <- cc[Matrix::rowSums(cc) >= 1, ]
    raw <- sapply(colnames(mats[[cl]]), expected_metacell, counts = cc, k = k)
    expect_equal(mats[[cl]], t(t(raw) / colSums(raw) * 1e6))
  }
})

test_that("realised metacell depth is the summed UMIs of its cells", {
  obj <- depth_groups(n_lo = 300, n_hi = 0 + 300)
  g <- gen(obj)
  priv <- g$.__enclos_env__$private
  counts <- LayerData(obj, assay = "SCT", layer = "counts")[, 1:300]
  depth <- obj$nCount_RNA[1:300]
  set.seed(3)
  meta <- priv$meta_cells(counts, 4, 20, depth)
  # SCT counts here are the raw counts, so the metacell column sums are the
  # summed depths of its members
  expect_equal(attr(meta, "umi_depth"), unname(colSums(meta)))
})

test_that("without a floor, deep cells get one cell per metacell: CPM of single cells", {
  obj <- depth_groups(mu_lo = 4, mu_hi = 4)
  g <- gen(obj)
  mats <- suppressMessages(g$generate_metacell_matrices(
    target_depth = 500, sub_size = 100, min_metacells = 10,
    min_cells_per_metacell = 1))
  expect_true(all(g$summary$cells_per_metacell == 1))
  counts <- as.matrix(LayerData(obj, assay = "SCT", layer = "counts"))
  for (cl in names(mats)) {
    x <- counts[rownames(mats[[cl]]), colnames(mats[[cl]])]
    expect_equal(mats[[cl]], t(t(x) / colSums(x) * 1e6))
    expect_equal(ncol(mats[[cl]]), 100)
  }
})

test_that("a fixed num_neighbors overrides the depth rule", {
  obj <- depth_groups()
  g <- gen(obj)
  suppressMessages(g$generate_metacell_matrices(num_neighbors = 5,
                                                min_metacells = 10))
  expect_true(all(g$summary$cells_per_metacell == 6))
  expect_true(all(is.na(g$summary$target_depth)))
  expect_equal(g$summary$metacells, c(100, 100))
})

test_that("the depth rule equals the matching fixed num_neighbors", {
  obj <- depth_groups()
  obj <- subset(obj, cells = colnames(obj)[obj$seurat_clusters == "lo"])
  g <- gen(obj)
  adaptive <- suppressMessages(g$generate_metacell_matrices(
    target_depth = 2000, min_metacells = 10))
  k <- g$summary$cells_per_metacell - 1
  expect_gt(k, 0)
  fixed <- suppressMessages(gen(obj)$generate_metacell_matrices(
    num_neighbors = k, min_metacells = 10))
  expect_identical(fixed, adaptive)
})

test_that("every cell is a seed when the group is not larger than sub_size", {
  res <- suppressMessages(gen(sim$seurat_obj)$generate_metacell_matrices(
    num_neighbors = 5, max_overlap = NULL, sub_size = 1000))
  expect_equal(unname(sapply(res, ncol)), c(500, 300, 80))
  counts <- LayerData(sim$seurat_obj, assay = "SCT", layer = "counts")
  cc <- counts[, sim$seurat_obj$seurat_clusters == "2"]
  cc <- cc[Matrix::rowSums(cc) >= 1, ]
  raw <- sapply(colnames(cc), expected_metacell, counts = cc, k = 5)
  expect_equal(res[["2"]], t(t(raw) / colSums(raw) * 1e6))
})

test_that("returned matrices are CPM-normalised and saved with a summary", {
  g <- gen(sim$seurat_obj)
  res <- suppressMessages(g$generate_metacell_matrices(
    out_name = "mc", target_depth = 3000, min_metacells = 10))
  for (m in res) expect_equal(unname(colSums(m)), rep(1e6, ncol(m)))
  expect_identical(readRDS(file.path(g$base_output_path, "mc_matrices.rds")), res)
  summ <- read.csv(file.path(g$base_output_path, "mc_summary.csv"))
  expect_equal(summ$metacells, unname(sapply(res, ncol)))
  expect_equal(as.character(summ$group), names(res))
  expect_null(attr(res[[1]], "umi_depth"))
})

test_that("sub_size caps the metacells per group", {
  res <- suppressMessages(gen(sim$seurat_obj)$generate_metacell_matrices(
    num_neighbors = 1, sub_size = 120, min_metacells = 10))
  expect_equal(unname(sapply(res, ncol)), c(120, 120, 40))
})

test_that("depth is read from the RNA assay when nCount_RNA is absent", {
  obj <- depth_groups()
  a <- gen(obj)
  ma <- suppressMessages(a$generate_metacell_matrices(target_depth = 2000,
                                                      min_metacells = 10))
  obj$nCount_RNA <- NULL
  b <- gen(obj)
  mb <- suppressMessages(b$generate_metacell_matrices(target_depth = 2000,
                                                      min_metacells = 10))
  expect_identical(ma, mb)
  expect_equal(a$summary$cells_per_metacell, b$summary$cells_per_metacell)
})

test_that("metacells are reproducible and controlled by seed", {
  args <- list(target_depth = 3000, min_metacells = 10, sub_size = 50)
  first <- suppressMessages(do.call(gen(sim$seurat_obj)$generate_metacell_matrices, args))
  again <- suppressMessages(do.call(gen(sim$seurat_obj)$generate_metacell_matrices, args))
  other <- suppressMessages(do.call(gen(sim$seurat_obj, seed = 7)$generate_metacell_matrices, args))
  expect_identical(first, again)
  expect_false(identical(colnames(first[[1]]), colnames(other[[1]])))
})

test_that("seeding leaves the caller's random number stream untouched", {
  set.seed(123); expected <- runif(3)
  set.seed(123)
  suppressMessages(gen(sim$seurat_obj)$generate_metacell_matrices(
    target_depth = 3000, min_metacells = 10))
  expect_identical(runif(3), expected)
})

test_that("seeding does not create a seed if the session had none", {
  global <- globalenv()
  saved <- get(".Random.seed", envir = global)
  on.exit(assign(".Random.seed", saved, envir = global))
  rm(".Random.seed", envir = global)
  suppressMessages(gen(sim$seurat_obj)$generate_metacell_matrices(
    target_depth = 3000, min_metacells = 10))
  expect_false(exists(".Random.seed", envir = global, inherits = FALSE))
})

test_that("seed = NULL draws from the session's random number stream", {
  args <- list(target_depth = 3000, min_metacells = 10, sub_size = 50)
  set.seed(1)
  a <- suppressMessages(do.call(gen(sim$seurat_obj, seed = NULL)$generate_metacell_matrices, args))
  b <- suppressMessages(do.call(gen(sim$seurat_obj, seed = NULL)$generate_metacell_matrices, args))
  set.seed(1)
  a2 <- suppressMessages(do.call(gen(sim$seurat_obj, seed = NULL)$generate_metacell_matrices, args))
  expect_false(identical(colnames(a[[1]]), colnames(b[[1]])))
  expect_identical(a, a2)
})

test_that("groups at or below size_thresh, or with too few metacells, are skipped", {
  res <- suppressMessages(gen(sim$seurat_obj)$generate_metacell_matrices(
    num_neighbors = 1, size_thresh = 80, min_metacells = 10))
  expect_named(res, c("0", "1"))
  res <- suppressMessages(gen(sim$seurat_obj)$generate_metacell_matrices(
    num_neighbors = 1, min_metacells = 200))
  expect_named(res, "0")   # 500 / 2 = 250 metacells; 300 / 2 = 150 < 200
})

test_that("too few cells for any network stops with the cells needed", {
  obj <- depth_groups(n_lo = 300, n_hi = 200, mu_lo = 0.5, mu_hi = 0.5)
  g <- gen(obj)
  # ~100 UMIs per cell: 10,000 / 100 -> ~100 cells per metacell
  expect_error(g$generate_metacell_matrices(),
               "cells per metacell in the largest group\\) a network needs >= [0-9,]+ cells in one group \\(largest: 300\\).*regulon_library")
  expect_equal(suppressMessages(g$generate_metacell_matrices(allow_empty = TRUE)), list())
  # with a fixed size of 6 cells, 600 cells are needed
  expect_error(g$generate_metacell_matrices(num_neighbors = 5),
               "needs >= 600 cells in one group \\(largest: 300\\)")
})

test_that("the default floor is 6 cells: max(6, ceiling(target_depth / mean UMIs per cell))", {
  obj <- depth_groups()
  depth <- obj$nCount_RNA
  rule <- sapply(c("lo", "hi"), function(cl) ceiling(2000 / mean(depth[obj$seurat_clusters == cl])))
  expect_lt(rule[["hi"]], 6)   # the fixture has a deep group the floor binds on ...
  expect_gt(rule[["lo"]], 6)   # ... and a shallow one it does not
  g <- gen(obj)
  mats <- suppressMessages(g$generate_metacell_matrices(target_depth = 2000, min_metacells = 10))
  for (cl in c("lo", "hi")) {
    row <- g$summary[g$summary$group == cl, ]
    expect_equal(row$cells_per_metacell, max(6, rule[[cl]]))
    expect_equal(row$min_cells_per_metacell, 6)
    expect_equal(ncol(mats[[cl]]), floor(600 / max(6, rule[[cl]])))
  }
  # the default equals an explicit floor of 6
  e <- gen(obj)
  me <- suppressMessages(e$generate_metacell_matrices(target_depth = 2000, min_metacells = 10,
                                                      min_cells_per_metacell = 6))
  expect_identical(mats, me)
  # where the floor binds, the metacells are those of num_neighbors = 5 (the
  # fixed size of earlier versions): deep data reproduce earlier results
  f <- gen(obj)
  mf <- suppressMessages(f$generate_metacell_matrices(num_neighbors = 5, min_metacells = 10))
  expect_identical(unname(mats[["hi"]]), unname(mf[["hi"]]))
  expect_identical(colnames(mats[["hi"]]), colnames(mf[["hi"]]))
})

test_that("min_cells_per_metacell: any floor m gives max(m, depth rule); 1 = no floor", {
  obj <- depth_groups()
  depth <- obj$nCount_RNA
  rule <- sapply(c("lo", "hi"), function(cl) ceiling(2000 / mean(depth[obj$seurat_clusters == cl])))
  for (m in c(1, 2, max(rule) + 2)) {
    g <- gen(obj)
    mats <- suppressMessages(g$generate_metacell_matrices(target_depth = 2000, min_metacells = 10,
                                                          min_cells_per_metacell = m))
    for (cl in c("lo", "hi")) {
      row <- g$summary[g$summary$group == cl, ]
      expect_equal(row$cells_per_metacell, max(m, rule[[cl]]))
      expect_equal(row$min_cells_per_metacell, m)
      expect_equal(ncol(mats[[cl]]), floor(600 / max(m, rule[[cl]])))
    }
  }
  # a floor that binds everywhere gives the metacells of the same fixed size
  m <- max(rule) + 2
  a <- gen(obj); b <- gen(obj)
  ma <- suppressMessages(a$generate_metacell_matrices(target_depth = 2000, min_metacells = 10,
                                                      min_cells_per_metacell = m))
  mb <- suppressMessages(b$generate_metacell_matrices(num_neighbors = m - 1, min_metacells = 10))
  expect_identical(unname(lapply(ma, unname)), unname(lapply(mb, unname)))
  # a deep group (single-cell metacells without a floor) is pooled with one
  none <- gen(obj)
  suppressMessages(none$generate_metacell_matrices(target_depth = 1, min_metacells = 10,
                                                   min_cells_per_metacell = 1))
  expect_true(all(none$summary$cells_per_metacell == 1))
  floored <- gen(obj)
  suppressMessages(floored$generate_metacell_matrices(target_depth = 1, min_metacells = 10,
                                                      min_cells_per_metacell = 3))
  expect_true(all(floored$summary$cells_per_metacell == 3))
})

test_that("invalid arguments are rejected", {
  g <- gen(sim$seurat_obj)
  expect_error(g$generate_metacell_matrices(sub_size = 0), "sub_size")
  expect_error(g$generate_metacell_matrices(sub_size = 10.5), "sub_size")
  expect_error(g$generate_metacell_matrices(sub_size = c(1, 2)), "sub_size")
  expect_error(g$generate_metacell_matrices(num_neighbors = -1), "num_neighbors")
  expect_error(g$generate_metacell_matrices(num_neighbors = 2.5), "num_neighbors")
  expect_error(g$generate_metacell_matrices(target_depth = 0), "target_depth")
  expect_error(g$generate_metacell_matrices(target_depth = NA), "target_depth")
  expect_error(g$generate_metacell_matrices(min_cells_per_metacell = 0), "min_cells_per_metacell")
  expect_error(g$generate_metacell_matrices(min_cells_per_metacell = 1.5), "min_cells_per_metacell")
  expect_error(g$generate_metacell_matrices(num_neighbors = 4, min_cells_per_metacell = 3), "not both")
  expect_error(g$generate_metacell_matrices(max_overlap = -1), "max_overlap")
  expect_error(g$generate_metacell_matrices(group_by = "nope"), "nope")
  expect_error(MetacellGenerator$new(sim$seurat_obj, tempfile(), seed = -1), "seed")
})

test_that("lineage_all builds an all-cells network plus lineage networks", {
  obj <- sim$seurat_obj
  obj$blueprint_labels <- c("CD4+ T-cells", "Monocytes", "B-cells")[
    as.integer(as.character(obj$seurat_clusters)) + 1]
  g <- gen(obj)
  res <- suppressMessages(g$generate_network_groups(
    mode = "lineage_all", target_depth = 3000, min_metacells = 10))
  expect_named(res, c("all", "lymphoid", "myeloid"))
  expect_equal(g$summary$cells, c(880, 580, 300))
  # one lineage with >= 95% of cells: the all-cells network only
  obj$blueprint_labels <- "CD4+ T-cells"
  res <- suppressMessages(gen(obj)$generate_network_groups(
    mode = "lineage_all", target_depth = 3000, min_metacells = 10))
  expect_named(res, "all")
})

test_that("a fixed size does not need UMI depth; a missing custom depth column is an error", {
  obj <- sim$seurat_obj
  g <- gen(obj)
  expect_error(g$generate_metacell_matrices(depth_col = "nCount_typo"), "nCount_typo")
  obj2 <- obj; obj2$nCount_RNA <- NA
  expect_error(gen(obj2)$generate_metacell_matrices(), "UMI depth")
  ref <- suppressMessages(gen(obj)$generate_metacell_matrices(num_neighbors = 5, min_metacells = 10))
  res <- suppressMessages(gen(obj2)$generate_metacell_matrices(num_neighbors = 5, min_metacells = 10))
  expect_identical(res, ref)
})

test_that("inconsistent caps, zero depth, a whole-group metacell and Inf are rejected", {
  g <- gen(sim$seurat_obj)
  expect_error(g$generate_metacell_matrices(sub_size = 50), "below `min_metacells`")
  expect_error(g$generate_metacell_matrices(num_neighbors = Inf), "num_neighbors")
  obj <- depth_groups(n_lo = 300, n_hi = 300)
  obj$nCount_RNA[obj$seurat_clusters == "lo"] <- 0
  expect_error(gen(obj)$generate_metacell_matrices(), "zero UMI depth: lo")
  # 80 cells, 80-cell metacells: every metacell would be the same sum
  obj <- depth_groups(n_lo = 80, n_hi = 80)
  expect_error(gen(obj)$generate_metacell_matrices(num_neighbors = 79, max_overlap = NULL,
                                                   size_thresh = 10), "large enough")
})

test_that("lineage_all falls back to the all-cells network; a missing label column is an error", {
  obj <- sim$seurat_obj
  obj$blueprint_labels <- c("CD4+ T-cells", "Monocytes", "B-cells")[
    as.integer(as.character(obj$seurat_clusters)) + 1]
  # 880 cells in all, 580 / 300 per lineage: only all cells reach 120 metacells
  res <- suppressMessages(gen(obj)$generate_network_groups(
    mode = "lineage_all", num_neighbors = 3, min_metacells = 160))
  expect_named(res, "all")
  expect_error(gen(obj)$generate_network_groups(label_col = "no_labels"), "no_labels")
})

test_that("groups are processed in C-locale order, so metacells do not depend on the session's locale", {
  set.seed(2)
  g <- 150
  counts <- matrix(rpois(g * 480, 3), g, 480,
                   dimnames = list(paste0("g", seq_len(g)), paste0("c", seq_len(480))))
  obj <- suppressWarnings(CreateSeuratObject(counts = as(counts, "CsparseMatrix")))
  obj[["SCT"]] <- CreateAssayObject(counts = as(counts, "CsparseMatrix"))
  # names whose order differs between the C locale and natural-language collations
  obj$seurat_clusters <- rep(c("b cells", "B_2", "a-3", "A4"), each = 120)
  run <- function() {
    gen <- MetacellGenerator$new(obj, tempfile("mc_"), seed = 42)
    mats <- suppressMessages(gen$generate_metacell_matrices(num_neighbors = 2, min_metacells = 10,
                                                            sub_size = 30))
    list(mats = mats, order = gen$summary$group)
  }
  ref <- run()
  expect_identical(ref$order, c("A4", "B_2", "a-3", "b cells"))
  expect_identical(names(ref$mats), ref$order)
  old <- Sys.getlocale("LC_COLLATE")
  on.exit(Sys.setlocale("LC_COLLATE", old), add = TRUE)
  for (loc in c("C", "en_US.UTF-8", "en_US.utf8", "de_DE.UTF-8")) {
    if (identical(suppressWarnings(Sys.setlocale("LC_COLLATE", loc)), "")) next
    expect_identical(run(), ref)
  }
})
