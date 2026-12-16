# End-to-end tests with a real ARACNe3 build. They run only when the
# environment variable ARACNE3_BIN points to an ARACNe3 executable, e.g.
#   ARACNE3_BIN=/path/to/ARACNe3_app_release R CMD check PISCES_*.tar.gz
# or, from the repository root with PISCES installed,
#   ARACNE3_BIN=/path/to/ARACNe3_app_release Rscript -e \
#     'testthat::test_dir("tests/testthat", package = "PISCES", load_package = "installed")'

sim <- suppressWarnings(simulate_seurat())

run_real_pipeline <- function(mats, num_subnets = 1, threads = 2, aracne_threads = NULL) {
  root <- tempfile("pipeline_")
  dirs <- file.path(root, c("out", "out/aracne_results", "out/viper_results"))
  for (d in dirs) dir.create(d, recursive = TRUE)
  reg_file <- file.path(root, "tfs.txt")
  writeLines(sim$regulators, reg_file)
  runner <- Runner$new(mats, dirs[1], aracne3_binary(), dirs[2],
                       list(tfs = reg_file), sim$seurat_obj, dirs[3],
                       threads = threads, seed = 42, num_subnets = num_subnets,
                       aracne_threads = aracne_threads)
  capture.output(runner$run_aracne())
  runner
}
read_network <- function(runner, cl) {
  id <- paste0("tfs_clust-", cl)
  read.table(file.path(runner$aracne_output_path, id, paste0("consolidated-net_", id, ".tsv")),
             header = TRUE, sep = "\t", stringsAsFactors = FALSE)
}

# Depth-based metacells without the default 6-cell floor (simulated cells have
# ~3,300 UMIs; a 6,000-UMI target pools 2 cells), each cell used at most once:
# enough samples per cluster on this small fixture to check edge recovery.
mats <- suppressMessages(MetacellGenerator$new(sim$seurat_obj, tempfile("mc_"))$
  generate_metacell_matrices(target_depth = 6000, min_metacells = 20,
                             min_cells_per_metacell = 1))

test_that("ARACNe3 receives exactly the metacells it is given", {
  skip_if(aracne3_binary() == "", "ARACNE3_BIN is not set")
  runner <- run_real_pipeline(mats)
  for (cl in names(mats)) {
    logs <- list.files(file.path(runner$aracne_output_path, paste0("tfs_clust-", cl)),
                       "^log_subnet1", recursive = TRUE, full.names = TRUE)
    log <- readLines(logs[1])
    n_samples <- as.integer(sub(".*: ", "", grep("^Total # samples", log, value = TRUE)))
    expect_equal(n_samples, ncol(mats[[cl]]))
  }
})

test_that("ARACNe3 recovers the planted regulator -> target edges from depth-based metacells", {
  skip_if(aracne3_binary() == "", "ARACNE3_BIN is not set")
  runner <- run_real_pipeline(mats)
  planted <- paste(sim$planted_edges$regulator, sim$planted_edges$target)
  # The 500- and 300-cell clusters (250 and 150 metacells of 2 cells). On this
  # fixture recall is ~1.00 and precision ~0.85 (a random edge is planted with
  # probability ~7%). The 80-cell cluster gives only 40 metacells, too few
  # samples (recall ~0.3), so it is not checked.
  expect_equal(unname(sapply(mats, ncol)), c(250, 150, 40))
  for (cl in names(mats)[1:2]) {
    net <- read_network(runner, cl)
    found <- paste(net$regulator.values, net$target.values)
    expect_gt(mean(planted %in% found), 0.9)   # recall
    expect_gt(mean(found %in% planted), 0.7)   # precision
  }
})

test_that("num_subnets sets how many subnetworks ARACNe3 builds", {
  skip_if(aracne3_binary() == "", "ARACNE3_BIN is not set")
  runner <- run_real_pipeline(mats[1], num_subnets = 3)
  run_dir <- file.path(runner$aracne_output_path, paste0("tfs_clust-", names(mats)[1]))
  expect_length(list.files(file.path(run_dir, "subnets")), 3)
  expect_gt(length(unique(read_network(runner, names(mats)[1])$log.p.values)), 1)
})

test_that("the full ARACNe3 -> VIPER pipeline runs", {
  skip_if(aracne3_binary() == "", "ARACNE3_BIN is not set")
  skip_if_not_installed("viper")
  runner <- run_real_pipeline(mats)
  nes <- suppressMessages(suppressWarnings({ capture.output(x <- runner$run_viper()); x }))
  expect_equal(colnames(nes), colnames(sim$seurat_obj))
  expect_true(all(rownames(nes) %in% sim$regulators))
  expect_true(all(is.finite(nes)))
})

test_that("with aracne_threads = 1 the networks are bit-identical, however many runs execute at once", {
  skip_if(aracne3_binary() == "", "ARACNE3_BIN is not set")
  # R CMD check allows at most 2 cores, so compare 1 and 2 runs at a time.
  one <- run_real_pipeline(mats, num_subnets = 2, threads = 1, aracne_threads = 1)
  two <- run_real_pipeline(mats, num_subnets = 2, threads = 2, aracne_threads = 1)
  expect_length(two$aracne_files, length(mats))
  for (k in seq_along(mats)) {
    expect_identical(unname(tools::md5sum(one$aracne_files[k])), unname(tools::md5sum(two$aracne_files[k])))
    log <- readLines(file.path(dirname(two$aracne_files[k]),
                               paste0("log_", basename(dirname(two$aracne_files[k])), ".txt")), n = 1)
    expect_match(log, "--threads 1 ", fixed = TRUE)
  }
})
