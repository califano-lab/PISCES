# Unit tests for the Runner's activity scoring on toy data (seconds to run).
# Run with the rest of the suite: see tests/testthat.R.
suppressMessages({library(R6); library(viper); library(Seurat); library(Matrix)})

toy <- function(seed = 1, genes = 300, cells = 13) {
  set.seed(seed)
  m <- matrix(rnorm(genes * cells), genes, cells,
              dimnames = list(paste0("g", seq_len(genes)), paste0("c", seq_len(cells))))
  net <- function(regs, s) {
    set.seed(s)
    r <- lapply(regs, function(x) {
      tg <- sample(rownames(m), 40)
      list(tfmode = setNames(sample(c(-1, 1), 40, TRUE), tg), likelihood = runif(40))
    })
    names(r) <- regs; class(r) <- "regulon"; r
  }
  # two networks with partly overlapping regulators, as in metaVIPER
  list(sig = m, regs = list(net(paste0("R", 1:6), 2), net(paste0("R", 4:9), 3)))
}
priv <- function(chunk = NULL, cores = 2) {
  r <- Runner$new(list(), tempdir(), "", tempdir(), list(), NULL, tempdir(),
                  threads = cores, viper_cores = cores, viper_chunk_size = chunk)
  r$.__enclos_env__$private
}
score <- function(sig, regs, chunk = NULL, cores = 2) run_metaviper(sig, regs, cores = cores, chunk_size = chunk)
# The value of `expr`, without its printed output, messages and warnings.
quiet <- function(expr) {
  out <- NULL
  capture.output(out <- suppressMessages(suppressWarnings(expr)))
  out
}

test_that("metaVIPER equals the |NES|-weighted mean of per-network viper()", {
  d <- toy()
  nes <- score(d$sig, d$regs)
  per <- lapply(d$regs, function(r) viper(d$sig, r, method = "none", verbose = FALSE))
  regs <- sort(unique(unlist(lapply(per, rownames))), method = "radix")
  num <- den <- matrix(0, length(regs), ncol(d$sig), dimnames = list(regs, colnames(d$sig)))
  for (x in per) { num[rownames(x), ] <- num[rownames(x), ] + x * abs(x); den[rownames(x), ] <- den[rownames(x), ] + abs(x) }
  expect_equal(nes, (num / den)[rownames(nes), ], tolerance = 1e-10)
})

test_that("for a given chunk_size the result is identical whatever the number of workers", {
  d <- toy()
  for (ch in list(NULL, 2, 3, 5, 100)) {
    ref <- score(d$sig, d$regs, chunk = ch, cores = 1)
    expect_identical(score(d$sig, d$regs, chunk = ch, cores = 2), ref)
  }
  # chunk_size = NULL is one chunk, whatever the number of workers
  expect_identical(score(d$sig, d$regs, chunk = NULL, cores = 2),
                   score(d$sig, d$regs, chunk = ncol(d$sig), cores = 1))
})

test_that("chunking changes the result at most by floating-point rounding", {
  # scores with 3 workers; R CMD check --as-cran allows at most 2
  # (_R_CHECK_LIMIT_CORES_, which makes parallel::mclapply() stop)
  limit_cores <- tolower(Sys.getenv("_R_CHECK_LIMIT_CORES_", ""))
  skip_if(nzchar(limit_cores) && limit_cores != "false", "R CMD check limits the number of cores to 2")
  d <- toy()
  ref <- score(d$sig, d$regs, chunk = NULL, cores = 1)
  for (ch in c(2, 3, 5, 100)) for (cores in c(1, 3)) {
    expect_equal(score(d$sig, d$regs, chunk = ch, cores = cores), ref, tolerance = 1e-12)
  }
})

test_that("scoring leaves the caller's BLAS and OpenMP threads unchanged, also for chunks scored in this process", {
  d <- toy()
  blas0 <- RhpcBLASctl::blas_get_num_procs()
  omp0 <- RhpcBLASctl::omp_get_max_threads()
  on.exit({
    RhpcBLASctl::blas_set_num_threads(blas0)
    RhpcBLASctl::omp_set_num_threads(omp0)
  })
  # Set more than one thread, so a function that set 1 and did not restore would be caught.
  RhpcBLASctl::blas_set_num_threads(2)
  RhpcBLASctl::omp_set_num_threads(2)
  before <- c(RhpcBLASctl::blas_get_num_procs(), RhpcBLASctl::omp_get_max_threads())
  skip_if(before[1] < 2, "this BLAS does not report a settable thread count")
  score(d$sig, d$regs, chunk = 3, cores = 2)       # forked workers
  expect_equal(c(RhpcBLASctl::blas_get_num_procs(), RhpcBLASctl::omp_get_max_threads()), before)
  score(d$sig, d$regs, chunk = NULL, cores = 1)    # one chunk, in this process
  expect_equal(c(RhpcBLASctl::blas_get_num_procs(), RhpcBLASctl::omp_get_max_threads()), before)
  score(d$sig, d$regs, chunk = 3, cores = 1)       # several chunks, in this process
  expect_equal(c(RhpcBLASctl::blas_get_num_procs(), RhpcBLASctl::omp_get_max_threads()), before)
})

test_that("chunks scored in this process use one BLAS thread", {
  blas0 <- RhpcBLASctl::blas_get_num_procs()
  on.exit(RhpcBLASctl::blas_set_num_threads(blas0))
  RhpcBLASctl::blas_set_num_threads(2)
  skip_if(RhpcBLASctl::blas_get_num_procs() < 2, "this BLAS does not report a settable thread count")
  # record the BLAS threads at each call of viper::viper()
  rec <- new.env()
  rec$seen <- integer()
  tracer <- bquote(assign("seen", c(get("seen", envir = .(rec)), RhpcBLASctl::blas_get_num_procs()),
                          envir = .(rec)))
  suppressMessages(trace("viper", tracer, print = FALSE, where = asNamespace("viper")))
  on.exit(suppressMessages(untrace("viper", where = asNamespace("viper"))), add = TRUE)
  d <- toy()
  score(d$sig, d$regs, chunk = NULL, cores = 1)
  expect_length(rec$seen, length(d$regs))
  expect_true(all(rec$seen == 1))
})

test_that("regulators are ordered in the C locale whatever the session's locale", {
  d <- toy()
  # names whose order differs between the C locale and natural-language collations
  new <- c("b1", "B2", "a-3", "A_4", "Z5", "z6", "_7", "c8", "C9")
  regs <- lapply(d$regs, function(r) {
    names(r) <- new[match(names(r), paste0("R", 1:9))]
    r
  })
  ref <- score(d$sig, regs)
  expect_equal(rownames(ref), sort(rownames(ref), method = "radix"))
  expect_equal(rownames(ref), c("A_4", "B2", "C9", "Z5", "_7", "a-3", "b1", "c8", "z6"))
  old <- Sys.getlocale("LC_COLLATE")
  on.exit(Sys.setlocale("LC_COLLATE", old), add = TRUE)
  for (loc in c("C", "en_US.UTF-8", "en_US.utf8", "de_DE.UTF-8")) {
    if (identical(suppressWarnings(Sys.setlocale("LC_COLLATE", loc)), "")) next
    expect_identical(score(d$sig, regs), ref)
  }
})

test_that("a network with no regulator of 25 targets is skipped, not an error", {
  d <- toy()
  small <- lapply(d$regs[[1]], function(g) list(tfmode = g$tfmode[1:10], likelihood = g$likelihood[1:10]))
  class(small) <- "regulon"; names(small) <- paste0("S", seq_along(small))
  expect_error(viper(d$sig, small, method = "none", verbose = FALSE))
  expect_equal(score(d$sig, c(d$regs, list(small))), score(d$sig, d$regs), tolerance = 1e-12)
  expect_error(score(d$sig, list(small)), "No regulator was scored")
})

test_that("a single-cell signature is scored", {
  d <- toy()
  one <- score(d$sig[, 1, drop = FALSE], d$regs, chunk = 2)
  all <- score(d$sig, d$regs, chunk = 2)
  expect_equal(dim(one), c(nrow(all), 1L))
  expect_equal(one[, 1], all[rownames(one), 1], tolerance = 1e-12)
})

test_that("curated tables become signed regulons without self-loops or absent targets", {
  p <- priv()
  tab <- data.frame(tf = c("A", "A", "A", "B"), target = c("g1", "A", "zz", "g2"), weight = c(-0.5, 1, 1, 2))
  reg <- p$table_to_regulon(tab, genes = c("g1", "g2", "A"))
  expect_s3_class(reg, "regulon")
  expect_equal(reg$A$tfmode, c(g1 = -1))
  expect_equal(reg$B$tfmode, c(g2 = 1))
})

test_that("the signature is z-scored within each sample", {
  set.seed(4)
  m <- matrix(rpois(60 * 10, 3), 60, 10, dimnames = list(paste0("g", 1:60), paste0("c", 1:10)))
  m[1, 1:5] <- 2   # constant within sample a
  o <- CreateSeuratObject(as(m, "CsparseMatrix"))
  suppressWarnings(o[["SCT"]] <- CreateAssayObject(data = as(log1p(m), "CsparseMatrix")))
  o$id <- rep(c("a", "b"), each = 5)
  expect_warning(s <- suppressMessages(viper_signature(o)), "fewer than 10 cells")
  expect_equal(unname(s["g1", 1:5]), rep(0, 5))
  for (g in c("a", "b")) {
    i <- which(o$id == g); z <- s["g2", i]
    expect_equal(mean(z), 0, tolerance = 1e-12); expect_equal(sd(z), 1, tolerance = 1e-12)
  }
})

test_that("run_viper scores with a precomputed regulon library", {
  d <- toy(genes = 300, cells = 8)
  files <- file.path(tempdir(), c("lib_a_pruned.rds", "lib_b_pruned.rds"))
  for (i in 1:2) saveRDS(d$regs[[i]], files[i])
  counts <- matrix(rpois(300 * 8, 5), 300, 8, dimnames = dimnames(d$sig))
  o <- CreateSeuratObject(as(counts, "CsparseMatrix"))
  suppressWarnings(o[["SCT"]] <- CreateAssayObject(data = as(log1p(counts), "CsparseMatrix")))
  out <- file.path(tempdir(), "viper_lib")
  r <- Runner$new(list(), tempdir(), "", tempdir(), list(), o, out, threads = 1,
                  regulon_library = files)
  nes <- suppressMessages(r$run_viper())
  expect_identical(nes, run_metaviper(suppressMessages(viper_signature(o)), d$regs, cores = 1))
  expect_true(file.exists(file.path(out, "viper_results.rds")))
  expect_error(Runner$new(list(), tempdir(), "", tempdir(), list(), o, out,
                          regulon_library = "no_such_file.rds"), "missing file")
})

test_that("ARACNe3 runs in its own directory, its cache is removed, and a failed run is retried", {
  d <- tempfile("aracne"); dir.create(d); out <- file.path(d, "out"); dir.create(out)
  fake <- file.path(d, "fake_aracne3.sh")
  writeLines(c("#!/bin/bash", "pwd > \"$(dirname $0)/wd.txt\"", "mkdir -p .ARACNe3_cached",
               "n=$(cat \"$(dirname $0)/calls\" 2>/dev/null || echo 0); echo $((n + 1)) > \"$(dirname $0)/calls\"",
               "[ $n -ge 1 ] || exit 134"), fake)
  Sys.chmod(fake, "755")
  file.create(file.path(d, c("exp.tsv", "regs.txt")))
  r <- Runner$new(list(), tempdir(), fake, tempdir(), list(), NULL, tempdir())
  p <- r$.__enclos_env__$private
  wd <- getwd()
  expect_warning(p$execute_aracne(file.path(d, "exp.tsv"), file.path(d, "regs.txt"), out, "run1", 1), "retry 1 of 2")
  expect_equal(readLines(file.path(d, "calls")), "2")
  expect_equal(readLines(file.path(d, "wd.txt")), normalizePath(out))
  expect_false(dir.exists(file.path(out, ".ARACNe3_cached")))
  expect_true(file.exists(file.path(out, "aracne3.attempt1.stderr")))
  expect_equal(getwd(), wd)
  writeLines("-5", file.path(d, "calls"))   # fails every time
  expect_error(suppressWarnings(p$execute_aracne(file.path(d, "exp.tsv"), file.path(d, "regs.txt"), out, "run1", 1)),
               "after 3 attempt")
})

test_that("an ARACNe3 network with no regulator of 25 targets is skipped when building regulons", {
  set.seed(4)
  m <- matrix(rnorm(300 * 60), 300, 60, dimnames = list(paste0("g", 1:300), paste0("c", 1:60)))
  base <- file.path(tempdir(), "sparse_net"); unlink(base, recursive = TRUE)
  write_net <- function(name, edges) {
    d <- file.path(base, name); dir.create(d, recursive = TRUE)
    f <- file.path(d, paste0("consolidated-net_", name, ".tsv"))
    write.table(data.frame(regulator.values = edges$r, target.values = edges$t, mi.values = runif(nrow(edges), 0.1, 0.5),
                           scc.values = 0.3, count.values = 1, log.p.values = -10),
                f, sep = "\t", quote = FALSE, row.names = FALSE)
    f
  }
  dense <- do.call(rbind, lapply(paste0("g", 1:4), function(r) data.frame(r = r, t = sample(paste0("g", 5:300), 40))))
  sparse <- data.frame(r = paste0("g", 1:5), t = paste0("g", 6:10))
  files <- c(write_net("tfs_clust-a", dense), write_net("cotfs_clust-a", sparse))
  r <- Runner$new(list(), tempdir(), "", tempdir(), list(), NULL, tempdir(), threads = 1)
  r$aracne_files <- files
  p <- r$.__enclos_env__$private
  msgs <- capture_messages(capture.output(regs <- p$generate_regulon_objects(base, m, base)))
  expect_true(any(grepl("skipping network cotfs_clust-a", msgs)))
  # the signature fallback is reported for the network used, not for the skipped one
  expect_true(any(grepl("^  tfs_clust-a: no metacells in this session", msgs)))
  expect_false(any(grepl("cotfs_clust-a: no metacells in this session", msgs, fixed = TRUE)))
  expect_equal(names(regs), "tfs_clust-a")
  expect_true(length(regs[[1]]) == 4)
  r$aracne_files <- files[2]
  expect_error(suppressMessages(p$generate_regulon_objects(base, m, base)), "No ARACNe3 network")
})

test_that("an ARACNe3 network with no edges (header only) is skipped, not an error", {
  set.seed(5)
  m <- matrix(rnorm(300 * 60), 300, 60, dimnames = list(paste0("g", 1:300), paste0("c", 1:60)))
  base <- file.path(tempdir(), "empty_net"); unlink(base, recursive = TRUE)
  d1 <- file.path(base, "tfs_clust-a"); d2 <- file.path(base, "cotfs_clust-a"); dir.create(d1, recursive = TRUE); dir.create(d2)
  hdr <- "regulator.values\ttarget.values\tmi.values\tscc.values\tcount.values\tlog.p.values"
  dense <- do.call(rbind, lapply(paste0("g", 1:3), function(r) data.frame(r = r, t = sample(paste0("g", 5:300), 40))))
  f1 <- file.path(d1, "consolidated-net_tfs_clust-a.tsv")
  writeLines(c(hdr, sprintf("%s\t%s\t%.3f\t0.3\t1\t-10", dense$r, dense$t, runif(nrow(dense), 0.1, 0.5))), f1)
  f2 <- file.path(d2, "consolidated-net_cotfs_clust-a.tsv"); writeLines(hdr, f2)
  r <- Runner$new(list(), tempdir(), "", tempdir(), list(), NULL, tempdir(), threads = 1)
  r$aracne_files <- c(f1, f2); p <- r$.__enclos_env__$private
  expect_message(regs <- p$generate_regulon_objects(base, m, base), "skipping network cotfs_clust-a: no regulator has 25 targets \\(0 edges\\)")
  expect_equal(names(regs), "tfs_clust-a")
})

# ---------------------------------------------------------------------------
# ARACNe3 orchestration, with a stand-in ARACNe3 executable. Uses simulate_seurat() and the planted edges from
# helper-fixtures.r.
# ---------------------------------------------------------------------------
sim <- suppressWarnings(simulate_seurat())
sim_mats <- suppressMessages(MetacellGenerator$new(sim$seurat_obj, tempfile("mc_"))$
  generate_metacell_matrices(num_neighbors = 1, min_metacells = 10))

#' Stand-in ARACNe3: logs its arguments to calls.log next to it and writes a
#' fixed network as the consolidated network of --runid in the -o folder.
fake_aracne <- function(dir, exit_status = 0) {
  dir.create(dir, recursive = TRUE, showWarnings = FALSE)
  network <- file.path(dir, "network.tsv")
  # each regulator -> 30 random genes, with varied MI (viper's mode-of-
  # regulation fit needs a spread of correlations; planted edges are too clean)
  set.seed(11)
  genes <- rownames(sim_mats[[1]])
  edges <- do.call(rbind, lapply(sim$regulators, function(r)
    data.frame(regulator = r, target = sample(setdiff(genes, r), 30))))
  writeLines(c(paste("regulator.values", "target.values", "mi.values",
                     "scc.values", "count.values", "log.p.values", sep = "\t"),
               paste(edges$regulator, edges$target, round(runif(nrow(edges), 0.1, 0.6), 3),
                     0.5, 1, -10, sep = "\t")),
             network)
  script <- file.path(dir, "fake_aracne3.sh")
  writeLines(c(
    "#!/bin/bash",
    sprintf("printf '%%s\\n' \"$*\" >> %s", shQuote(file.path(dir, "calls.log"))),
    sprintf("[ %d -eq 0 ] || exit %d", exit_status, exit_status),
    "while [ $# -gt 0 ]; do",
    "  case \"$1\" in -o) out=\"$2\";; --runid) id=\"$2\";; esac",
    "  shift",
    "done",
    sprintf("cp %s \"$out/consolidated-net_$id.tsv\"", shQuote(network))
  ), script)
  Sys.chmod(script, "755")
  script
}

make_runner <- function(bin, root = tempfile("runner_"), mats = sim_mats, ...) {
  dirs <- file.path(root, c("out", "out/aracne_results", "out/viper_results"))
  for (d in dirs) dir.create(d, recursive = TRUE, showWarnings = FALSE)
  reg_file <- file.path(root, "tfs.txt")
  writeLines(sim$regulators, reg_file)
  Runner$new(mats, dirs[1], bin, dirs[2], list(tfs = reg_file),
             sim$seurat_obj, dirs[3], threads = 1, ...)
}
read_calls <- function(bin) readLines(file.path(dirname(bin), "calls.log"))

test_that("ARACNe3 runs once per matrix and regulator set, on these matrices", {
  bin <- fake_aracne(tempfile("bin_"))
  runner <- make_runner(bin)
  runner$run_aracne()
  calls <- read_calls(bin)
  expect_length(calls, length(sim_mats))
  for (cl in names(sim_mats)) {
    input <- file.path(runner$aracne_output_path, "inputs", paste0("clust-", cl, ".tsv"))
    expect_true(any(grepl(normalizePath(input), calls, fixed = TRUE)))
    expect_true(file.exists(file.path(runner$aracne_output_path, paste0("tfs_clust-", cl),
                                      paste0("consolidated-net_tfs_clust-", cl, ".tsv"))))
  }
  expect_setequal(basename(runner$aracne_files),
                  paste0("consolidated-net_tfs_clust-", names(sim_mats), ".tsv"))
})

test_that("the ARACNe3 input file holds exactly the metacell matrix", {
  runner <- make_runner(fake_aracne(tempfile("bin_")))
  runner$run_aracne()
  for (cl in names(sim_mats)) {
    path <- file.path(runner$aracne_output_path, "inputs", paste0("clust-", cl, ".tsv"))
    header <- readLines(path, n = 1)
    expect_true(startsWith(header, "\t"))   # ARACNe3 counts samples from the header tabs
    expect_equal(lengths(regmatches(header, gregexpr("\t", header))), ncol(sim_mats[[cl]]))
    expect_equal(read_metacell_tsv(path), sim_mats[[cl]], tolerance = 1e-12)
  }
})

test_that("threads, seed and ARACNe3 arguments are passed; num_subnets replaces -x", {
  bin <- fake_aracne(tempfile("bin_"))
  make_runner(bin, seed = 7)$run_aracne()
  expect_true(all(grepl("--threads 1 --seed 7 -x 10$", read_calls(bin))))
  bin <- fake_aracne(tempfile("bin_"))
  r <- make_runner(bin, num_subnets = 3, aracne_args = "-x 10 --alpha 0.25")
  expect_equal(r$aracne_args, "-x 3 --alpha 0.25")
  r$run_aracne()
  expect_true(all(grepl("--seed 42 -x 3 --alpha 0.25$", read_calls(bin))))
})

test_that("files left in the output folder by earlier runs are not used", {
  bin <- fake_aracne(tempfile("bin_"))
  runner <- make_runner(bin)
  stale_run <- file.path(runner$aracne_output_path, paste0("tfs_clust-", names(sim_mats)[1]))
  dir.create(file.path(stale_run, "subnets"), recursive = TRUE)
  writeLines("stale", file.path(stale_run, "subnets", "subnet9.tsv"))
  runner$run_aracne()
  expect_false(file.exists(file.path(stale_run, "subnets", "subnet9.tsv")))
})

test_that("paths containing spaces are passed safely", {
  root <- file.path(tempfile("runner_"), "dir with spaces")
  bin <- fake_aracne(file.path(root, "bin dir"))
  make_runner(bin, root = root)$run_aracne()
  expect_length(read_calls(bin), length(sim_mats))
})

test_that("an ARACNe3 failure, or a missing binary, stops the run", {
  bin <- fake_aracne(tempfile("bin_"), exit_status = 3)
  expect_error(suppressWarnings(make_runner(bin)$run_aracne()), "ARACNe3 failed \\(exit 3\\)")
  expect_length(read_calls(bin), 1)   # only an abort (exit 134 / out_of_range) is retried
  expect_error(suppressWarnings(make_runner(file.path(tempdir(), "no-such-aracne"))$run_aracne()),
               "ARACNe3 failed")
})

test_that("invalid inputs are rejected with clear errors", {
  bin <- fake_aracne(tempfile("bin_"))
  expect_error(make_runner(bin, num_subnets = 0), "num_subnets")
  expect_error(make_runner(bin, num_subnets = 2.5), "num_subnets")
  expect_error(make_runner(bin, threads = 0), "threads")
  expect_error(make_runner(bin, aracne_jobs = 0), "aracne_jobs")
  expect_error(make_runner(bin, mats = list())$run_aracne(), "empty")
  expect_error(make_runner(bin, mats = setNames(sim_mats, rep("x", length(sim_mats))))$run_aracne(),
               "unique name")
  dup <- sim_mats[1]
  rownames(dup[[1]])[2] <- rownames(dup[[1]])[1]
  expect_error(make_runner(bin, mats = dup)$run_aracne(), "duplicate gene names")
  r <- make_runner(bin)
  r$regulator_files <- list(tfs = file.path(tempdir(), "no-such-regulators.txt"))
  expect_error(r$run_aracne(), "Regulator file\\(s\\) not found")
})

test_that("run_viper uses only this run's networks", {
  bin <- fake_aracne(tempfile("bin_"))
  runner <- make_runner(bin)
  runner$run_aracne()
  # A leftover network of another run, which would break VIPER if read.
  old <- file.path(runner$aracne_output_path, "tfs_clust-old")
  dir.create(old)
  writeLines("not a network", file.path(old, "consolidated-net_tfs_clust-old.tsv"))
  # a new Runner on the same folders, as in a fresh R session
  fresh <- Runner$new(sim_mats, runner$base_output_path, bin, runner$aracne_output_path,
                      runner$regulator_files, sim$seurat_obj, runner$viper_output_path, threads = 1)
  nes <- suppressMessages(suppressWarnings({ capture.output(x <- fresh$run_viper()); x }))
  expect_setequal(list.files(fresh$base_output_path, "_pruned\\.rds$"),
                  paste0("tfs_clust-", names(sim_mats), "_pruned.rds"))
  expect_setequal(rownames(nes), sim$regulators)
  expect_equal(colnames(nes), colnames(sim$seurat_obj))
  expect_equal(readRDS(file.path(fresh$viper_output_path, "viper_results.rds")), nes)
})

test_that("run_viper explains when ARACNe3 has not been run", {
  runner <- make_runner(fake_aracne(tempfile("bin_")))
  expect_error(runner$run_viper(), "run run_aracne\\(\\) first")
})

test_that("a retry after an abort uses a fresh cache and the next seed", {
  d <- tempfile("aracne"); dir.create(d); out <- file.path(d, "out"); dir.create(out)
  fake <- file.path(d, "fake_aracne3.sh")
  writeLines(c("#!/bin/bash", "printf '%s\\n' \"$*\" >> \"$(dirname $0)/args.log\"",
               "[ -d .ARACNe3_cached ] && echo cached >> \"$(dirname $0)/args.log\"", "mkdir -p .ARACNe3_cached",
               "n=$(cat \"$(dirname $0)/calls\" 2>/dev/null || echo 0); echo $((n + 1)) > \"$(dirname $0)/calls\"",
               "[ $n -ge 1 ] || { echo 'std::out_of_range' >&2; exit 1; }"), fake)
  Sys.chmod(fake, "755")
  file.create(file.path(d, c("exp.tsv", "regs.txt")))
  p <- Runner$new(list(), tempdir(), fake, tempdir(), list(), NULL, tempdir(), seed = 7)$.__enclos_env__$private
  expect_warning(p$execute_aracne(file.path(d, "exp.tsv"), file.path(d, "regs.txt"), out, "run1", 1), "retry 1 of 2")
  log <- readLines(file.path(d, "args.log"))
  expect_equal(length(log), 2)                       # no stale cache before either attempt
  expect_match(log[1], "--seed 7( |$)"); expect_match(log[2], "--seed 8( |$)")
})

test_that("names with spaces or underscores, a relative binary and round seeds work", {
  bin <- fake_aracne(tempfile("bin_"))
  mats <- setNames(sim_mats, paste0(c("CD4 T", "B/plasma", "mono")[seq_along(sim_mats)]))
  root <- tempfile("runner_")
  dirs <- file.path(root, c("out", "out/aracne_results", "out/viper_results"))
  for (x in dirs) dir.create(x, recursive = TRUE, showWarnings = FALSE)
  reg_file <- file.path(root, "tfs.txt"); writeLines(sim$regulators, reg_file)
  owd <- setwd(dirname(bin)); on.exit(setwd(owd))
  r <- Runner$new(mats, dirs[1], file.path(".", basename(bin)), dirs[2], list(co_tfs = reg_file),
                  sim$seurat_obj, dirs[3], threads = 1, seed = 1e5)
  r$run_aracne()
  setwd(owd)
  calls <- read_calls(bin)
  expect_length(calls, length(mats))
  expect_true(all(grepl("--seed 100000( |$)", calls)))
  expect_setequal(basename(dirname(r$aracne_files)),
                  paste0("co_tfs_clust-", gsub("[^A-Za-z0-9._+-]", "_", names(mats))))
  tab <- r$.__enclos_env__$private$run_table()
  expect_equal(tab$cluster[match("co_tfs_clust-CD4_T", tab$run_id)], "CD4 T")
  expect_error(Runner$new(list(), tempdir(), "", tempdir(), list(), NULL, tempdir(), seed = 2^31), "at most")
  clash <- setNames(sim_mats[1:2], c("a b", "a_b"))
  expect_error(make_runner(bin, mats = clash)$run_aracne(), "collide")
})

test_that("metaVIPER equals viper() on all networks at once", {
  d <- toy()
  nes <- score(d$sig, d$regs)
  expect_equal(nes, viper(d$sig, d$regs, method = "none", verbose = FALSE)[rownames(nes), ],
               tolerance = 1e-10)
})

test_that("curated tables are validated", {
  p <- priv(); genes <- paste0("g", 1:5)
  expect_error(p$table_to_regulon(data.frame(TF = "a", target = "g1"), genes), "source")
  expect_error(p$table_to_regulon(data.frame(source = "a", target = "zz"), genes), "no usable edge")
  r <- p$table_to_regulon(data.frame(source = factor(c("a", "a", "a", "b")), target = factor(c("g1", "g1", "g2", "g3")),
                                     weight = c(1, 1, 0, -2)), genes)
  expect_equal(r$a$tfmode, c(g1 = 1)); expect_equal(r$b$tfmode, c(g3 = -1))
})

test_that("a dead parallel worker stops the run; missing sample ids are rejected", {
  expect_error(check_workers(list(1, NULL), "VIPER scoring"), "worker died")
  o <- sim$seurat_obj; o$id <- NA
  expect_error(viper_signature(o), "missing values")
})

# ---------------------------------------------------------------------------
# ARACNe3 threads per run (aracne_threads)
# ---------------------------------------------------------------------------
test_that("the ARACNe3 schedule: threads split between aracne_jobs runs, or aracne_threads each", {
  s <- function(...) aracne_schedule(...)
  # aracne_threads NULL: the 1.0.0 split
  expect_identical(s(16, 12, 16), c(jobs = 12L, threads_per_run = 1L))
  expect_identical(s(16, 12, 1), c(jobs = 1L, threads_per_run = 16L))
  expect_identical(s(16, 12, 4), c(jobs = 4L, threads_per_run = 4L))
  expect_identical(s(16, 3, 8), c(jobs = 3L, threads_per_run = 5L))    # capped by the runs
  expect_identical(s(4, 12, 8), c(jobs = 4L, threads_per_run = 1L))    # capped by the threads
  expect_identical(s(7, 12, 2), c(jobs = 2L, threads_per_run = 3L))
  # aracne_threads set: exactly that many threads per run (aracne_jobs is NULL)
  expect_identical(s(16, 12, NULL, 1), c(jobs = 12L, threads_per_run = 1L))
  expect_identical(s(16, 40, NULL, 1), c(jobs = 16L, threads_per_run = 1L))
  expect_identical(s(16, 40, NULL, 4), c(jobs = 4L, threads_per_run = 4L))
  expect_identical(s(17, 40, NULL, 4), c(jobs = 4L, threads_per_run = 4L))
  expect_identical(s(16, 2, NULL, 3), c(jobs = 2L, threads_per_run = 3L))
  expect_identical(s(4, 12, NULL, 4), c(jobs = 1L, threads_per_run = 4L))
  # every combination: never more threads in use than `threads`, never more jobs than runs
  for (threads in 1:9) for (n_runs in 1:6) for (jobs in 1:9) {
    p <- s(threads, n_runs, jobs)
    expect_lte(p[["jobs"]], min(n_runs, threads))
    expect_lte(p[["jobs"]] * p[["threads_per_run"]], threads)
    for (per in seq_len(threads)) {
      p <- s(threads, n_runs, NULL, per)
      expect_identical(p[["threads_per_run"]], per)
      expect_identical(p[["jobs"]], as.integer(min(floor(threads / per), n_runs)))
    }
  }
})

test_that("aracne_threads is validated, and cannot be combined with aracne_jobs", {
  new_runner <- function(...) Runner$new(list(), tempdir(), "", tempdir(), list(), NULL, tempdir(), ...)
  r <- new_runner(threads = 4)
  expect_identical(r$aracne_threads, 1)                   # the default: one thread per run
  expect_null(r$aracne_jobs)
  r <- new_runner(threads = 4, aracne_jobs = 3)
  expect_identical(r$aracne_jobs, 3)
  expect_null(r$aracne_threads)
  r <- new_runner(threads = 4, aracne_threads = 2)
  expect_identical(r$aracne_threads, 2)
  expect_null(r$aracne_jobs)
  expect_error(new_runner(threads = 4, aracne_jobs = 4, aracne_threads = 1), "not both")
  expect_error(new_runner(threads = 4, aracne_jobs = 1, aracne_threads = 1), "not both")
  expect_error(new_runner(threads = 4, aracne_jobs = 0), "aracne_jobs")
  for (bad in list(0, -1, 1.5, NA, "1", c(1, 2), Inf)) {
    expect_error(new_runner(threads = 4, aracne_threads = bad), "aracne_threads")
  }
  expect_error(new_runner(threads = 4, aracne_threads = 5), "must not exceed `threads`")
})

test_that("with aracne_threads, every ARACNe3 run gets exactly that many threads; the log reports them", {
  bin <- fake_aracne(tempfile("bin_"))
  root <- tempfile("runner_")
  dirs <- file.path(root, c("out", "out/aracne_results", "out/viper_results"))
  for (d in dirs) dir.create(d, recursive = TRUE)
  reg_file <- file.path(root, "tfs.txt"); writeLines(sim$regulators, reg_file)
  r <- Runner$new(sim_mats, dirs[1], bin, dirs[2], list(tfs = reg_file), sim$seurat_obj, dirs[3],
                  threads = 2, aracne_threads = 1)
  n <- length(sim_mats)
  expect_message(r$run_aracne(), sprintf("ARACNe3: %d runs?, %d at a time, 1 thread per run", n, min(2, n)))
  calls <- read_calls(bin)
  expect_length(calls, n)
  expect_true(all(grepl("--threads 1 --seed 42", calls)))
  # without aracne_threads, aracne_jobs = 1 gives one run at a time with all threads (unchanged)
  bin <- fake_aracne(tempfile("bin_"))
  r <- Runner$new(sim_mats, dirs[1], bin, dirs[2], list(tfs = reg_file), sim$seurat_obj, dirs[3],
                  threads = 2, aracne_jobs = 1)
  expect_message(r$run_aracne(), sprintf("ARACNe3: %d runs?, 1 at a time, 2 threads per run", n))
  expect_true(all(grepl("--threads 2 --seed 42", read_calls(bin))))
})

test_that("by default every ARACNe3 run uses one thread, with up to `threads` runs at once", {
  bin <- fake_aracne(tempfile("bin_"))
  root <- tempfile("runner_")
  dirs <- file.path(root, c("out", "out/aracne_results", "out/viper_results"))
  for (d in dirs) dir.create(d, recursive = TRUE)
  reg_file <- file.path(root, "tfs.txt"); writeLines(sim$regulators, reg_file)
  r <- Runner$new(sim_mats, dirs[1], bin, dirs[2], list(tfs = reg_file), sim$seurat_obj, dirs[3],
                  threads = 2)
  n <- length(sim_mats)
  expect_message(r$run_aracne(), sprintf("ARACNe3: %d runs?, %d at a time, 1 thread per run", n, min(2, n)))
  calls <- read_calls(bin)
  expect_length(calls, n)
  expect_true(all(grepl("--threads 1 --seed 42", calls)))
  # the package default threads = 4 gives 4 runs of one thread each
  expect_identical(aracne_schedule(4, 12, NULL, Runner$new(list(), tempdir(), "", tempdir(), list(),
                                                           NULL, tempdir())$aracne_threads),
                   c(jobs = 4L, threads_per_run = 1L))
})

# ---------------------------------------------------------------------------
# The public functions give exactly what the Runner computes
# ---------------------------------------------------------------------------
test_that("write_aracne_input() writes the Runner's ARACNe3 input files", {
  runner <- make_runner(fake_aracne(tempfile("bin_")))
  runner$run_aracne()
  for (cl in names(sim_mats)) {
    f <- tempfile(fileext = ".tsv")
    expect_identical(write_aracne_input(sim_mats[[cl]], f), f)
    expect_identical(unname(tools::md5sum(f)),
                     unname(tools::md5sum(file.path(runner$aracne_output_path, "inputs",
                                                    paste0("clust-", cl, ".tsv")))))
  }
  dup <- sim_mats[[1]][c(1, 1, 2), ]
  f <- tempfile()
  write_aracne_input(dup, f)
  expect_length(readLines(f), 3)                       # the header and two distinct genes
  expect_error(write_aracne_input(unname(dup), f), "row and column names")
})

test_that("build_regulons() and run_metaviper() reproduce run_viper() exactly", {
  bin <- fake_aracne(tempfile("bin_"))
  runner <- make_runner(bin)
  runner$run_aracne()
  nes <- quiet(runner$run_viper())
  files <- runner$aracne_files
  ids <- basename(dirname(files))
  groups <- sub("^tfs_clust-", "", ids)
  out <- tempfile("regulons_")
  regs <- quiet(build_regulons(files, sim_mats[groups], output_dir = out))
  expect_named(regs, ids)
  for (id in ids) {
    saved <- file.path(runner$base_output_path, paste0(id, c("_unpruned.rds", "_pruned.rds")))
    expect_identical(regs[[id]], readRDS(saved[2]))
    expect_identical(unname(tools::md5sum(file.path(out, paste0(id, c("_unpruned.rds", "_pruned.rds"))))),
                     unname(tools::md5sum(saved)))
  }
  # an independent recomputation with viper's functions
  net <- read.delim(files[1])
  tmp <- tempfile()
  write.table(net[, 1:3], tmp, sep = "\t", row.names = FALSE, col.names = FALSE, quote = FALSE)
  manual <- quiet(viper::aracne2regulon(tmp, sim_mats[[groups[1]]], format = "3col", verbose = FALSE))
  expect_identical(regs[[1]], viper::pruneRegulon(manual, 50, adaptive = TRUE, eliminate = TRUE))
  # scoring
  sig <- suppressMessages(viper_signature(sim$seurat_obj))
  expect_identical(run_metaviper(sig, regs, cores = runner$viper_cores, chunk_size = runner$viper_chunk_size), nes)
  expect_identical(run_metaviper(sig, regs, cores = 1, chunk_size = NULL), nes)
  # one matrix for every network, in parallel
  same <- quiet(build_regulons(files[1], sim_mats[[groups[1]]], cores = 2))
  expect_identical(same[[1]], regs[[1]])
})

test_that("build_regulons() skips networks without a regulator of 25 targets and validates its input", {
  set.seed(4)
  m <- matrix(rnorm(300 * 60), 300, 60, dimnames = list(paste0("g", 1:300), paste0("c", 1:60)))
  base <- tempfile("nets_")
  write_net <- function(name, r, t) {
    d <- file.path(base, name); dir.create(d, recursive = TRUE)
    f <- file.path(d, paste0("consolidated-net_", name, ".tsv"))
    writeLines(c("regulator.values\ttarget.values\tmi.values\tscc.values\tcount.values\tlog.p.values",
                 sprintf("%s\t%s\t%.3f\t0.3\t1\t-10", r, t, runif(length(r), 0.1, 0.5))), f)
    f
  }
  dense <- do.call(rbind, lapply(paste0("g", 1:3), function(r) data.frame(r = r, t = sample(paste0("g", 5:300), 40))))
  f1 <- write_net("tfs_clust-a", dense$r, dense$t)
  f2 <- write_net("cotfs_clust-a", paste0("g", 1:5), paste0("g", 6:10))
  expect_message(regs <- build_regulons(c(f1, f2), m, verbose = FALSE),
                 "skipping network cotfs_clust-a: no regulator has 25 targets \\(5 edges\\)")
  expect_named(regs, "tfs_clust-a")
  expect_identical(suppressMessages(build_regulons(f2, m, verbose = FALSE)), setNames(list(), character()))
  expect_named(build_regulons(f1, m, ids = "x", verbose = FALSE), "x")
  expect_error(build_regulons(file.path(base, "none.tsv"), m), "not found")
  expect_error(build_regulons(c(f1, f2), list(m)), "one matrix per network")
  expect_error(build_regulons(c(f1, f2), m, ids = c("a", "a")), "unique")
  expect_error(build_regulons(f1, m, cores = 0), "cores")
})

test_that("viper_signature() z-scores the SCT data within each sample, as an independent computation does", {
  set.seed(9)
  m <- matrix(rpois(80 * 30, 2), 80, 30, dimnames = list(paste0("g", 1:80), paste0("c", 1:30)))
  m[5, ] <- 0                                          # a gene with no counts is dropped
  o <- suppressWarnings(CreateSeuratObject(as(m, "CsparseMatrix")))
  suppressWarnings(o[["SCT"]] <- CreateAssayObject(data = as(log1p(m), "CsparseMatrix")))
  o$id <- rep(c("s1", "s2", "s3"), each = 10)
  sig <- suppressMessages(viper_signature(o))
  x <- log1p(m)[rowSums(m) > 0, ]
  manual <- do.call(cbind, lapply(c("s1", "s2", "s3"), function(g) {
    z <- t(scale(t(x[, o$id == g])))
    z[!is.finite(z)] <- 0
    z
  }))
  expect_equal(sig, manual[, colnames(m)], tolerance = 1e-12, ignore_attr = TRUE)
  expect_identical(dimnames(sig), list(rownames(x), colnames(m)))
  o$id <- NULL
  one <- suppressMessages(viper_signature(o))
  z <- t(scale(t(x)))
  z[!is.finite(z)] <- 0
  expect_equal(one, z, tolerance = 1e-12, ignore_attr = TRUE)
  expect_error(viper_signature(m), "SCT assay")
})

test_that("run_metaviper() validates its input and accepts a single regulon", {
  d <- toy()
  expect_identical(run_metaviper(d$sig, d$regs[[1]]), run_metaviper(d$sig, d$regs[1]))
  expect_error(run_metaviper(as.data.frame(d$sig), d$regs), "numeric matrix")
  expect_error(run_metaviper(unname(d$sig), d$regs), "row \\(gene\\) and column names")
  expect_error(run_metaviper(d$sig, list()), "non-empty list")
  # an unclassed single regulon is accepted as one
  plain <- unclass(d$regs[[1]])
  expect_identical(run_metaviper(d$sig, plain), run_metaviper(d$sig, d$regs[1]))
  # malformed regulons are rejected with a clear message
  no_lik <- lapply(d$regs[[2]], function(g) list(tfmode = g$tfmode))
  expect_error(run_metaviper(d$sig, list(d$regs[[1]], no_lik)), "Not a valid regulon: element\\(s\\) 2")
  short <- d$regs[[1]]
  short[[1]]$likelihood <- short[[1]]$likelihood[-1]
  expect_error(run_metaviper(d$sig, list(short)), "Not a valid regulon: element\\(s\\) 1")
  unnamed <- d$regs[[1]]
  names(unnamed[[1]]$tfmode) <- NULL
  expect_error(run_metaviper(d$sig, list(unnamed)), "Not a valid regulon")
  expect_error(run_metaviper(d$sig, list(1:3)), "Not a valid regulon")
  expect_error(run_metaviper(d$sig, list(list(a = 1))), "Not a valid regulon")
  expect_error(run_metaviper(d$sig, d$regs, cores = 0), "cores")
  expect_error(run_metaviper(d$sig, d$regs, chunk_size = 0), "chunk_size")
})
