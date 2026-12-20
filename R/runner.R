#' Runner Class for Running ARACNe and VIPER Analyses
#'
#' @description
#' Runs ARACNe3 on each network group's metacell matrix (by default one per
#' lineage plus all cells; or one per cluster), once per regulator set,
#' converts the consolidated networks to regulons, and infers protein activity
#' with VIPER. Scoring with all networks at once gives
#' metaVIPER: each regulator's NES is the |NES|-weighted mean over the networks
#' that contain it.
#'
#' The VIPER signature covers every gene in the SCT assay: SCT-corrected log
#' counts (the `data` layer) are z-scored gene by gene within each sample
#' (`id`), so each cell is compared with the other cells from its own sample
#' (see [viper_signature()]). The integrated assay is not used here. It holds
#' only the integration features, and `aracne2regulon()` drops any edge whose
#' regulator or target is missing from the signature, so using it would
#' restrict activity to regulators whose own gene happens to be an
#' integration feature.
#'
#' @field metacell_mat Named list of CPM metacell matrices (genes x
#'                     metacells), one per network group, from
#'                     MetacellGenerator. Names should be distinct after
#'                     characters other than letters, digits, `.`, `_`, `+`
#'                     and `-` are replaced by `_` (they name the run files).
#' @field base_output_path The base path for output files.
#' @field aracne_binary_path The path to the ARACNe3 binary executable.
#' @field aracne_output_path The path to save ARACNe3 output files.
#' @field regulator_files A named list of paths to regulator files.
#' @field seurat_obj A Seurat object with an SCT assay.
#' @field viper_output_path The path to save VIPER output files.
#' @field threads Number of threads: shared by the concurrent ARACNe3 runs
#'                    (by default up to `threads` runs of one thread each; see
#'                    `aracne_threads` and `aracne_jobs`); also caps
#'                    the regulon-building workers (at most 8) and sets the
#'                    `viper_cores` default.
#' @field seed ARACNe3 seed (a whole number up to 2^31 - 1). A run retried
#'                    after an ARACNe3 abort uses seed + attempt - 1.
#' @field aracne_args Extra ARACNe3 command-line arguments, e.g. the number of
#'                    subnetworks (`-x`) and FDR (`--alpha`). ARACNe3's own
#'                    default is a single subnetwork.
#' @field num_subnets Number of ARACNe3 subnetworks (`-x`); NULL (default)
#'                    keeps the `-x` in `aracne_args`. When set, it replaces any
#'                    `-x` there.
#' @field aracne_files Consolidated network files written by `run_aracne()`.
#' @field aracne_jobs ARACNe3 runs (cluster x regulator set) executed at once,
#'                    with `threads` split evenly between them
#'                    (`floor(threads / jobs)` threads per run, where jobs is
#'                    `aracne_jobs` capped by the number of runs and by
#'                    `threads`). NULL unless given (the default is one thread
#'                    per run; see `aracne_threads`); giving both is an error.
#'                    Runs with more than one thread are faster, but their
#'                    networks are not reproducible.
#' @field aracne_threads Threads of every ARACNe3 run: 1 (default) unless
#'                    `aracne_jobs` is given, in which case it is NULL. Every
#'                    run uses exactly this many threads, and
#'                    `floor(threads / aracne_threads)` runs (at most the
#'                    number of runs) execute at once, so by default up to
#'                    `threads` runs execute at once. With one thread per run,
#'                    ARACNe3 gives identical networks for a given seed,
#'                    however many runs execute at once; more threads per run
#'                    are faster but not reproducible.
#' @field extra_regulons Optional curated regulons: a data frame or a
#'                    .csv/.tsv path with columns source (or tf), target and
#'                    optionally weight (its sign is the mode of regulation),
#'                    e.g. CollecTRI. Self-loops are dropped. NULL
#'                    (default): ARACNe3 networks only.
#' @field extra_regulons_mode "separate" (default): score the curated
#'                    regulons on their own and save them next to the PISCES
#'                    activity (viper_results_curated.rds). "merge": add them
#'                    to metaVIPER as one more network, weighted together
#'                    with the ARACNe3 networks.
#' @field viper_cores Parallel VIPER workers (default min(threads, 8)); cells
#'                    are split between them (see [run_metaviper()]). Forked
#'                    R workers gradually copy the parent's memory, so very
#'                    many workers on a large object can exhaust RAM, so the
#'                    default is capped at 8. Cells are scored with one BLAS
#'                    thread, in the workers and in this R process.
#' @field regulon_library Optional precomputed regulons to score with instead
#'                    of networks learned from this dataset: paths to pruned
#'                    regulon .rds files, e.g.
#'                    Sys.glob("/path/to/regulons/*_pruned.rds"). With a
#'                    library, run_aracne() is not needed; this also covers
#'                    datasets too small to learn networks from (fewer than
#'                    ~600 cells with the default metacell settings).
#' @field viper_chunk_size Cells scored per worker task. Cells are split into
#'                    chunks of at most this many cells, handed to the
#'                    `viper_cores` workers one at a time, so a worker's
#'                    memory depends on the chunk, not on the dataset (a chunk
#'                    has at least 2 cells, as viper() needs). NULL: all cells
#'                    in one chunk. For a given `viper_chunk_size` the activity
#'                    is identical whatever `viper_cores`; a different
#'                    `viper_chunk_size` can change it by floating-point
#'                    rounding (see [run_metaviper()]).
#' @field utils A [Utils] object used to validate arguments.
#' @examples
#' \dontrun{
#' # Needs an ARACNe3 executable; `metacells` comes from MetacellGenerator and
#' # `integrated` is the clustered Seurat object.
#' runner <- Runner$new(metacells, "out", "/path/to/ARACNe3_app_release",
#'                      "out/aracne_results", regulator_files(), integrated,
#'                      "out/viper_results", threads = 4)
#' # One thread per ARACNe3 run (default), 4 runs at a time: identical
#' # networks for a given seed
#' runner$run_aracne()
#' nes <- runner$run_viper()
#'
#' # Faster runs, but networks that can differ between repeated runs: two
#' # threads per ARACNe3 run, 2 runs at a time
#' runner <- Runner$new(metacells, "out", "/path/to/ARACNe3_app_release",
#'                      "out/aracne_results", regulator_files(), integrated,
#'                      "out/viper_results", threads = 4, aracne_threads = 2)
#' }
#' @export
Runner <- R6Class( # nolint
  "Runner",
  public = list(
    metacell_mat = NULL,
    base_output_path = NULL,
    aracne_binary_path = NULL,
    aracne_output_path = NULL,
    regulator_files = NULL,
    seurat_obj = NULL,
    viper_output_path = NULL,
    threads = NULL,
    seed = NULL,
    aracne_args = NULL,
    aracne_files = NULL,
    viper_cores = NULL,
    viper_chunk_size = NULL,
    regulon_library = NULL,
    aracne_jobs = NULL,
    aracne_threads = NULL,
    extra_regulons = NULL,
    extra_regulons_mode = NULL,
    num_subnets = NULL,
    utils = NULL,

    #' @description
    #' Initialize the Runner Class
    #'
    #' @param metacell_mat       Named list of metacell matrices.
    #' @param base_output_path   The base path for output files.
    #' @param aracne_binary_path The path to the ARACNe3 binary executable.
    #' @param aracne_output_path The path to save ARACNe3 output files.
    #' @param regulator_files    A named list of paths to regulator files.
    #' @param seurat_obj         A Seurat object with an SCT assay.
    #' @param viper_output_path  The path to save VIPER output files.
    #' @param threads            Number of threads (see field docs).
    #' @param seed               Seed for random number generation to ensure
    #'                           reproducibility.
    #' @param aracne_args        Extra ARACNe3 arguments (see field docs).
    #' @param viper_cores        Parallel VIPER workers (see field docs).
    #' @param viper_chunk_size   Cells per VIPER task (see field docs).
    #' @param regulon_library    Precomputed regulon files (see field docs).
    #' @param aracne_jobs        Concurrent ARACNe3 runs, with `threads` split
    #'                           between them (see field docs); NULL (default)
    #'                           means one thread per run (`aracne_threads`).
    #'                           Give it or `aracne_threads`, not both.
    #' @param extra_regulons     Optional curated regulons (see field docs).
    #' @param extra_regulons_mode "separate" or "merge" (see field docs).
    #' @param num_subnets        ARACNe3 subnetworks, `-x` (see field docs).
    #' @param aracne_threads     Threads per ARACNe3 run (see field docs); NULL
    #'                           (default) means 1 unless `aracne_jobs` is
    #'                           given.
    initialize = function(metacell_mat, base_output_path, aracne_binary_path,
                          aracne_output_path, regulator_files, seurat_obj,
                          viper_output_path, threads = 4, seed = 42,
                          aracne_args = "-x 10",
                          viper_cores = min(threads, 8),
                          viper_chunk_size = 2000,
                          regulon_library = NULL,
                          aracne_jobs = NULL, extra_regulons = NULL,
                          extra_regulons_mode = c("separate", "merge"),
                          num_subnets = NULL, aracne_threads = NULL) {
      self$utils <- Utils$new()
      self$utils$check_whole_number(threads, "threads")
      self$utils$check_whole_number(seed, "seed", minimum = 0)
      if (seed > .Machine$integer.max - 2) {   # a retry uses seed + 1 or seed + 2
        stop("`seed` must be at most ", .Machine$integer.max - 2, " (ARACNe3 reads a 32-bit integer).")
      }
      if (!is.null(aracne_jobs) && !is.null(aracne_threads)) {
        stop("Give `aracne_jobs` or `aracne_threads`, not both: with `aracne_threads`, ",
             "floor(threads / aracne_threads) ARACNe3 runs execute at once.")
      }
      # Default: one thread per ARACNe3 run, which gives identical networks
      # for a given seed.
      if (is.null(aracne_jobs) && is.null(aracne_threads)) aracne_threads <- 1
      if (is.null(aracne_threads)) {
        self$utils$check_whole_number(aracne_jobs, "aracne_jobs")
      } else {
        self$utils$check_whole_number(aracne_threads, "aracne_threads")
        if (aracne_threads > threads) {
          stop("`aracne_threads` (", aracne_threads, ") must not exceed `threads` (",
               threads, ").")
        }
      }
      self$utils$check_whole_number(viper_cores, "viper_cores")
      if (!is.null(viper_chunk_size)) {
        self$utils$check_whole_number(viper_chunk_size, "viper_chunk_size")
      }
      if (!is.null(num_subnets)) {
        self$utils$check_whole_number(num_subnets, "num_subnets")
        aracne_args <- trimws(gsub("(^|\\s)-x\\s*\\S+", " ", aracne_args))
        aracne_args <- trimws(paste("-x", num_subnets, aracne_args))
      }
      self$num_subnets <- num_subnets
      if (is.null(names(metacell_mat))) {
        names(metacell_mat) <- as.character(seq_along(metacell_mat))
      }
      self$metacell_mat <- metacell_mat
      self$base_output_path <- base_output_path
      self$aracne_binary_path <- aracne_binary_path
      self$aracne_output_path <- aracne_output_path
      self$regulator_files <- regulator_files
      self$seurat_obj <- seurat_obj
      self$viper_output_path <- viper_output_path
      self$threads <- threads
      self$seed <- seed
      self$aracne_args <- aracne_args
      self$viper_cores <- viper_cores
      self$viper_chunk_size <- viper_chunk_size
      if (!is.null(regulon_library) && !all(file.exists(regulon_library))) {
        stop("regulon_library: missing file(s): ",
             paste(regulon_library[!file.exists(regulon_library)],
                   collapse = ", "))
      }
      self$regulon_library <- regulon_library
      self$aracne_jobs <- aracne_jobs
      self$aracne_threads <- aracne_threads
      self$extra_regulons <- extra_regulons
      self$extra_regulons_mode <- match.arg(extra_regulons_mode)
    },

    #' @description
    #' Run ARACNe3
    #'
    #' Writes each network group's metacell matrix as ARACNe3 input and runs
    #' ARACNe3 once per matrix and regulator set.
    run_aracne = function() {
      private$check_metacell_mats(self$metacell_mat)
      private$check_regulator_files(self$regulator_files)
      input_dir <- file.path(self$aracne_output_path, "inputs")
      dir.create(input_dir, recursive = TRUE, showWarnings = FALSE)
      tab <- private$run_table()
      runs <- list()
      for (cl in names(self$metacell_mat)) {
        exp_file <- file.path(input_dir, paste0("clust-", private$safe_id(cl), ".tsv"))
        write_aracne_input(self$metacell_mat[[cl]], exp_file)
        for (k in which(tab$cluster == cl)) {
          runs[[length(runs) + 1]] <-
            list(exp_file = exp_file, reg = self$regulator_files[[tab$reg[k]]],
                 run_id = tab$run_id[k])
        }
      }
      plan <- aracne_schedule(self$threads, length(runs), self$aracne_jobs,
                              self$aracne_threads)
      n_jobs <- plan[["jobs"]]
      thr <- plan[["threads_per_run"]]
      message(sprintf("  ARACNe3: %d run%s, %d at a time, %d thread%s per run",
                      length(runs), if (length(runs) == 1) "" else "s", n_jobs,
                      thr, if (thr == 1) "" else "s"))
      files <- parallel::mclapply(runs, function(r) {
        output_dir <- file.path(self$aracne_output_path, r$run_id)
        # Start from an empty folder, so no file of an earlier run remains.
        unlink(output_dir, recursive = TRUE)
        dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
        private$execute_aracne(r$exp_file, r$reg, output_dir, r$run_id, thr)
        net <- file.path(output_dir, paste0("consolidated-net_", r$run_id, ".tsv"))
        if (!file.exists(net)) stop("ARACNe3 produced no network: ", net)
        net
      }, mc.cores = n_jobs, mc.preschedule = FALSE)
      check_workers(files, "ARACNe3")
      retried <- vapply(runs, function(r) length(Sys.glob(file.path(
        self$aracne_output_path, r$run_id, "aracne3.attempt*.stderr"))), numeric(1))
      if (n_jobs > 1 && any(retried > 0)) {   # with one job the warnings already reached this process
        warning(sprintf("ARACNe3 was retried for %s (a retry uses seed + attempt - 1; see aracne3.attempt*.stderr)",
                        paste(vapply(runs[retried > 0], `[[`, "", "run_id"), collapse = ", ")),
                call. = FALSE)
      }
      self$aracne_files <- unlist(files)
      invisible(self$aracne_files)
    },

    #' @description
    #' Run VIPER Analysis
    #'
    #' Builds regulons from this run's ARACNe3 networks with
    #' [build_regulons()] (or reads the `regulon_library`) and infers protein
    #' activity (NES) for every cell with [run_metaviper()], scoring the
    #' signature from [viper_signature()]. Saves the NES matrix (regulators x
    #' cells) to `viper_results.rds`; with `extra_regulons` in "separate"
    #' mode, also the curated activity to `viper_results_curated.rds`.
    run_viper = function() {
      exp_mat <- viper_signature(self$seurat_obj)
      regulon_list <- if (!is.null(self$regulon_library)) {
        message(sprintf("  scoring with %d library regulon set(s)",
                        length(self$regulon_library)))
        lib <- lapply(self$regulon_library, readRDS)
        bad <- !vapply(lib, inherits, logical(1), "regulon")
        if (any(bad)) {
          stop("regulon_library: not a regulon object (one network per file): ",
               paste(self$regulon_library[bad], collapse = ", "))
        }
        lib
      } else {
        private$generate_regulon_objects(self$aracne_output_path, exp_mat,
                                         self$base_output_path)
      }
      curated <- NULL
      if (!is.null(self$extra_regulons)) {
        curated <- private$table_to_regulon(self$extra_regulons,
                                            rownames(exp_mat))
        if (self$extra_regulons_mode == "merge") {
          regulon_list <- c(regulon_list, list(curated))
          curated <- NULL
        }
      }
      score <- function(regulons) {
        run_metaviper(exp_mat, regulons, cores = self$viper_cores,
                      chunk_size = self$viper_chunk_size)
      }
      viper_results <- score(regulon_list)
      dir.create(self$viper_output_path, recursive = TRUE,
                 showWarnings = FALSE)
      saveRDS(viper_results, file.path(self$viper_output_path, "viper_results.rds"))
      if (!is.null(curated)) {
        saveRDS(score(list(curated)),
                file.path(self$viper_output_path, "viper_results_curated.rds"))
      }
      message("VIPER analysis completed and results saved.")
      invisible(viper_results)
    }
  ),

  #############################################################################
  #                           PRIVATE METHODS                                 #
  #############################################################################
  private = list(
    # Convert a TF-Target Table to a VIPER Regulon
    #
    # @param tab   Data frame or .csv/.tsv path: source (or tf), target,
    #              optional weight (sign = mode of regulation).
    # @param genes Genes in the signature; other targets are dropped.
    #
    # @return A `regulon` object (likelihood 1 for every target).
    table_to_regulon = function(tab, genes) {
      if (is.character(tab)) {
        tab <- if (grepl("\\.(tsv|txt)$", tab)) read.delim(tab) else read.csv(tab)
      }
      tab <- as.data.frame(tab)
      if (!"source" %in% names(tab)) names(tab)[names(tab) == "tf"] <- "source"
      if (!all(c("source", "target") %in% names(tab))) {
        stop("extra_regulons needs columns `source` (or `tf`) and `target`; found: ",
             paste(names(tab), collapse = ", "))
      }
      if (!"weight" %in% names(tab)) tab$weight <- 1
      tab$source <- as.character(tab$source)
      tab$target <- as.character(tab$target)
      tab$weight <- as.numeric(tab$weight)
      tab <- tab[!is.na(tab$weight) & tab$weight != 0 &
                   tab$source != tab$target & tab$target %in% genes, ]
      pair <- paste(tab$source, tab$target, sep = "\r")
      conflict <- unique(pair[duplicated(pair)][vapply(pair[duplicated(pair)], function(p)
        length(unique(sign(tab$weight[pair == p]))) > 1, logical(1))])
      if (length(conflict) > 0) {
        warning(length(conflict), " curated source-target pair(s) listed with both signs; ",
                "the first listed sign is used.", call. = FALSE)
      }
      tab <- tab[!duplicated(pair), ]
      if (nrow(tab) == 0) {
        stop("extra_regulons: no usable edge (none with a target in the signature and a non-zero weight).")
      }
      reg <- lapply(split(tab, tab$source), function(d)
        list(tfmode = setNames(sign(d$weight), d$target),
             likelihood = rep(1, nrow(d))))
      class(reg) <- "regulon"
      reg
    },

    # Execute ARACNe3
    #
    # @param exp_file        ARACNe3 input matrix.
    # @param regulators_file Regulator list for this run.
    # @param output_dir      Output directory.
    # @param run_id          ARACNe3 run identifier (names the network file).
    execute_aracne = function(exp_file, regulators_file, output_dir, run_id,
                              threads = self$threads, attempts = 3) {
      exp_file <- normalizePath(exp_file)
      regulators_file <- normalizePath(regulators_file)
      output_dir <- normalizePath(output_dir)
      # the binary is called from output_dir, so resolve a relative path first
      binary <- self$aracne_binary_path
      if (grepl("/", binary, fixed = TRUE)) binary <- normalizePath(binary, mustWork = FALSE)
      num <- function(x) format(x, scientific = FALSE, trim = TRUE)
      args_for <- function(seed) {
        c("-e", shQuote(exp_file), "-r", shQuote(regulators_file),
          "-o", shQuote(output_dir), "--runid", shQuote(run_id),
          "--threads", num(threads), "--seed", num(seed), self$aracne_args)
      }
      # ARACNe3 caches its null model in ./.ARACNe3_cached/ of the working
      # directory and draws random numbers only when it computes it, so with a
      # shared cache the networks of a seed depended on what earlier runs had
      # cached, and parallel runs read and wrote the same files. Each run gets
      # its own working directory (its output directory), removed afterwards.
      # ARACNe3 can abort intermittently (std::out_of_range in MaxEnt pruning
      # when only one direction of a regulator-regulator edge passes the FDR
      # cut). Only such an abort is retried, from a fresh cache with the next
      # seed (seed + attempt - 1), so a retried network is reproducible but
      # differs from a first-attempt network. Other failures stop at once.
      cache <- file.path(output_dir, ".ARACNe3_cached")
      old <- setwd(output_dir)
      on.exit({
        setwd(old)
        unlink(cache, recursive = TRUE)
      })
      stderr_file <- file.path(output_dir, "aracne3.stderr")
      for (i in seq_len(attempts)) {
        unlink(cache, recursive = TRUE)
        status <- system2(binary, args_for(self$seed + i - 1),
                          stdout = file.path(output_dir, "aracne3.stdout"),
                          stderr = stderr_file)
        if (status == 0) break
        err <- if (file.exists(stderr_file)) readLines(stderr_file, warn = FALSE) else character()
        aborted <- status == 134 || any(grepl("out_of_range", err, fixed = TRUE))
        if (!aborted) break
        if (i < attempts) {
          file.copy(file.path(output_dir, "aracne3.stderr"),
                    file.path(output_dir, sprintf("aracne3.attempt%d.stderr", i)), overwrite = TRUE)
          warning(sprintf("ARACNe3 failed (exit %s) for %s; retry %d of %d",
                          status, run_id, i, attempts - 1), call. = FALSE)
        }
      }
      if (status != 0) {
        stop("ARACNe3 failed (exit ", status, ") for ", run_id, " after ", i,
             " attempt(s); see ", stderr_file)
      }
    },

    # Process ARACNe Output Files to Generate Regulon Objects
    #
    # @param aracne_output_base_dir Where this Runner's networks are, if
    #                               `run_aracne()` was not called in this
    #                               session (only the networks of this
    #                               Runner's matrices and regulator sets are
    #                               read, never leftovers of other runs).
    # @param exp_mat                The VIPER signature (genes x cells),
    #                               used for the mode of regulation only
    #                               when a network's metacells are absent.
    # @param output_base_path       Where the regulon objects are saved.
    #
    # @return                       A list of regulon objects.
    generate_regulon_objects = function(aracne_output_base_dir, exp_mat,
                                        output_base_path) {
      aracne_output_files <- self$aracne_files
      if (is.null(aracne_output_files)) {
        aracne_output_files <-
          private$expected_network_files(aracne_output_base_dir)
      }

      if (length(aracne_output_files) == 0) {
        stop("No ARACNe3 networks to score with: run run_aracne() first, ",
             "or set `aracne_files` or `regulon_library`.")
      }
      missing <- aracne_output_files[!file.exists(aracne_output_files)]
      if (length(missing) > 0) {
        stop("ARACNe3 network(s) not found; run run_aracne() first:\n",
             paste(missing, collapse = "\n"))
      }

      # Each regulon's mode of regulation is estimated on the matrix ARACNe3
      # saw (that group's metacells). Networks loaded from elsewhere, with no
      # metacells in this session, fall back to the VIPER signature.
      tab <- private$run_table()
      ids <- basename(dirname(aracne_output_files))
      groups <- tab$cluster[match(ids, tab$run_id)]
      esets <- lapply(groups, function(cl) if (is.na(cl)) exp_mat else self$metacell_mat[[cl]])
      regulon_list <- build_regulons(aracne_output_files, esets,
                                     output_dir = output_base_path, ids = ids,
                                     cores = min(self$threads, 8))
      if (length(regulon_list) == 0) {
        stop("No ARACNe3 network has a regulator with 25 targets.")
      }
      # Report the fallback only for networks that were used (not skipped).
      for (id in intersect(ids[is.na(groups)], names(regulon_list))) {
        message(sprintf("  %s: no metacells in this session; mode of regulation from the signature", id))
      }

      return(regulon_list)
    },

    # The Networks `run_aracne()` Writes for This Runner
    #
    # @param base_dir ARACNe3 output directory.
    #
    # @return         Paths of the consolidated networks, one per metacell
    #                 matrix and regulator set (named by run).
    expected_network_files = function(base_dir = self$aracne_output_path) {
      runs <- private$run_table()$run_id
      setNames(file.path(base_dir, runs,
                         paste0("consolidated-net_", runs, ".tsv")), runs)
    },

    # File-Safe Form of a Name (letters, digits, `.`, `_`, `+`, `-`)
    safe_id = function(x) gsub("[^A-Za-z0-9._+-]", "_", x),

    # One Row per ARACNe3 Run: Regulator Set, Metacell Matrix, Run Id
    #
    # The run id `<regulator set>_clust-<matrix>` names the run's folder and
    # network file; names are made file-safe, and must stay distinct.
    run_table = function() {
      regs <- names(self$regulator_files)
      cls <- names(self$metacell_mat)
      tab <- expand.grid(reg = as.character(regs), cluster = as.character(cls),
                         stringsAsFactors = FALSE)
      tab$run_id <- if (nrow(tab) == 0) character() else
        paste0(private$safe_id(tab$reg), "_clust-", private$safe_id(tab$cluster))
      if (anyDuplicated(tab$run_id) || anyDuplicated(private$safe_id(cls))) {
        stop("Metacell matrix or regulator set names collide once made file-safe ",
             "(characters other than letters, digits, . _ + - become _): ",
             paste(unique(c(tab$run_id[duplicated(tab$run_id)],
                            cls[duplicated(private$safe_id(cls))])), collapse = ", "))
      }
      tab
    },

    # Check the Metacell Matrices Passed to the Runner
    check_metacell_mats = function(metacell_mats) {
      usage <- paste("`metacell_mat` must be the named list returned by",
                     "MetacellGenerator$generate_metacell_matrices() or",
                     "generate_network_groups().")
      mat_names <- names(metacell_mats)
      if (!is.list(metacell_mats) || length(metacell_mats) == 0) {
        stop("Metacell matrix list is empty. ", usage)
      }
      if (is.null(mat_names) || any(!nzchar(mat_names)) ||
            anyDuplicated(mat_names)) {
        stop("Every metacell matrix needs a unique name. ", usage)
      }
      for (mat_name in mat_names) {
        mat <- metacell_mats[[mat_name]]
        if (!is.matrix(mat) || !is.numeric(mat) || is.null(rownames(mat)) ||
              is.null(colnames(mat))) {
          stop(sprintf(paste("Metacell matrix '%s' must be a numeric matrix",
                             "with gene (row) and metacell (column) names."),
                       mat_name))
        }
        if (anyDuplicated(rownames(mat))) {
          stop(sprintf("Metacell matrix '%s' has duplicate gene names.",
                       mat_name))
        }
      }
    },

    # Check the Regulator Files
    check_regulator_files = function(regulator_files) {
      reg_names <- names(regulator_files)
      if (length(regulator_files) == 0 || is.null(reg_names) ||
            any(!nzchar(reg_names)) || anyDuplicated(reg_names)) {
        stop("`regulator_files` must be a non-empty list with unique names.")
      }
      missing <- unlist(regulator_files)[!file.exists(unlist(regulator_files))]
      if (length(missing) > 0) {
        stop("Regulator file(s) not found: ", paste(missing, collapse = ", "))
      }
    }
  )
)

# How Many ARACNe3 Runs Execute at Once, and With How Many Threads Each
#
# @param threads        Threads available to all runs together.
# @param n_runs         Number of ARACNe3 runs.
# @param aracne_jobs    Runs at once when `aracne_threads` is NULL; then
#                       `threads` is split evenly between them. Not used
#                       (may be NULL) when `aracne_threads` is set.
# @param aracne_threads Threads of every run, or NULL.
#
# @return Integer vector: `jobs` (runs at once, never more than the runs,
#         and with `aracne_threads` NULL never more than `threads`) and
#         `threads_per_run` (at least 1).
aracne_schedule <- function(threads, n_runs, aracne_jobs, aracne_threads = NULL) {
  if (is.null(aracne_threads)) {
    jobs <- max(1, min(aracne_jobs, n_runs, threads))
    per_run <- max(1, floor(threads / jobs))
  } else {
    jobs <- max(1, min(floor(threads / aracne_threads), n_runs))
    per_run <- aracne_threads
  }
  c(jobs = as.integer(jobs), threads_per_run = as.integer(per_run))
}
