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
#' (`id`), so each cell is compared with the other cells from its own sample.
#' The integrated assay is not used here. It holds only the integration
#' features, and `aracne2regulon()` drops any edge whose regulator or target is
#' missing from the signature, so using it would restrict activity to
#' regulators whose own gene happens to be an integration feature.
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
#' @field threads Number of threads: split between the concurrent ARACNe3
#'                    runs (`aracne_jobs`); also caps the regulon-building
#'                    workers (at most 8) and sets the `viper_cores` default.
#' @field seed ARACNe3 seed (a whole number up to 2^31 - 1). A run retried
#'                    after an ARACNe3 abort uses seed + attempt - 1.
#' @field aracne_args Extra ARACNe3 command-line arguments, e.g. the number of
#'                    subnetworks (`-x`) and FDR (`--alpha`). ARACNe3's own
#'                    default is a single subnetwork.
#' @field num_subnets Number of ARACNe3 subnetworks (`-x`); NULL (default)
#'                    keeps the `-x` in `aracne_args`. When set, it replaces any
#'                    `-x` there.
#' @field aracne_files Consolidated network files written by `run_aracne()`.
#' @field aracne_jobs ARACNe3 runs (cluster x regulator set) executed at once;
#'                    `threads` is split evenly between them. Each run is
#'                    independent, so on a many-core machine this is the
#'                    main speed-up. ARACNe3 with more than one thread is not
#'                    bit-reproducible for a given seed. When networks
#'                    must be reproduced exactly, set aracne_jobs = threads,
#'                    no larger than the number of ARACNe3 runs, so that
#'                    each run gets one thread.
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
#'                    are split between them. Forked R workers gradually copy
#'                    the parent's memory, so very many workers on a large
#'                    object can exhaust RAM, so the default is capped at 8.
#'                    Cells are scored with one BLAS thread, in the workers
#'                    and in this R process (needs RhpcBLASctl; without it,
#'                    set OPENBLAS_NUM_THREADS=1 before starting R).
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
#'                    has at least 2 cells, as viper() needs). NULL: one chunk
#'                    per worker.
#' @field utils A [Utils] object used to validate arguments.
#' @examples
#' \dontrun{
#' # Needs an ARACNe3 executable; `metacells` comes from MetacellGenerator and
#' # `integrated` is the clustered Seurat object.
#' runner <- Runner$new(metacells, "out", "/path/to/ARACNe3_app_release",
#'                      "out/aracne_results", regulator_files(), integrated,
#'                      "out/viper_results", threads = 4)
#' runner$run_aracne()
#' nes <- runner$run_viper()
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
    #' @param aracne_jobs        Concurrent ARACNe3 runs (see field docs).
    #' @param extra_regulons     Optional curated regulons (see field docs).
    #' @param extra_regulons_mode "separate" or "merge" (see field docs).
    #' @param num_subnets        ARACNe3 subnetworks, `-x` (see field docs).
    initialize = function(metacell_mat, base_output_path, aracne_binary_path,
                          aracne_output_path, regulator_files, seurat_obj,
                          viper_output_path, threads = 4, seed = 42,
                          aracne_args = "-x 10",
                          viper_cores = min(threads, 8),
                          viper_chunk_size = 2000,
                          regulon_library = NULL,
                          aracne_jobs = 1, extra_regulons = NULL,
                          extra_regulons_mode = c("separate", "merge"),
                          num_subnets = NULL) {
      self$utils <- Utils$new()
      self$utils$check_whole_number(threads, "threads")
      self$utils$check_whole_number(seed, "seed", minimum = 0)
      if (seed > .Machine$integer.max - 2) {   # a retry uses seed + 1 or seed + 2
        stop("`seed` must be at most ", .Machine$integer.max - 2, " (ARACNe3 reads a 32-bit integer).")
      }
      self$utils$check_whole_number(aracne_jobs, "aracne_jobs")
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
        private$save_matrix_for_aracne(self$metacell_mat[[cl]], exp_file)
        for (k in which(tab$cluster == cl)) {
          runs[[length(runs) + 1]] <-
            list(exp_file = exp_file, reg = self$regulator_files[[tab$reg[k]]],
                 run_id = tab$run_id[k])
        }
      }
      # never more concurrent runs than threads
      n_jobs <- max(1, min(self$aracne_jobs, length(runs), self$threads))
      thr <- max(1, floor(self$threads / n_jobs))
      message(sprintf("  ARACNe3: %d runs, %d at a time x %d threads",
                      length(runs), n_jobs, thr))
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
      private$check_workers(files, "ARACNe3")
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
    #' Builds regulons from this run's ARACNe3 networks and infers protein
    #' activity (NES) for every cell. Saves the NES matrix (regulators x
    #' cells) to `viper_results.rds`; with `extra_regulons` in "separate"
    #' mode, also the curated activity to `viper_results_curated.rds`.
    run_viper = function() {
      exp_mat <- private$build_signature(self$seurat_obj)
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
      viper_results <- private$run_viper_helper(exp_mat, regulon_list)
      viper_results_path <-
        file.path(self$viper_output_path, "viper_results.rds")
      dir.create(self$viper_output_path, recursive = TRUE,
                 showWarnings = FALSE)
      private$save_viper_results(viper_results, viper_results_path)
      if (!is.null(curated)) {
        private$save_viper_results(
          private$run_viper_helper(exp_mat, list(curated)),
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

    # Write a Matrix in ARACNe3 Input Format
    #
    # @param expression_matrix Genes x samples, with row and column names.
    # @param output_file       Destination path.
    save_matrix_for_aracne = function(expression_matrix, output_file) {
      if (is.null(colnames(expression_matrix)) ||
            is.null(rownames(expression_matrix))) {
        stop("Expression matrix must have row and column names.")
      }
      expression_matrix <-
        expression_matrix[!duplicated(rownames(expression_matrix)), ,
                          drop = FALSE]
      # The header line starts with an empty field for the gene column.
      cat("\t", file = output_file, append = FALSE)
      suppressWarnings(
        write.table(expression_matrix, file = output_file, sep = "\t",
                    quote = FALSE, row.names = TRUE, col.names = TRUE,
                    append = TRUE)
      )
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

    # Build the VIPER Gene Expression Signature
    #
    # @param seurat_obj A Seurat object with an SCT assay and, for multiple
    #                   samples, an `id` column.
    #
    # @return           Dense matrix, genes x cells: SCT log-corrected counts
    #                   z-scored per gene within each sample. Genes that don't
    #                   vary within a sample get 0 for that sample.
    build_signature = function(seurat_obj) {
      dat <- LayerData(seurat_obj, assay = "SCT", layer = "data")
      dat <- dat[Matrix::rowSums(dat) > 0, , drop = FALSE]
      groups <- if ("id" %in% colnames(seurat_obj@meta.data)) {
        as.character(seurat_obj$id)
      } else {
        rep("all", ncol(seurat_obj))
      }
      if (anyNA(groups)) stop("The `id` column has missing values; every cell needs a sample id.")
      small <- names(which(table(groups) < 10))
      if (length(unique(groups)) > 1 && length(small) > 0) {
        warning("Sample(s) with fewer than 10 cells (", paste(small, collapse = ", "),
                "): their per-sample z-scores are unreliable.", call. = FALSE)
      }
      sig <- matrix(0, nrow(dat), ncol(dat), dimnames = dimnames(dat))
      for (g in unique(groups)) {
        idx <- which(groups == g)
        x <- as.matrix(dat[, idx, drop = FALSE])
        mu <- rowMeans(x)
        sdv <- sqrt(rowSums((x - mu)^2) / max(length(idx) - 1, 1))
        z <- (x - mu) / sdv
        z[!is.finite(z)] <- 0
        sig[, idx] <- z
      }
      message(sprintf("  signature: %d genes x %d cells, %d sample(s)",
                      nrow(sig), ncol(sig), length(unique(groups))))
      return(sig)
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
      # Networks are independent, so build their regulons in parallel.
      tab <- private$run_table()
      regulon_list <- parallel::mclapply(aracne_output_files,
                                         function(aracne_file) {
        aracne_data_for_viper <-
          private$prep_aracne_output_for_viper(aracne_file)
        prefix <- basename(dirname(aracne_file))
        # A network in which no regulator has 25 targets (viper()'s minsize),
        # as ARACNe3 can learn from a lineage with few metacells, scores
        # nothing, and aracne2regulon() can fail on it; skip it.
        if (max(c(0, table(aracne_data_for_viper$regulator))) < 25) {
          message(sprintf("  skipping network %s: no regulator has 25 targets (%d edges)",
                          prefix, nrow(aracne_data_for_viper)))
          return("skip")
        }
        cl <- tab$cluster[match(prefix, tab$run_id)]
        eset <- if (!is.na(cl)) {
          self$metacell_mat[[cl]]
        } else {
          message(sprintf("  %s: no metacells in this session; mode of regulation from the signature", prefix))
          exp_mat
        }
        regulon <- private$generate_regulon(aracne_data_for_viper, eset,
                                            output_base_path, prefix)
        return(regulon)
      }, mc.cores = min(self$threads, 8), mc.preschedule = FALSE)
      failed <- vapply(regulon_list, inherits, logical(1), "try-error")
      if (any(failed)) {
        stop("Regulon construction failed for: ",
             paste(aracne_output_files[failed], collapse = ", "), "\n",
             as.character(regulon_list[[which(failed)[1]]]))
      }
      private$check_workers(regulon_list, "Regulon construction")
      names(regulon_list) <- basename(dirname(aracne_output_files))
      regulon_list <- Filter(function(x) !identical(x, "skip"), regulon_list)
      if (length(regulon_list) == 0) {
        stop("No ARACNe3 network has a regulator with 25 targets.")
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

    # Stop if a Forked Worker Died
    #
    # `mclapply()` returns NULL (with only a warning) for a worker that was
    # killed, e.g. out of memory; that must not pass as a missing result.
    check_workers = function(results, what) {
      failed <- vapply(results, inherits, logical(1), "try-error")
      if (any(failed)) stop(as.character(results[[which(failed)[1]]]))
      if (any(vapply(results, is.null, logical(1)))) {
        stop(what, ": a parallel worker died without a result (out of memory?). ",
             "Use fewer parallel jobs or more memory.")
      }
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
    },

    # Load and Process ARACNe Output File
    #
    # This helper function loads an ARACNe output file, processes its content,
    # and prepares it for VIPER analysis.
    #
    # @param aracne_file The path to the ARACNe output file.
    #
    # @return            A data frame containing the processed ARACNe data with
    #                    columns "regulator", "target", and "mi"
    #                    (mutual information).
    prep_aracne_output_for_viper = function(aracne_file) {
      cat("Loading ARACNe output file:", aracne_file, "\n")

      # A network with no edges (header only) is returned empty, to be skipped
      if (length(readLines(aracne_file, n = 2)) < 2) {
        return(data.frame(regulator = character(), target = character(),
                          mi = numeric()))
      }

      # Load ARACNe output file without headers
      aracne_data <- read.table(aracne_file, header = FALSE, sep = "\t",
                                check.names = FALSE, stringsAsFactors = FALSE,
                                skip = 1)

      # Only include the first three columns
      aracne_data <- aracne_data[, 1:3]

      # Define column names manually
      colnames(aracne_data) <- c("regulator", "target", "mi")

      # Convert the 'mi' column to numeric
      aracne_data$mi <- as.numeric(aracne_data$mi)

      return(aracne_data)
    },

    # Generate Regulon Object from ARACNe Output
    #
    # This helper function generates a regulon object from ARACNe output data
    # and an expression matrix. The regulon object is then saved to the
    # specified output directory.
    #
    # @param aracne_data      A data frame containing ARACNe output data.
    # @param exp_mat          An expression matrix associated with the ARACNe
    #                         network.
    # @param output_base_path The base directory where the regulon objects
    #                         will be saved.
    # @param file_prefix      The prefix for the saved regulon files.
    #
    # @return                 A pruned regulon object suitable for VIPER
    #                         analysis.
    generate_regulon = function(aracne_data, exp_mat, output_base_path,
                                file_prefix) {
      # Process ARACNe results for VIPER analysis
      private$reg_process(aracne_data, exp_mat, output_base_path, file_prefix)

      # Load the pruned regulon object
      pruned_regulon_file <-
        file.path(output_base_path, paste0(file_prefix, "_pruned.rds"))
      pruned_regulon <- readRDS(pruned_regulon_file)

      return(pruned_regulon)
    },

    # Run VIPER on a List of Regulon Objects
    #
    # This function runs VIPER analysis on a list of regulon objects using an
    # expression matrix. It processes each regulon object and returns the
    # VIPER scores.
    #
    # @param exp_mat      An expression matrix used for VIPER analysis.
    # @param regulon_list A list of regulon objects generated from ARACNe
    #                     output.
    #
    # @return             A list of VIPER results for each regulon object.
    run_viper_helper = function(exp_mat, regulon_list) {
      viper_results <- private$execute_viper(exp_mat, regulon_list)

      # Check contents of viper_results
      if (length(viper_results) == 0 || any(sapply(viper_results, is.null))) {
        stop("VIPER results are empty or not properly formed.")
      }

      return(viper_results)
    },

    # Process ARACNe Results for VIPER Analysis
    #
    # Converts ARACNe output into a regulon object suitable for VIPER analysis,
    # including an optional pruning step to refine the regulon.
    #
    # @param a_file   Path to the ARACNe final network file in TSV format.
    # @param exp_mat  Expression matrix used to generate the ARACNe network
    #                 (genes x samples).
    # @param out_dir  Directory where the processed regulon objects will be
    #                 saved.
    # @param out_name Prefix for the saved regulon files.
    reg_process = function(a_file, exp_mat, out_dir, out_name = "") {
      # Convert ARACNe output to regulon object
      processed_reg <- private$convert_to_regulon(a_file, exp_mat)

      # Save the unpruned regulon object
      private$save_regulon(processed_reg, out_dir,
                           paste0(out_name, "_unpruned.rds"))

      # Prune the regulon to refine it
      pruned_reg <- private$prune_regulon(processed_reg)

      # Save the pruned regulon object
      private$save_regulon(pruned_reg, out_dir,
                           paste0(out_name, "_pruned.rds"))
    },

    # Convert ARACNe Output to Regulon Object
    #
    # @param a_file  Path to the ARACNe network file.
    # @param exp_mat Expression matrix associated with the ARACNe network.
    #
    # @return        A regulon object suitable for VIPER analysis.
    convert_to_regulon = function(aracne_data, exp_mat) {
      if (is.null(aracne_data) || nrow(aracne_data) == 0) {
        stop("ARACNe data is empty or not available.")
      }

      if (is.null(dim(exp_mat))) {
        stop("Expression matrix is not correctly formatted or is NULL.")
      }

      # Create a temporary file to store processed ARACNe data
      temp_file <- tempfile()
      write.table(aracne_data, temp_file, sep = "\t", row.names = FALSE,
                  col.names = FALSE, quote = FALSE)

      tryCatch({
        regulon_object <- aracne2regulon(afile = temp_file, eset = exp_mat,
                                         format = "3col", verbose = TRUE)
      }, error = function(e) {
        cat("Error during regulon conversion: ", e$message, "\n")
        stop("Failed to convert ARACNe output to regulon object: ", e$message)
      })

      unlink(temp_file)

      if (is.null(regulon_object) || length(regulon_object) == 0) {
        stop("Regulon object is NULL or empty.")
      }

      return(regulon_object)
    },

    # Save Regulon Object to File
    #
    # @param regulon   The regulon object to be saved.
    # @param out_dir   The directory for saving the regulon file.
    # @param file_name The name of the file to save the regulon object in.
    save_regulon = function(regulon, out_dir, file_name) {
      saveRDS(regulon, file = file.path(out_dir, file_name))
    },

    # Prune Regulon Object
    #
    # Applies pruning to a regulon object to refine its content.
    #
    # @param regulon The regulon object to be pruned.
    #
    # @return        A pruned regulon object.
    prune_regulon = function(regulon) {
      viper::pruneRegulon(regulon, 50, adaptive = TRUE, eliminate = TRUE)
    },

    # Run metaVIPER, Parallel Over Cells
    #
    # Equivalent to `viper(exp_mat, regulon_list, method = "none")` with the
    # default network weighting: each regulator's NES is its mean over the
    # networks that contain it, weighted by |NES|. Two changes make it scale.
    # (1) Networks are accumulated one at a time; `viper()` itself stacks
    # every network's NES into one regulators x cells x networks array, which
    # for tens of thousands of cells and dozens of networks can need hundreds
    # of GB. (2) With
    # `method = "none"` each cell's enrichment depends only on that cell, so
    # cells are split into chunks of at most `viper_chunk_size` cells, scored
    # by `viper_cores` parallel workers; the result is identical to scoring
    # them together, and a worker's memory no longer grows with the dataset.
    #
    # @param exp_mat      The signature from `build_signature()`.
    # @param regulon_list Regulons, one per ARACNe3 network.
    #
    # @return NES matrix, regulators x cells.
    execute_viper = function(exp_mat, regulon_list) {
      # method = "radix" sorts in the C locale, so the order of regulators
      # (the rows of the NES matrix) does not depend on the session's locale.
      regs <- sort(unique(as.character(unlist(lapply(regulon_list, names)))),
                   method = "radix")
      parent_pid <- Sys.getpid()
      score_chunk <- function(cols) {
        # One BLAS and OpenMP thread while scoring, so that scores do not
        # depend on the number of threads, and forked workers do not each
        # start a BLAS sized to the whole node (oversubscription slows scoring
        # considerably). A chunk scored in this process (one chunk, or one
        # worker) restores the caller's setting afterwards.
        if (requireNamespace("RhpcBLASctl", quietly = TRUE)) {
          if (Sys.getpid() == parent_pid) {
            old_blas <- RhpcBLASctl::blas_get_num_procs()
            old_omp <- RhpcBLASctl::omp_get_max_threads()
            on.exit({
              RhpcBLASctl::blas_set_num_threads(old_blas)
              RhpcBLASctl::omp_set_num_threads(old_omp)
            }, add = TRUE)
          }
          RhpcBLASctl::blas_set_num_threads(1)
          RhpcBLASctl::omp_set_num_threads(1)
        }
        x <- exp_mat[, cols, drop = FALSE]
        one <- ncol(x) == 1   # viper() fails on a one-column matrix
        if (one) x <- cbind(x, x)
        num <- matrix(0, length(regs), ncol(x), dimnames = list(regs, colnames(x)))
        den <- num
        for (r in regulon_list) {
          # viper() errors ("wts^2: non-numeric argument") when no regulator
          # has minsize (25) targets in the signature, as in a network learned
          # from a lineage with very few cells; such a network scores nothing.
          n_in <- vapply(r, function(g) sum(names(g$tfmode) %in% rownames(x)), integer(1))
          if (!any(n_in >= 25)) next
          nes <- viper::viper(x, r, method = "none", verbose = FALSE)
          idx <- match(rownames(nes), regs)
          w <- abs(nes)
          num[idx, ] <- num[idx, ] + nes * w
          den[idx, ] <- den[idx, ] + w
        }
        out <- num / den
        out[den == 0] <- 0
        out <- out[rowSums(den) > 0, , drop = FALSE]
        if (one) out <- out[, 1, drop = FALSE]
        out
      }
      # Equal-sized chunks of at most viper_chunk_size cells (one per worker
      # if NULL); viper() fails on a one-column matrix, so every chunk gets
      # >= 2 columns.
      n <- ncol(exp_mat)
      n_chunks <- if (is.null(self$viper_chunk_size)) self$viper_cores else
        ceiling(n / self$viper_chunk_size)
      n_chunks <- max(1, min(n_chunks, floor(n / 2)))
      chunks <- if (n_chunks == 1) list(seq_len(n)) else
        split(seq_len(n), cut(seq_len(n), n_chunks, labels = FALSE))
      parts <- parallel::mclapply(chunks, score_chunk,
                                  mc.cores = min(self$viper_cores, n_chunks),
                                  mc.preschedule = FALSE)
      private$check_workers(parts, "VIPER scoring")
      # viper() skips regulators with fewer than 25 targets in the signature
      # (its minsize); a regulator no network scored is dropped rather than
      # reported as an all-zero row. Chunks can differ only through cells
      # whose NES is exactly 0 everywhere, so keep regulators any chunk scored.
      keep <- sort(unique(as.character(unlist(lapply(parts, rownames)))),
                   method = "radix")
      parts <- lapply(parts, function(p) {
        m <- matrix(0, length(keep), ncol(p), dimnames = list(keep, colnames(p)))
        m[rownames(p), ] <- p
        m
      })
      do.call(cbind, parts)[, colnames(exp_mat), drop = FALSE]
    },

    # Save VIPER Results to File
    #
    # This function saves the VIPER analysis results to a specified file in
    # RDS format.
    #
    # @param viper_results A list of VIPER results to be saved.
    # @param output_path   The file path where the VIPER results will be
    #                      saved.
    #
    # @return              None.
    save_viper_results = function(viper_results, output_path) {
      saveRDS(viper_results, file = output_path)
    }
  )
)
