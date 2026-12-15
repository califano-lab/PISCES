#' Broad lineage for each Blueprint/ENCODE main label (SingleR reference used
#' by the Preprocessor).
#' @noRd
BLUEPRINT_LINEAGE <- c(
  "B-cells" = "lymphoid", "CD4+ T-cells" = "lymphoid", "CD8+ T-cells" = "lymphoid",
  "NK cells" = "lymphoid", "DC" = "myeloid", "Eosinophils" = "myeloid",
  "Macrophages" = "myeloid", "Monocytes" = "myeloid", "Neutrophils" = "myeloid",
  "HSC" = "progenitor", "Erythrocytes" = "progenitor",
  "Endothelial cells" = "endothelial", "Epithelial cells" = "epithelial",
  "Keratinocytes" = "epithelial", "Adipocytes" = "stromal",
  "Chondrocytes" = "stromal", "Fibroblasts" = "stromal",
  "Mesangial cells" = "stromal", "Myocytes" = "stromal", "Pericytes" = "stromal",
  "Skeletal muscle" = "stromal", "Smooth muscle" = "stromal",
  "Astrocytes" = "neural", "Neurons" = "neural", "Melanocytes" = "neural")

#' MetacellGenerator Class for Generating Metacell Matrices
#'
#' @description
#' This class builds, for every sufficiently large group of cells (a lineage,
#' all cells, or an expression cluster), a matrix of metacells to use as
#' ARACNe3 input. Metacells raise the sequencing depth of the profiles that
#' networks are inferred from: a metacell is the sum of the SCT-corrected
#' counts of a seed cell and its nearest neighbours in the same group, with
#' neighbours ranked by Pearson correlation of those counts.
#'
#' **Metacell size follows UMI depth.** By default the number of cells per
#' metacell is set per group from the UMI depth of its cells, so that
#' metacells average at least `target_depth` UMIs (10,000 by default), with at
#' least `min_cells_per_metacell` cells (6 by default):
#' `cells_per_metacell = max(min_cells_per_metacell, ceiling(target_depth / mean UMIs per cell))`,
#' i.e. the seed cell plus `cells_per_metacell - 1` neighbours. Depth is the
#' observed (raw) UMI count of each cell (`nCount_RNA`), as in pyviper; the
#' metacells themselves sum SCT-corrected counts, whose per-cell totals are
#' close to the sample's median depth, and are then CPM-normalised. Data of 1,667 or more UMIs
#' per cell get 6-cell metacells (a cell and its 5 nearest neighbours, the size
#' used by earlier versions); shallower data get larger metacells (500 UMIs: 20
#' cells). Without the floor, deep data would get one cell per metacell (no
#' pooling). This is the rule of the Califano lab's pyviper
#' (`pp.repr_metacells(min_median_depth = 10000)`) and of the original PISCES
#' recommendation (metacells of > 10,000 UMIs), plus the floor;
#' `min_cells_per_metacell = 1` gives the pyviper rule exactly. A fixed size can
#' still be set with `num_neighbors`.
#'
#' `sub_size` seed cells are drawn at random per group, and each metacell is
#' CPM-normalised (ARACNe3 requires depth-normalised input). Drawing seeds
#' first is equivalent to building one metacell per cell and keeping a random
#' `sub_size` of them, but needs only `sub_size` x n correlations. ARACNe
#' assumes independent samples, so `max_overlap` also caps the metacells per
#' group so that each cell is used in at most `max_overlap` metacells on
#' average: each cell appears on average `n_metacells * cells_per_metacell / n`
#' times.
#'
#' @field seurat_obj       A Seurat object with an SCT assay and
#'                         `seurat_clusters` set.
#' @field base_output_path Directory where metacell matrices are saved.
#' @field seed             RNG seed for seed-cell sampling (NULL: use the
#'                         session's random state). The caller's random number
#'                         stream is restored afterwards.
#' @field summary          Data frame, one row per group built so far: cells,
#'                         mean UMIs per cell, cells per metacell, metacells,
#'                         and the realised UMI depth of the metacells.
#' @examples
#' # A toy object with what the class reads: an SCT assay with counts, the
#' # raw UMI depth (nCount_RNA) and a grouping column.
#' set.seed(1)
#' counts <- matrix(rpois(400 * 300, 5), nrow = 400,
#'                  dimnames = list(paste0("gene", 1:400), paste0("cell", 1:300)))
#' obj <- Seurat::CreateSeuratObject(counts)
#' obj[["SCT"]] <- Seurat::CreateAssayObject(counts = counts)
#' obj$seurat_clusters <- rep(c("0", "1"), each = 150)
#' generator <- MetacellGenerator$new(obj, file.path(tempdir(), "metacells"))
#' mats <- generator$generate_metacell_matrices(min_metacells = 10)
#' sapply(mats, dim)
#' generator$summary
#' @export
MetacellGenerator <- R6Class( # nolint
  "MetacellGenerator",
  public = list(
    seurat_obj = NULL,
    base_output_path = NULL,
    seed = 42,
    summary = NULL,

    #' @description
    #' Initialize the MetacellGenerator Object
    #'
    #' @param seurat_obj       A Seurat object containing the single-cell data.
    #' @param base_output_path A string specifying the base path where output
    #'                         files will be saved.
    #' @param seed             RNG seed for seed-cell sampling (NULL: use the
    #'                         session's random state).
    initialize = function(seurat_obj, base_output_path, seed = 42) {
      if (!is.null(seed)) Utils$new()$check_whole_number(seed, "seed", minimum = 0)
      self$seurat_obj <- seurat_obj
      self$base_output_path <- base_output_path
      self$seed <- seed
    },

    #' @description
    #' Generate Metacell Matrices for ARACNe Analysis
    #'
    #' @param out_name      Prefix for the saved metacell matrix files.
    #' @param size_thresh   Groups with this many cells or fewer are skipped.
    #' @param target_depth  Mean UMIs per metacell to reach (default 10,000):
    #'                      each group's metacells pool
    #'                      `max(min_cells_per_metacell, ceiling(target_depth /
    #'                      mean UMIs per cell))` cells (raw UMIs, `depth_col`).
    #'                      Used when `num_neighbors` is NULL.
    #' @param min_cells_per_metacell Smallest number of cells pooled per
    #'                      metacell under the depth rule (default 6; 1 = no
    #'                      floor, deep groups then get single-cell metacells,
    #'                      as in pyviper). With a floor m, cells per metacell =
    #'                      `max(m, ceiling(target_depth / mean UMIs per cell))`.
    #'                      Used when `num_neighbors` is NULL.
    #' @param num_neighbors NULL (default): metacell size from `target_depth`.
    #'                      A whole number: fixed size, every metacell sums a
    #'                      seed cell and this many neighbours (earlier
    #'                      versions used 5). Cannot be combined with an
    #'                      explicit `min_cells_per_metacell`; UMI depth is then
    #'                      optional (only reported in the summary).
    #' @param sub_size      Maximum number of metacells (seed cells) per
    #'                      group (at most one per cell; `max_overlap` can cap
    #'                      it further). Must be >= `min_metacells` when
    #'                      `max_overlap` is set.
    #' @param max_overlap   If set, also cap the metacells per group at
    #'                      `max_overlap * n / cells_per_metacell`, so that on
    #'                      average no cell is used in more than `max_overlap`
    #'                      metacells (default 1). ARACNe assumes independent
    #'                      samples; heavy reuse of cells in small groups
    #'                      makes metacells non-independent (e.g. 100
    #'                      six-cell metacells from 60 cells use each cell
    #'                      10 times). NULL disables the cap.
    #' @param min_metacells Groups left with fewer metacells than this are
    #'                      skipped (only applies when `max_overlap` is set).
    #' @param group_by      Metadata column defining the cell groups to build
    #'                      networks for (default: the gene-expression clusters).
    #' @param allow_empty   Return an empty list instead of stopping when no
    #'                      group is large enough.
    #' @param depth_col     Metadata column with each cell's raw UMI count
    #'                      (default "nCount_RNA"; if that column is absent, the
    #'                      counts of the RNA assay are summed). A different
    #'                      column name must exist when the depth rule is used.
    #'
    #' @return              A named list (one entry per retained group) of
    #'                      CPM-normalised metacell matrices, genes x metacells.
    #'                      The per-group sizes and depths are added to
    #'                      `summary` and saved as `{out_name}_summary.csv`
    #'                      (metacell depths there are summed raw UMIs).
    generate_metacell_matrices =
      function(out_name = "metacell", size_thresh = 50, target_depth = 10000,
               num_neighbors = NULL, min_cells_per_metacell = 6,
               sub_size = 1000, max_overlap = 1,
               min_metacells = 100, group_by = "seurat_clusters",
               allow_empty = FALSE, depth_col = "nCount_RNA") {
        u <- Utils$new()
        u$check_whole_number(sub_size, "sub_size")
        u$check_whole_number(size_thresh, "size_thresh", minimum = 0)
        u$check_whole_number(min_metacells, "min_metacells")
        u$check_whole_number(min_cells_per_metacell, "min_cells_per_metacell")
        if (!is.null(max_overlap) && sub_size < min_metacells) {
          stop("`sub_size` (", sub_size, ") is below `min_metacells` (", min_metacells,
               "), so no group could qualify.")
        }
        if (!is.null(num_neighbors)) {
          u$check_whole_number(num_neighbors, "num_neighbors", minimum = 0)
          if (!missing(min_cells_per_metacell)) {
            stop("Set either `num_neighbors` (fixed size) or ",
                 "`min_cells_per_metacell` (floor of the depth rule), not both.")
          }
        } else if (!is.numeric(target_depth) || length(target_depth) != 1 ||
                     !is.finite(target_depth) || target_depth <= 0) {
          stop("`target_depth` must be a single positive number ",
               "(or set `num_neighbors` for a fixed metacell size).")
        }
        if (!is.null(max_overlap) &&
              (!is.numeric(max_overlap) || length(max_overlap) != 1 ||
                 !is.finite(max_overlap) || max_overlap <= 0)) {
          stop("`max_overlap` must be a single positive number or NULL.")
        }
        if (!group_by %in% colnames(self$seurat_obj@meta.data)) {
          stop("No metadata column `", group_by, "` to group cells by.")
        }
        if (!is.null(self$seed)) {
          restore_rng <- private$seed_rng(self$seed)
          on.exit(restore_rng(), add = TRUE)
        }

        counts <- LayerData(self$seurat_obj, assay = "SCT", layer = "counts")
        # Depth sets the size under the depth rule; with a fixed size it is
        # only reported, so it may be missing then.
        depth <- if (is.null(num_neighbors)) private$cell_depth(depth_col) else
          tryCatch(private$cell_depth(depth_col),
                   error = function(e) rep(NA_real_, ncol(self$seurat_obj)))
        clustering <- as.character(self$seurat_obj@meta.data[[group_by]])
        clust_table <- table(clustering)
        n_cells <- as.numeric(clust_table)
        names(n_cells) <- names(clust_table)
        mean_depth <- tapply(depth, clustering, mean)[names(clust_table)]
        cells_per_meta <- if (is.null(num_neighbors)) {
          if (any(mean_depth <= 0)) {
            stop("Group(s) with zero UMI depth: ",
                 paste(names(mean_depth)[mean_depth <= 0], collapse = ", "))
          }
          pmax(min_cells_per_metacell, ceiling(target_depth / mean_depth))
        } else {
          rep(num_neighbors + 1, length(clust_table))
        }
        names(cells_per_meta) <- names(clust_table)
        n_meta <- pmin(n_cells, sub_size)
        if (!is.null(max_overlap)) {
          n_meta <- pmin(n_meta, floor(max_overlap * n_cells / cells_per_meta))
        }
        # a metacell must leave cells out, or every metacell of the group is
        # the same sum of all its cells
        ok <- n_cells > size_thresh & cells_per_meta < n_cells
        if (!is.null(max_overlap)) ok <- ok & n_meta >= min_metacells
        keep <- names(clust_table)[ok]
        if (length(keep) == 0) {
          if (allow_empty) {
            message("  metacells: no ", group_by, " group is large enough; ",
                    "skipping these networks")
            return(list())
          }
          big <- names(which.max(n_cells))
          need <- if (is.null(max_overlap)) {
            max(size_thresh + 1, cells_per_meta[[big]])
          } else {
            max(size_thresh + 1,
                ceiling(min_metacells * cells_per_meta[[big]] / max_overlap))
          }
          fmt <- function(x) format(x, big.mark = ",", scientific = FALSE, trim = TRUE)
          stop("No ", group_by, " group is large enough for independent ",
               "metacells: with these settings (", fmt(cells_per_meta[[big]]),
               " cells per metacell in the largest group) a network needs >= ",
               fmt(need), " cells in one group (largest: ", fmt(max(n_cells)),
               "). For smaller datasets, score with precomputed regulons ",
               "(regulon_library; see README).")
        }
        skipped <- setdiff(names(clust_table), keep)
        if (length(skipped) > 0) {
          message("  metacells: skipping cluster(s) ",
                  paste(skipped, collapse = ", "),
                  " (too few cells for independent metacells)")
        }

        rows <- list()
        meta_mats <- lapply(keep, function(cl) {
          cells <- which(clustering == cl)
          mat <- counts[, cells, drop = FALSE]
          mat <- mat[Matrix::rowSums(mat) >= 1, , drop = FALSE]
          meta <- private$meta_cells(mat, cells_per_meta[[cl]] - 1,
                                     n_meta[[cl]], depth[cells])
          md <- attr(meta, "umi_depth")
          message(sprintf(paste("  metacells: %s %s, %d cells (mean %.0f UMIs)",
                                "-> %d metacells of %d cells (median %.0f UMIs)"),
                          group_by, cl, length(cells), mean_depth[[cl]],
                          ncol(meta), cells_per_meta[[cl]], stats::median(md)))
          rows[[cl]] <<- data.frame(
            group_by = group_by, group = cl, cells = length(cells),
            mean_cell_umis = unname(mean_depth[[cl]]),
            median_cell_umis = stats::median(depth[cells]),
            target_depth = if (is.null(num_neighbors)) target_depth else NA,
            min_cells_per_metacell = if (is.null(num_neighbors)) min_cells_per_metacell else NA,
            cells_per_metacell = unname(cells_per_meta[[cl]]),
            metacells = ncol(meta),
            mean_reuse = ncol(meta) * cells_per_meta[[cl]] / length(cells),
            mean_metacell_umis = mean(md),
            median_metacell_umis = stats::median(md))
          attr(meta, "umi_depth") <- NULL
          private$calculate_cpm(meta)
        })
        names(meta_mats) <- keep
        summ <- do.call(rbind, rows)
        rownames(summ) <- NULL
        self$summary <- rbind(self$summary, summ)

        dir.create(self$base_output_path, recursive = TRUE,
                   showWarnings = FALSE)
        saveRDS(meta_mats, file.path(self$base_output_path,
                                     paste0(out_name, "_matrices.rds")))
        utils::write.csv(summ, file.path(self$base_output_path,
                                         paste0(out_name, "_summary.csv")),
                         row.names = FALSE)
        return(meta_mats)
      }
    ,

    #' @description
    #' Metacells for the Default Network Groups
    #'
    #' Builds metacells for one network per broad lineage plus one network
    #' from all cells (the PISCES default). Each gene-expression cluster is
    #' assigned the lineage of its majority SingleR (Blueprint/ENCODE main)
    #' label (lineages: lymphoid, myeloid, progenitor, endothelial,
    #' epithelial, stromal, neural; unmapped labels: other). When one lineage
    #' holds at least 95% of cells (e.g. a cell line), its network would
    #' duplicate the all-cells network, so only the all-cells network is built.
    #'
    #' @param mode          "lineage_all" (default), "lineage", "all" or
    #'                      "clusters" (one network per expression cluster).
    #' @param label_col     Metadata column with SingleR labels.
    #' @param ...           Passed to generate_metacell_matrices().
    #'
    #' @return              Named list of metacell matrices ("all" and/or
    #'                      lineage names, or cluster names).
    generate_network_groups = function(mode = "lineage_all",
                                       label_col = "blueprint_labels", ...) {
      md <- self$seurat_obj@meta.data
      if (mode %in% c("lineage", "lineage_all") && !label_col %in% colnames(md)) {
        stop("No metadata column `", label_col, "` with SingleR labels.")
      }
      if (mode %in% c("lineage", "lineage_all")) {
        lin <- BLUEPRINT_LINEAGE[as.character(md[[label_col]])]
        lin[is.na(lin)] <- "other"
        maj <- tapply(lin, md$seurat_clusters,
                      function(x) names(which.max(table(x))))
        self$seurat_obj$lineage <- unname(maj[as.character(md$seurat_clusters)])
      }
      self$seurat_obj$all_cells <- "all"
      groupings <- switch(mode,
                          lineage_all = c("all_cells", "lineage"),
                          lineage = "lineage", all = "all_cells",
                          clusters = "seurat_clusters",
                          stop("Unknown network grouping: ", mode))
      # A lineage holding (nearly) every cell would rebuild the all-cells
      # network from the same metacells; keep only the all-cells network.
      if (mode == "lineage_all" &&
          max(table(self$seurat_obj$lineage)) >= 0.95 * ncol(self$seurat_obj)) {
        message("one lineage holds >= 95% of cells; building the all-cells ",
                "network only")
        groupings <- "all_cells"
      }
      # In small datasets every lineage can be too small for independent
      # metacells while all cells together are not: keep the all-cells network.
      mats <- do.call(c, lapply(groupings, function(g)
        self$generate_metacell_matrices(out_name = paste0("metacell_", g),
                                        group_by = g,
                                        allow_empty = g == "lineage" &&
                                          mode == "lineage_all", ...)))
      if (length(mats) == 0) stop("No network group is large enough.")
      mats
    }
  ),

  #############################################################################
  #                           PRIVATE METHODS                                 #
  #############################################################################
  private = list(
    # Seed the RNG and Return a Function That Undoes It
    #
    # Sets the seed and returns a function that restores the previous
    # `.Random.seed` (or removes it if there was none), so seeding the
    # metacell sampling has no side effect on the caller's later draws.
    #
    # @param seed The seed to set.
    #
    # @return     A function with no arguments that restores the RNG state.
    seed_rng = function(seed) {
      global <- globalenv()
      had_seed <- exists(".Random.seed", envir = global, inherits = FALSE)
      old_seed <- if (had_seed) get(".Random.seed", envir = global) else NULL
      set.seed(seed)
      function() {
        if (had_seed) {
          assign(".Random.seed", old_seed, envir = global)
        } else if (exists(".Random.seed", envir = global, inherits = FALSE)) {
          rm(".Random.seed", envir = global)
        }
      }
    },

    # UMI Depth of Every Cell
    #
    # @param depth_col Metadata column with UMI counts; if absent, the counts
    #                  layers of the RNA assay are summed.
    #
    # @return          Numeric vector, one value per cell.
    cell_depth = function(depth_col) {
      md <- self$seurat_obj@meta.data
      if (!is.null(depth_col) && depth_col %in% colnames(md)) {
        depth <- as.numeric(md[[depth_col]])
      } else if (!identical(depth_col, "nCount_RNA")) {
        stop("No metadata column `", depth_col, "` with UMI depth.")
      } else if ("RNA" %in% names(self$seurat_obj@assays)) {   # Assays() can be masked by SummarizedExperiment
        rna <- self$seurat_obj[["RNA"]]
        layers <- if (inherits(rna, "Assay5")) Layers(rna, search = "counts") else "counts"
        depth <- setNames(numeric(ncol(self$seurat_obj)), colnames(self$seurat_obj))
        for (l in layers) {
          x <- LayerData(rna, layer = l)
          depth[colnames(x)] <- depth[colnames(x)] + Matrix::colSums(x)
        }
      } else {
        stop("Cannot determine UMI depth: no `", depth_col, "` metadata ",
             "column and no RNA assay. Set `num_neighbors` for a fixed ",
             "metacell size.")
      }
      if (length(depth) != ncol(self$seurat_obj) || any(!is.finite(depth)) ||
            any(depth < 0)) {
        stop("UMI depth must be a finite, non-negative number for every cell.")
      }
      unname(depth)
    },

    # Build Metacells Around Random Seed Cells
    #
    # @param mat           Sparse counts, genes x cells, for one group.
    # @param num_neighbors Neighbours summed with each seed (0: the seed only).
    # @param sub_size      Number of seeds.
    # @param depth         UMIs of each cell of `mat` (for reporting).
    #
    # @return              Dense matrix of summed counts, genes x seeds, with
    #                      attribute "umi_depth": the UMIs of each metacell's
    #                      cells, summed.
    meta_cells = function(mat, num_neighbors, sub_size,
                          depth = rep(NA_real_, ncol(mat))) {
      n <- ncol(mat)
      if (num_neighbors >= n) {
        stop("num_neighbors (", num_neighbors, ") must be less than the ",
             "number of cells in the cluster (", n, ").")
      }
      seeds <- if (sub_size < n) sort(sample.int(n, sub_size)) else seq_len(n)
      if (num_neighbors == 0) {
        members <- as.list(seeds)
      } else {
        r <- private$pearson_to_seeds(mat, seeds)
        members <- lapply(seq_along(seeds), function(i) {
          ri <- r[i, ]
          ri[seeds[i]] <- -Inf
          c(seeds[i], order(ri, decreasing = TRUE)[seq_len(num_neighbors)])
        })
      }
      meta <- vapply(members, function(m)
        Matrix::rowSums(mat[, m, drop = FALSE]), numeric(nrow(mat)))
      meta <- matrix(meta, nrow = nrow(mat),
                     dimnames = list(rownames(mat), colnames(mat)[seeds]))
      attr(meta, "umi_depth") <- vapply(members, function(m) sum(depth[m]),
                                        numeric(1))
      return(meta)
    },

    # Pearson Correlation of Seed Cells to All Cells
    #
    # Computes cor(mat[, seeds], mat) across genes without densifying `mat`.
    #
    # @return Matrix, length(seeds) x ncol(mat).
    pearson_to_seeds = function(mat, seeds) {
      g <- nrow(mat)
      mu <- Matrix::colSums(mat) / g
      ss <- Matrix::colSums(mat^2)
      sdv <- sqrt(pmax((ss - g * mu^2) / (g - 1), 0))
      sdv[sdv == 0] <- Inf
      cross <- as.matrix(Matrix::crossprod(mat[, seeds, drop = FALSE], mat))
      num <- cross - g * outer(mu[seeds], mu)
      num / ((g - 1) * outer(sdv[seeds], sdv))
    },

    # Perform Counts Per Million (CPM) Normalization
    #
    # @param dat_mat Counts, genes x samples.
    #
    # @return        CPM-normalised matrix.
    calculate_cpm = function(dat_mat) {
      t(t(dat_mat) / colSums(dat_mat) * 1e6)
    }
  )
)
