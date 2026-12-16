#' Clusterer Class for Clustering Seurat Objects
#'
#' @description
#' This R6 class provides methods to perform clustering on Seurat objects,
#' identify the best clustering resolution using silhouette scores, set the
#' best clusters, and find top marker genes for each cluster.
#'
#' @field seurat_obj A Seurat object containing the integrated single-cell
#'        data.
#' @field resolutions A vector of clustering resolutions to evaluate.
#' @field dims A vector of PCA dimensions to use for clustering.
#' @field verbose A logical value indicating whether to print verbose output.
#' @field seed RNG seed set before the resolution sweep, before the
#'        silhouette subsampling and for `FindAllMarkers()` (default 1234).
#' @field utils A [Utils] object, created when the class is defined and
#'        shared by all Clusterer objects. Not used by the class itself (the
#'        silhouette distances are computed by [silhouette_scores()]); kept
#'        for compatibility.
#' @include utils.R
#' @examples
#' \dontrun{
#' # `integrated` is the object returned by Integrator$integrate_data().
#' clusterer <- Clusterer$new(integrated)
#' clusterer$run_clustering()
#' silhouette <- clusterer$calc_silhouette_scores()
#' integrated <- clusterer$set_best_clusters(silhouette$best_resolution)
#' top_genes <- clusterer$find_top_genes(assay_name = "SCT")
#' }
#' @export
Clusterer <- R6Class( # nolint
  "Clusterer",
  public = list(
    seurat_obj = NULL,
    verbose = NULL,
    resolutions = NULL,
    dims = NULL,
    seed = 1234,
    utils = Utils$new(),

    #' @description
    #' Initialize the Clusterer
    #'
    #' @param seurat_obj  A Seurat object containing the integrated single-cell
    #'                    data.
    #' @param verbose     A logical value indicating whether to print verbose
    #'                    output (default: FALSE).
    #' @param resolutions A vector of clustering resolutions to evaluate
    #'                    (default: seq(0.1, 1, by = 0.1)).
    #' @param dims        A vector of PCA dimensions to use for clustering
    #'                    (default: 1:50).
    #' @param seed        RNG seed, set before the resolution sweep and before
    #'                    the silhouette subsampling.
    #'
    #'                    WITHOUT THIS THE CLUSTER COUNT IS NOT REPRODUCIBLE.
    #'                    calc_silhouette_scores draws 100 subsamples of 1,000
    #'                    cells PER RESOLUTION to score each one, via an
    #'                    unseeded sample(). best_resolution is then the argmax
    #'                    over those noisy estimates, so two runs of identical
    #'                    code on identical input could select different
    #'                    resolutions and therefore report a different number of
    #'                    clusters. Defaults to 1234.
    initialize = function(seurat_obj, verbose = FALSE,
                          resolutions = seq(0.1, 1, by = 0.1), dims = 1:50,
                          seed = 1234) {
      self$seurat_obj <- seurat_obj
      self$verbose <- verbose
      self$resolutions <- resolutions
      self$dims <- dims
      self$seed <- seed
    },

    #' @description
    #' Run Clustering
    #'
    #' This method performs PCA, UMAP, neighbor finding, and clustering on the
    #' Seurat object. The sign of each principal component is fixed with
    #' [orient_pca()], so that the silhouette scores do not depend on the
    #' arbitrary signs the PCA returns.
    #'
    #' @return The Seurat object with clustering results.
    run_clustering = function() {
      set.seed(self$seed)
      features <- VariableFeatures(object = self$seurat_obj)
      # irlba needs fewer components than cells and features
      npcs <- min(50, ncol(self$seurat_obj) - 1, length(features) - 1)
      self$seurat_obj <-
        RunPCA(self$seurat_obj, features = features, npcs = npcs,
               verbose = self$verbose)
      # Fix the PCs' arbitrary signs, on which the silhouette distance
      # depends (see orient_pca()).
      self$seurat_obj <- orient_pca(self$seurat_obj, "pca")
      # PCA can return fewer components than requested; use only the
      # components that exist.
      self$dims <- self$dims[self$dims <= ncol(Embeddings(self$seurat_obj, "pca"))]
      self$seurat_obj <-
        RunUMAP(self$seurat_obj, dims = self$dims, verbose = self$verbose)
      self$seurat_obj <-
        FindNeighbors(self$seurat_obj, dims = self$dims,
                      verbose = self$verbose)
      self$seurat_obj <-
        FindClusters(self$seurat_obj, resolution = self$resolutions,
                     verbose = self$verbose, algorithm = 1)
      return(self$seurat_obj)
    },

    #' @description
    #' Find the Best Clustering Resolution Using Silhouette Scores
    #'
    #' This function identifies the best clustering resolution for a Seurat
    #' object by calculating silhouette scores for various resolutions and
    #' selecting the one with the highest mean silhouette score. It sets the
    #' seed, then scores the `<DefaultAssay>_snn_res.*` clusterings with
    #' [silhouette_scores()] on the PCs in `dims`.
    #'
    #' @return A list containing:
    #'  - best_resolution: The resolution with the highest mean silhouette
    #'                     score (the highest such resolution if tied).
    #'                     Resolutions whose mean score is undefined (NA,
    #'                     e.g. every drawn cell in its own cluster) are
    #'                     ignored with a warning; if all are, this is an
    #'                     error.
    #'  - mean_scores:     The mean silhouette score of each resolution, in
    #'                     the order of `resolutions`.
    #'  - sd_scores:       The standard deviation of the silhouette score of
    #'                     each resolution, in the same order.
    calc_silhouette_scores = function() {
      set.seed(self$seed)
      # FindClusters names its columns "<DefaultAssay>_snn_res.<r>", so this
      # prefix MUST follow the assay. Hardcoding "integrated_snn_res." is right
      # in Step 4 and silently wrong in Step 7, where DefaultAssay is "VIPER":
      # FindClusters writes VIPER_snn_res.*, while this read the STALE Step-4
      # columns. The VIPER step therefore silently returned the GENE-EXPRESSION
      # clustering as its result (same number and sizes of clusters as Step 4),
      # and scored silhouettes for gene clusters against VIPER PCA coordinates.
      assay_prefix <- paste0(DefaultAssay(self$seurat_obj), "_snn_res.")
      clustering_results <-
        self$seurat_obj@meta.data[, grepl(assay_prefix,
                                          colnames(self$seurat_obj@meta.data),
                                          fixed = TRUE), drop = FALSE]
      if (ncol(clustering_results) == 0L)
        stop("No clustering columns found matching '", assay_prefix, "'")
      embeddings <- Embeddings(self$seurat_obj, reduction = "pca")[, self$dims, drop = FALSE]
      # The seed was set above; silhouette_scores() draws from that stream.
      sil <- silhouette_scores(embeddings, clustering_results)
      mean_scores <- unname(sil$means)
      sd_scores <- unname(sil$sd)

      defined <- !is.na(mean_scores)
      if (!any(defined)) {
        stop("No resolution has a defined mean silhouette score (in every draw, ",
             "each cell was in its own cluster or the distances were undefined).",
             call. = FALSE)
      }
      if (!all(defined)) {
        warning("No defined mean silhouette score at resolution(s) ",
                paste(self$resolutions[!defined], collapse = ", "),
                "; they are not considered.", call. = FALSE)
      }
      best <- which(defined & mean_scores == max(mean_scores[defined]))
      best_resolution <- tail(self$resolutions[best], n = 1)

      return(list(best_resolution = best_resolution, mean_scores = mean_scores,
                  sd_scores = sd_scores))
    },

    #' @description
    #' Set Clusters Based on the Best Resolution
    #'
    #' This function assigns clusters to a Seurat object based on the best
    #' clustering resolution and sets the active identity class to these
    #' clusters.
    #'
    #' @param best_resolution The best clustering resolution identified.
    #'
    #' @return                The Seurat object with clusters set based on the
    #'                        best resolution.
    set_best_clusters = function(best_resolution) {
      cluster_column_name <-
        paste0(DefaultAssay(self$seurat_obj), "_snn_res.", best_resolution)
      if (!cluster_column_name %in% colnames(self$seurat_obj@meta.data)) {
        stop("No column '", cluster_column_name, "' in meta.data. Available: ",
             paste(grep("_snn_res[.]", colnames(self$seurat_obj@meta.data),
                        value = TRUE), collapse = ", "))
      }
      self$seurat_obj$seurat_clusters <-
        self$seurat_obj@meta.data[, cluster_column_name]
      Idents(self$seurat_obj) <- "seurat_clusters"
      return(self$seurat_obj)
    },

    #' @description
    #' Find Top Master Regulators per Cluster (VIPER / NES data)
    #'
    #' The NES counterpart of find_top_genes. It uses Seurat's FindAllMarkers
    #' with the overrides below rather than this class's homemade
    #' difference-of-means.
    #'
    #' Three parameters are load-bearing and none of them are Seurat defaults:
    #'   mean.fxn = rowMeans  Seurat's default applies expm1(), which assumes
    #'                        log1p-transformed expression. NES is negative for
    #'                        roughly half of all entries, so expm1 on it is
    #'                        meaningless. Overriding to a plain mean gives the
    #'                        difference in mean NES.
    #'   fc.name  = avg_diff  because the quantity is a difference in NES, not a
    #'                        log fold change. Naming it avg_log2FC invites it to
    #'                        be read and thresholded as one.
    #'   min.pct = 0,         "percent expressed" and a fold-change floor are
    #'   logfc.threshold = 0  expression concepts. A regulator is not "expressed"
    #'                        in a cell; it has an activity. Any nonzero cut here
    #'                        silently drops regulators that differ modestly but
    #'                        consistently.
    #'
    #' @param n_top_genes         Regulators to keep per cluster. Defaults to 5.
    #' @param max_cells_per_ident Cells sampled per cluster for the test.
    #'                            Defaults to 500.
    #' @param assay_name          Defaults to DefaultAssay.
    #' @param regulator_classes   Optional named list of gene vectors (e.g. tfs,
    #'                            cotfs, sig, surface). If given, regulators are
    #'                            ranked within each class (a gene in several
    #'                            lists counts for the first) and `top` keeps
    #'                            n_top_genes per cluster and class. Ranking
    #'                            within classes keeps the large signalling
    #'                            and surface lists from outnumbering TFs
    #'                            among the top-ranked regulators.
    #'
    #' @return A list with `top` (n_top_genes per cluster, or per cluster and
    #'         class, ordered by cluster and class; each regulator at most
    #'         once per cluster) and `all` (the full marker table, worth
    #'         writing to disk).
    find_top_regulators = function(n_top_genes = 5, max_cells_per_ident = 500,
                                   assay_name = NULL,
                                   regulator_classes = NULL) {
      if (is.null(assay_name)) assay_name <- DefaultAssay(self$seurat_obj)
      markers <- FindAllMarkers(self$seurat_obj,
                                assay = assay_name,
                                slot = "data",
                                only.pos = TRUE,
                                min.pct = 0,
                                logfc.threshold = 0,
                                test.use = "t",
                                max.cells.per.ident = max_cells_per_ident,
                                random.seed = self$seed,
                                mean.fxn = function(x) rowMeans(x),
                                fc.name = "avg_diff",
                                verbose = self$verbose)
      if (nrow(markers) == 0 || !"cluster" %in% colnames(markers)) {
        stop("FindAllMarkers returned no markers - with ",
             nlevels(Idents(self$seurat_obj)),
             " ident(s) there is nothing to contrast.")
      }
      group_vars <- "cluster"
      if (!is.null(regulator_classes)) {
        cls <- rep(NA_character_, nrow(markers))
        for (k in rev(names(regulator_classes))) {
          cls[markers$gene %in% regulator_classes[[k]]] <- k
        }
        # classes in the order given (e.g. TFs first), then the rest
        markers$class <- factor(ifelse(is.na(cls), "other", cls),
                                levels = c(names(regulator_classes), "other"))
        group_vars <- c("cluster", "class")
      }
      top <- markers %>%
        dplyr::group_by(dplyr::across(dplyr::all_of(group_vars))) %>%
        dplyr::slice_max(avg_diff, n = n_top_genes, with_ties = FALSE) %>%
        dplyr::ungroup() %>%
        dplyr::arrange(dplyr::across(dplyr::all_of(group_vars)), dplyr::desc(avg_diff)) %>%
        dplyr::distinct(cluster, gene, .keep_all = TRUE)
      message(sprintf("  markers: %d regulators over %d cluster(s); keeping %d",
                      nrow(markers), nlevels(factor(markers$cluster)),
                      nrow(top)))
      return(list(top = top, all = markers))
    },

    #' @description
    #' Find top genes for each cluster
    #'
    #' This function identifies the top marker genes for each cluster in the
    #' integrated Seurat object. It uses the scaled gene expression data to
    #' perform differential expression analysis between each cluster and all
    #' other cells, and selects the top genes based on the specified log fold
    #' change threshold.
    #'
    #' @param assay_name      The name of the assay to use for finding markers.
    #'                        Defaults to DefaultAssay, which after integration
    #'                        is "integrated" - pass "SCT" explicitly for gene
    #'                        expression markers.
    #' @param n_top_genes     The number of top genes to find for each cluster.
    #' @param logfc_threshold The log fold change threshold for marker genes.
    #'
    #' @return                A data frame containing the top marker genes for
    #'                        each cluster. The data frame includes the
    #'                        following columns:
    #'                        - `gene`:       The gene name.
    #'                        - `cluster`:    The cluster for which the gene is
    #'                                        a marker.
    #'                        - `avg_log2FC`: The average log2 fold change of
    #'                                        the gene in the cluster compared
    #'                                        to all other cells.
    find_top_genes = function(assay_name = NULL, n_top_genes = 5,
                              logfc_threshold = 0.25) {
      if (is.null(assay_name)) assay_name <- DefaultAssay(self$seurat_obj)
      scale_data <-
        GetAssayData(self$seurat_obj, assay = assay_name, layer = "scale.data")
      clusters <- Idents(self$seurat_obj)

      all_markers <- lapply(unique(clusters), function(cluster) {
        private$find_cluster_markers(scale_data, clusters, cluster,
                                     logfc_threshold, n_top_genes)
      })

      all_markers_df <- bind_rows(all_markers)

      return(all_markers_df)
    }
  ),

  #############################################################################
  #                           PRIVATE METHODS                                 #
  #############################################################################
  private = list(
    # Find Cluster Markers
    #
    # This function identifies the top marker genes for a given cluster using
    # the log fold change (logFC) values calculated from the scaled gene
    # expression data.
    #
    # @param scale_data      A matrix of scaled gene expression data, where
    #                        rows are genes and columns are cells.
    # @param clusters        A factor or vector of cluster identities for each
    #                        cell.
    # @param cluster         The cluster identity for which to find marker
    #                        genes.
    # @param logfc_threshold The log fold change threshold for selecting
    #                        marker genes.
    # @param n_top_genes     The number of top marker genes to select for the
    #                        cluster.
    #
    # @return                A data frame containing the top marker genes for
    #                        the specified cluster.
    find_cluster_markers = function(scale_data, clusters, cluster,
                                    logfc_threshold, n_top_genes) {
      cluster_cells <- clusters == cluster
      other_cells <- clusters != cluster
      logfc <- private$calculate_logfc(scale_data, cluster_cells, other_cells)

      markers <- data.frame(
        gene = rownames(scale_data),
        cluster = cluster,
        avg_log2FC = logfc,
        stringsAsFactors = FALSE
      )

      markers <- markers %>% filter(avg_log2FC > logfc_threshold)

      top_markers <- markers %>% top_n(n = n_top_genes, wt = avg_log2FC)

      return(top_markers)
    },

    # Calculate Log Fold Change
    #
    # This function calculates the average expression and log fold change
    # (logFC) for each gene between cells in a given cluster and all other
    # cells.
    #
    # @param scale_data    A matrix of scaled gene expression data, where rows
    #                      are genes and columns are cells.
    # @param cluster_cells A logical vector indicating which cells belong to
    #                      the current cluster.
    # @param other_cells   A logical vector indicating which cells belong to
    #                      all other clusters.
    #
    # @return              A numeric vector of log fold changes for each gene.
    calculate_logfc = function(scale_data, cluster_cells, other_cells) {
      avg_exp_cluster <- rowMeans(scale_data[, cluster_cells, drop = FALSE])
      avg_exp_other <- rowMeans(scale_data[, other_cells, drop = FALSE])
      logfc <- avg_exp_cluster - avg_exp_other
      return(logfc)
    }
  )
)
