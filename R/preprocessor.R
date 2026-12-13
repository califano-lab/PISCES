#' Preprocessor Class for Preprocessing Seurat Objects
#'
#' @description
#' This class provides methods to preprocess a list of Seurat objects by
#' calculating mitochondrial gene percentages, filtering cells, normalizing
#' data using SCTransform, and annotating cells using SingleR.
#'
#' @field seurat_list A list of Seurat objects to be preprocessed.
#' @field mt_threshold Threshold for mitochondrial gene percentage.
#' @field min_rna Minimum RNA count for cells to be retained.
#' @field max_rna Maximum RNA count for cells to be retained.
#' @field verbose Boolean indicating whether to print detailed messages.
#' @field do_filter Whether the cell filter is applied (see `$new()`).
#' @field conserve_memory Passed to SCTransform as `conserve.memory`
#'        (see `$new()`).
#' @field variable_features_n Passed to SCTransform as
#'        `variable.features.n` (see `$new()`).
#' @field sct_min_cells Passed to SCTransform as `min_cells` (see `$new()`).
#' @field blueprint_encode Reference data for SingleR annotation.
#' @field min_sample_cells Samples with at most this many cells after
#'                    filtering are pooled into one sample before
#'                    normalization (default 100, Seurat's IntegrateData
#'                    k.weight; smaller samples make PCA or anchor weighting
#'                    fail). If the pool is itself this small, it joins the
#'                    smallest remaining sample. Set to 0 to disable.
#' @examples
#' \dontrun{
#' # `samples` is the list returned by Loader$load_data(). $new() downloads the
#' # Blueprint/ENCODE reference (celldex) on first use; SCTransform and SingleR
#' # take minutes on real data.
#' preprocessor <- Preprocessor$new(samples)
#' samples <- preprocessor$preprocess_data()
#' }
#' @export
Preprocessor <- R6Class( # nolint
  "Preprocessor",
  public = list(
    seurat_list = NULL,
    mt_threshold = 25,
    min_rna = 1000,
    max_rna = 15000,
    verbose = FALSE,
    do_filter = TRUE,
    conserve_memory = FALSE,
    variable_features_n = 16000,
    sct_min_cells = 0,
    min_sample_cells = 100,
    blueprint_encode = NULL,

    #' @description
    #' Initialize the Preprocessor Object
    #'
    #' @param seurat_list  A list of Seurat objects to be preprocessed.
    #' @param mt_threshold Threshold for mitochondrial gene percentage.
    #'                     Defaults to 25.
    #' @param min_rna      Minimum RNA count for cells to be retained.
    #'                     Defaults to 1000.
    #' @param max_rna      Maximum RNA count for cells to be retained.
    #'                     Defaults to 15000.
    #' @param verbose      Boolean indicating whether to print detailed
    #'                     messages. Defaults to FALSE.
    #' @param do_filter    Whether to apply the cell filter. Set FALSE when the
    #'                     input has already been QC'd upstream.
    #'
    #'                     ONLY the filter is skipped. percent.mt is still
    #'                     computed - SCTransform regresses it out, so it is
    #'                     required either way - and SCTransform and SingleR
    #'                     still run, since the integration needs the SCT
    #'                     assay. Deleting this class is therefore not an
    #'                     option; the filter is the only redundant part.
    #'
    #'                     Filtering twice is harmless when the thresholds
    #'                     match and destructive when they do not. Sequencing
    #'                     depth is a property of each dataset, so a fixed UMI
    #'                     floor (such as the default min_rna = 1000) tuned for
    #'                     one dataset can drop a large share of cells - or
    #'                     whole low-depth samples - in another. If the input
    #'                     was QC'd upstream, either set do_filter = FALSE or
    #'                     set min_rna etc. to match that QC. Defaults to TRUE,
    #'                     so behaviour is unchanged for un-QC'd input.
    #' @param conserve_memory Passed to SCTransform. MUST BE FALSE for this
    #'                     pipeline. Seurat sets return.only.var.genes = TRUE
    #'                     whenever conserve.memory = TRUE, so each object's SCT
    #'                     scale.data keeps only its own ~3,000 variable genes -
    #'                     the explicit return.only.var.genes = FALSE above is
    #'                     silently overridden. PrepSCTIntegration can then only
    #'                     use features present in EVERY object's SCT model, and
    #'                     the intersection of many per-object variable-gene
    #'                     sets can collapse to a few hundred genes. VIPER then
    #'                     gets a signature covering only a small fraction of
    #'                     regulon targets and returns nothing usable.
    #'
    #'                     With it FALSE, residuals are computed for all genes,
    #'                     so the integrated assay spans the full space. Costs
    #'                     roughly n_genes x n_cells x 8 bytes across the list
    #'                     (e.g. 20,000 genes x 50,000 cells: about 8 GB).
    #'                     Set TRUE only if that does not fit, and then expect
    #'                     to lose most of the regulon.
    #' @param variable_features_n Passed to SCTransform. Seurat's default of
    #'                     3000 flags only the top 3,000 genes as variable, and
    #'                     SelectIntegrationFeatures draws its anchor candidates
    #'                     from exactly that per-object set - so the pool the
    #'                     anchors come from, and the shared space they must
    #'                     agree on, is capped there. 16000 makes effectively
    #'                     the whole gene space a candidate.
    #'
    #'                     This does NOT change what lands in scale.data -
    #'                     return.only.var.genes = FALSE with
    #'                     conserve_memory = FALSE already keeps residuals for
    #'                     every gene. It changes which genes are eligible to
    #'                     become anchors. Defaults to 16000.
    #' @param sct_min_cells Passed to SCTransform as min_cells. Seurat's default
    #'                     of 5 drops genes seen in fewer than 5 cells WITHIN
    #'                     each object, so the shared gene space available to
    #'                     PrepSCTIntegration is the INTERSECTION of the
    #'                     separately-filtered per-object sets. With many small
    #'                     objects that intersection shrinks sharply as
    #'                     min_cells rises, and a small gene space leaves VIPER
    #'                     with too few regulon targets for usable output. Gene
    #'                     filtering belongs upstream, where it applies to all
    #'                     samples at once, not per object. Defaults to 0.
    #'
    #'                     Consequence to expect: with many small objects,
    #'                     many genes (often most) have zero counts in at least
    #'                     one of them. Those
    #'                     have no variance to fit, so SCTransform will warn and
    #'                     may return NaN residuals for them in that object.
    #'                     They will not be chosen as anchors, so the effective
    #'                     anchor pool is smaller than the full gene axis.
    #' @param min_sample_cells Samples with at most this many cells after
    #'                     filtering are pooled into one sample before
    #'                     normalization (see the field of the same name).
    #'                     Defaults to 100; 0 disables pooling.
    initialize = function(seurat_list, mt_threshold = 25,
                          min_rna = 1000, max_rna = 15000,
                          verbose = FALSE, do_filter = TRUE,
                          conserve_memory = FALSE,
                          variable_features_n = 16000,
                          sct_min_cells = 0,
                          min_sample_cells = 100) {
      self$seurat_list <- seurat_list
      self$mt_threshold <- mt_threshold
      self$min_rna <- min_rna
      self$max_rna <- max_rna
      self$verbose <- verbose
      self$do_filter <- do_filter
      self$conserve_memory <- conserve_memory
      self$variable_features_n <- variable_features_n
      self$sct_min_cells <- sct_min_cells
      self$min_sample_cells <- min_sample_cells
      self$blueprint_encode <- celldex::BlueprintEncodeData()
    },

    #' @description
    #' Preprocess Data
    #'
    #' This function preprocesses a list of Seurat objects by calculating
    #' the percentage of mitochondrial genes, filtering cells, normalizing
    #' data using SCTransform, and annotating cells using SingleR.
    #'
    #' @return A list of preprocessed Seurat objects.
    preprocess_data = function() {
      filtered <- lapply(self$seurat_list, function(seurat_object) {
        patient_id <- unique(seurat_object$id)
        message("Preprocessing Seurat object for patient: ", patient_id)
        tryCatch(private$filter_seurat(seurat_object), error = function(e) {
          # subset() stops when no cell passes the filters: drop the sample
          if (grepl("No cells found", conditionMessage(e), fixed = TRUE)) {
            message("  no cell of patient ", patient_id, " passes filtering; dropping it")
            return(NULL)
          }
          stop("Filtering failed for patient ", patient_id, ": ", conditionMessage(e),
               call. = FALSE)
        })
      })
      filtered <- Filter(Negate(is.null), filtered)
      if (length(filtered) == 0) stop("No cell of any sample passes filtering.")
      filtered <- private$pool_small_samples(filtered)
      seurat_list <- lapply(filtered, function(seurat_object) {
        patient_id <- unique(seurat_object$id)
        tryCatch({
          seurat_object <- private$normalize_and_annotate(seurat_object)
          message("Completed preprocessing Seurat object for patient: ",
                  patient_id)
          return(seurat_object)
        }, error = function(e) {
          stop("Error preprocessing Seurat object for patient: ",
               patient_id, ": ", e$message)
        })
      })

      message("Finished preprocessing Seurat object(s).")
      return(seurat_list)
    }
  ),

  #############################################################################
  #                           PRIVATE METHODS                                 #
  #############################################################################
  private = list(
    # Preprocess Seurat Object
    #
    # This function preprocesses a Seurat object by calculating the percentage
    # of mitochondrial genes, filtering cells, normalizing data using
    # SCTransform, and annotating cells using SingleR.
    #
    # @param seurat_object    A Seurat object to be preprocessed.
    # @param verbose          Boolean indicating whether to print detailed
    #                         messages.
    # @param blueprint_encode Reference data for SingleR annotation.
    #
    # @return                 A preprocessed Seurat object.
    preprocess_seurat = function(seurat_object) {
      private$normalize_and_annotate(private$filter_seurat(seurat_object))
    },

    # Mitochondrial percentage and cell filter (first half of preprocessing)
    filter_seurat = function(seurat_object) {
      seurat_object <- private$calculate_percent_mt(seurat_object)
      if (self$do_filter) {
        n_before <- ncol(seurat_object)
        seurat_object <- private$filter_cells(seurat_object)
        message(sprintf("  filter: %d -> %d cells (%d removed)",
                        n_before, ncol(seurat_object),
                        n_before - ncol(seurat_object)))
      } else {
        message("  filter: skipped (do_filter = FALSE); input already QC'd")
      }
      return(seurat_object)
    },

    # SCTransform and SingleR (second half of preprocessing)
    normalize_and_annotate = function(seurat_object) {
      seurat_object <- private$normalize_data(seurat_object)
      seurat_object <- private$annotate_cells_with_singler(seurat_object)
      return(seurat_object)
    },

    # Pool Samples Too Small to Normalize and Integrate Separately
    #
    # Samples with at most `min_sample_cells` cells are merged into one
    # sample ("pooled_small_samples"; the original sample is kept in
    # `orig_sample`); if that pool is itself too small and other samples
    # remain, it joins the smallest of them. Empty samples are dropped.
    #
    # @param objs A list of filtered Seurat objects, one per sample.
    # @return     A list of Seurat objects.
    pool_small_samples = function(objs) {
      n <- vapply(objs, ncol, numeric(1))
      if (any(n == 0)) {
        message("  dropping ", sum(n == 0), " empty sample(s) after filtering")
        objs <- objs[n > 0]
        n <- n[n > 0]
      }
      for (i in seq_along(objs)) objs[[i]]$orig_sample <- objs[[i]]$id
      small <- n <= self$min_sample_cells
      if (length(objs) < 2 || !any(small)) return(objs)
      join <- function(lst) {
        m <- if (length(lst) == 1) lst[[1]] else merge(lst[[1]], lst[-1])
        if (inherits(m[["RNA"]], "Assay5")) m <- JoinLayers(m)
        m
      }
      pooled <- join(objs[small])
      pooled$id <- "pooled_small_samples"
      rest <- objs[!small]
      message(sprintf("  pooled %d sample(s) with <= %d cells (%d cells) into one sample",
                      sum(small), self$min_sample_cells, ncol(pooled)))
      if (ncol(pooled) <= self$min_sample_cells && length(rest) > 0) {
        j <- which.min(vapply(rest, ncol, numeric(1)))
        keep_id <- unique(rest[[j]]$id)
        rest[[j]] <- join(list(rest[[j]], pooled))
        rest[[j]]$id <- keep_id
        message("  pool still small: joined sample ", keep_id)
        return(rest)
      }
      c(rest, list(pooled))
    },

    # Calculate Percentage of Mitochondrial Genes
    #
    # This function calculates the percentage of mitochondrial genes for each
    # cell in a Seurat object.
    #
    # @param seurat_object A Seurat object.
    #
    # @return              A Seurat object with added mitochondrial gene
    #                      percentage metadata.
    calculate_percent_mt = function(seurat_object) {
      mitochondrial_genes <-
        grep("^MT-", rownames(seurat_object), value = TRUE)
      seurat_object[["percent.mt"]] <-
        PercentageFeatureSet(seurat_object, features = mitochondrial_genes)
      return(seurat_object)
    },

    # Filter Cells Based on Mitochondrial Content and RNA Count
    #
    # This function filters cells in a Seurat object based on mitochondrial
    # content and RNA count thresholds.
    #
    # @param seurat_object A Seurat object.
    # @param mt_threshold  Threshold for mitochondrial gene percentage.
    # @param min_rna       Minimum RNA count for cells to be retained.
    # @param max_rna       Maximum RNA count for cells to be retained.
    #
    # @return              A filtered Seurat object.
    filter_cells = function(seurat_object) {
      seurat_object <-
        subset(seurat_object,
               subset = percent.mt < self$mt_threshold &
                 nCount_RNA > self$min_rna & nCount_RNA < self$max_rna)
      return(seurat_object)
    },

    # Normalize and Stabilize Variance Using SCTransform
    #
    # This function normalizes and stabilizes variance in a Seurat object
    # using the SCTransform method.
    #
    # @param seurat_object A Seurat object.
    # @param verbose       Boolean indicating whether to print detailed
    #                      messages.
    #
    # @return              A normalized Seurat object.
    # @note                Consider adding `residual_type = "pearson"` to
    #                      SCTransform if corrected UMI counts are needed.
    normalize_data = function(seurat_object) {
      seurat_object <-
        SCTransform(seurat_object,
                    vars.to.regress = c("nCount_RNA", "percent.mt"),
                    return.only.var.genes = FALSE, verbose = self$verbose,
                    conserve.memory = self$conserve_memory,
                    variable.features.n = self$variable_features_n,
                    min_cells = self$sct_min_cells)
      return(seurat_object)
    },

    # Annotate Cells Using SingleR
    #
    # This function annotates cells in a Seurat object using SingleR and adds
    # the Blueprint/ENCODE main labels (`blueprint_labels`) and SingleR's
    # pruned labels (`blueprint_pruned_labels`: NA where the assignment is
    # low-confidence) to the Seurat object.
    #
    # @param seurat_object    A Seurat object.
    # @param blueprint_encode Reference data for SingleR annotation.
    #
    # @return                 A Seurat object with the added labels.
    annotate_cells_with_singler = function(seurat_object) {
      singler_results <- SingleR(test = seurat_object[["SCT"]]@counts,
                                 ref = self$blueprint_encode,
                                 labels = self$blueprint_encode$label.main)
      seurat_object$blueprint_labels <- singler_results$labels
      seurat_object$blueprint_pruned_labels <- singler_results$pruned.labels
      return(seurat_object)
    }
  )
)
