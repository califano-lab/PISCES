#' Integrator Class for Integrating Seurat Objects
#'
#' @description
#' This class provides methods to integrate a list of Seurat objects using
#' either the Seurat or fastMNN method.
#'
#' @field seurat_list A list of Seurat objects to be integrated.
#' @field nfeatures Number of features to select for integration.
#' @field reference Index of the reference dataset for integration.
#' @field integration_type Type of integration method ("seurat" or "fastMNN").
#' @field verbose Boolean indicating whether to print detailed messages.
#' @examples
#' \dontrun{
#' # `samples` is the list returned by Preprocessor$preprocess_data().
#' integrator <- Integrator$new(samples)
#' integrated <- integrator$integrate_data()
#' }
#' @export
Integrator <- R6Class( # nolint
  "Integrator",
  public = list(
    seurat_list = NULL,
    nfeatures = 4000,
    reference = 1,
    integration_type = "seurat",
    verbose = FALSE,

    #' @description
    #' Initialize the Integrator Object
    #'
    #' @param seurat_list      A list of Seurat objects to be integrated.
    #' @param nfeatures        Number of features to select for integration.
    #'                         Defaults to 4000.
    #' @param reference        Index of the reference dataset for integration.
    #'                         Defaults to 1.
    #' @param integration_type Type of integration method ("seurat" or
    #'                         "fastMNN"). Defaults to "seurat".
    #' @param verbose          Boolean indicating whether to print detailed
    #'                         messages. Defaults to FALSE.
    initialize = function(seurat_list, nfeatures = 4000, reference = 1,
                          integration_type = "seurat",
                          verbose = FALSE) {
      self$seurat_list <- seurat_list
      self$nfeatures <- nfeatures
      self$reference <- reference
      self$integration_type <- integration_type
      self$verbose <- verbose
    },

    #' @description
    #' Integrate Data
    #'
    #' This function integrates a list of Seurat objects using the specified
    #' integration method ("seurat" or "fastMNN").
    #'
    #' @return An integrated Seurat object.
    integrate_data = function() {
      if (length(self$seurat_list) == 1) {
        return(private$single_sample(self$seurat_list[[1]]))
      }
      if (self$integration_type == "seurat") {
        return(private$integrate_data_seurat(self$seurat_list,
                                             self$verbose))
      } else if (self$integration_type == "fastMNN") {
        return(private$integrate_data_fastmnn(self$seurat_list))
      } else {
        stop(paste0("Unsupported integration type.",
                    " Choose either 'seurat' or 'fastMNN'."))
      }
    }
  ),

  #############################################################################
  #                           PRIVATE METHODS                                 #
  #############################################################################
  private = list(
    # Pass a Single Sample Through Without Integration
    #
    # Anchor-based integration needs at least two samples. With one sample,
    # the SCT assay is used directly, and its top `nfeatures` variable genes
    # stand in for the integration features.
    #
    # @param seurat_obj A preprocessed Seurat object with an SCT assay.
    #
    # @return           The same object, with DefaultAssay "SCT".
    single_sample = function(seurat_obj) {
      message("One sample: skipping integration and using the SCT assay.")
      DefaultAssay(seurat_obj) <- "SCT"
      VariableFeatures(seurat_obj) <-
        head(VariableFeatures(seurat_obj), self$nfeatures)
      return(seurat_obj)
    },

    # Integrate Data Using Seurat Method
    #
    # This function integrates a list of Seurat objects using the Seurat
    # integration method.
    #
    # @param patient_seurat_list A list of Seurat objects to be integrated.
    # @param verbose             Boolean indicating whether to print detailed
    #                            messages.
    #
    # @return                    An integrated Seurat object.
    integrate_data_seurat = function(patient_seurat_list, verbose) {
      private$is_seurat_ready_integration(patient_seurat_list)

      features_to_integrate <-
        SelectIntegrationFeatures(object.list = patient_seurat_list,
                                  nfeatures = self$nfeatures)

      patient_seurat_list <-
        PrepSCTIntegration(object.list = patient_seurat_list,
                           anchor.features = features_to_integrate,
                           verbose = verbose)

      patient_seurat_list <- lapply(patient_seurat_list, function(seurat_obj) {
        RunPCA(seurat_obj, features = features_to_integrate,
               verbose = verbose)
      })

      anchors <-
        FindIntegrationAnchors(object.list = patient_seurat_list,
                               anchor.features = features_to_integrate,
                               dims = 1:30, normalization.method = "SCT",
                               reduction = "rpca", k.anchor = 20,
                               verbose = verbose,
                               reference = self$reference)

      rm(patient_seurat_list, features_to_integrate)

      # IntegrateData's anchor weighting needs at least k.weight (100) anchor
      # cells in each merge step; with few anchors Seurat stops and names the
      # largest usable value. Retry with that value (logged; later merge steps
      # may need a lower one), down to 10.
      k_weight <- 100
      repeat {
        integrated_seurat <- tryCatch(
          IntegrateData(anchorset = anchors, normalization.method = "SCT",
                        dims = 1:30, k.weight = k_weight, verbose = verbose),
          error = function(e) {
            k <- suppressWarnings(as.integer(sub(
              ".*lowering k.weight to less than ([0-9]+).*", "\\1",
              conditionMessage(e))))
            if (is.na(k) || k - 1 < 10 || k - 1 >= k_weight) {
              if (!is.na(k)) {
                stop("Too few anchor cells to integrate these samples (the ",
                     "usable k.weight would be below 10, or did not decrease). ",
                     "Pool small samples into one with a larger ",
                     "`min_sample_cells` in Preprocessor$new(). Seurat: ",
                     conditionMessage(e), call. = FALSE)
              }
              stop(e)
            }
            k
          })
        if (!is.numeric(integrated_seurat)) break
        k_weight <- integrated_seurat - 1
        message("  too few anchor cells; integrating with k.weight = ", k_weight)
      }

      rm(anchors)

      return(integrated_seurat)
    },

    # Check if Seurat Objects are Ready for Integration
    #
    # It verifies that each Seurat object contains the "RNA" assay with
    # non-empty counts. If a Seurat object is not ready, the function stops
    # and returns an error message.
    #
    # @param seurat_list A list of Seurat objects to be checked.
    #
    # @return            An invisible list of messages indicating which Seurat
    #                    objects are ready for integration.
    is_seurat_ready_integration = function(seurat_list) {
      invisible(lapply(seurat_list, function(seurat_object) {
        patient_id <- seurat_object@meta.data[["id"]][1]
        if ("RNA" %in% names(seurat_object@assays) &&
              ncol(GetAssayData(seurat_object, assay = "RNA",
                                layer = "counts")) > 0) {
          message(paste("Seurat object for patient", patient_id,
                        "is ready for integration."))
        } else {
          stop(paste("Seurat object for patient", patient_id,
                     "is not ready for integration."))
        }
      }))
    },

    # Integrate Data Using fastMNN Method
    #
    # This function integrates a list of Seurat objects using the fastMNN
    # integration method.
    #
    # @param patient_seurat_list A list of Seurat objects to be integrated.
    #
    # @return                    An integrated Seurat object.
    integrate_data_fastmnn = function(patient_seurat_list) {
      if (!requireNamespace("SeuratWrappers", quietly = TRUE) ||
            !requireNamespace("batchelor", quietly = TRUE)) {
        stop("integration_type = \"fastMNN\" needs the SeuratWrappers ",
             "(GitHub: satijalab/seurat-wrappers) and batchelor ",
             "(Bioconductor) packages.", call. = FALSE)
      }
      # Log-normalise the RNA assay of each sample for fastMNN; the SCT assay
      # (whose data layer the Runner's signature reads) is left unchanged.
      patient_seurat_list <- lapply(patient_seurat_list, function(seurat_obj) {
        DefaultAssay(seurat_obj) <- "RNA"
        seurat_obj <- NormalizeData(seurat_obj, verbose = FALSE)
        seurat_obj <- FindVariableFeatures(seurat_obj, nfeatures = self$nfeatures,
                                           verbose = FALSE)
        return(seurat_obj)
      })

      # Run FastMNN integration
      integrated_seurat <-
        SeuratWrappers::RunFastMNN(object.list = patient_seurat_list,
                                   features = self$nfeatures)
      # Downstream steps (Clusterer) run PCA on the default assay's variable
      # features: use the batch-corrected expression, scaled.
      DefaultAssay(integrated_seurat) <- "mnn.reconstructed"
      VariableFeatures(integrated_seurat) <-
        rownames(integrated_seurat[["mnn.reconstructed"]])
      integrated_seurat <- ScaleData(integrated_seurat, verbose = FALSE)
      # Clustering is done by the Clusterer, as for the Seurat method.
      return(integrated_seurat)
    }
  )
)
