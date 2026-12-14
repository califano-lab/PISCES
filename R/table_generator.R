#' TableGenerator Class for generating different tables
#'
#' @description
#' Builds summary tables of a Seurat object and writes them as CSV files.
#'
#' @field seurat_obj A Seurat object containing the single-cell data.
#' @field base_output_path A string specifying the base path where output
#'        files will be saved.
#' @examples
#' \dontrun{
#' # `merged` holds the cells before preprocessing, with an `id` column per
#' # sample. Pass the thresholds given to Preprocessor$new().
#' tables <- TableGenerator$new(merged, base_output_path = "out")
#' tables$generate_cell_count_summary(mt_threshold = 25, min_rna = 1000,
#'                                    max_rna = 15000)
#' }
#' @export
TableGenerator <- R6Class( # nolint
  "TableGenerator",
  public = list(
    seurat_obj = NULL,
    base_output_path = NULL,

    #' @description
    #' Initialize the TableGenerator Object
    #'
    #' @param seurat_obj       A Seurat object containing the single-cell data.
    #' @param base_output_path A string specifying the base path where output
    #'                         files will be saved.
    initialize = function(seurat_obj, base_output_path) {
      self$seurat_obj <- seurat_obj
      self$base_output_path <- base_output_path
    },

    #' @description
    #' Generate Cell Count Summary Table
    #'
    #' For each sample (metadata column `id`), counts the cells in the object
    #' (PreQC) and the cells that pass the cell filter that Preprocessor
    #' applies (PostQC): mitochondrial percentage below `mt_threshold` and
    #' `nCount_RNA` strictly between `min_rna` and `max_rna`. As in
    #' Preprocessor, the mitochondrial percentage is computed from the genes
    #' whose names start with "MT-". Call it on the cells before preprocessing,
    #' with the thresholds given to Preprocessor$new(); the defaults are
    #' Preprocessor's defaults. The table is written to
    #' `cell_counts_summary.csv` in the object's `base_output_path`.
    #'
    #' @param mt_threshold Mitochondrial percentage below which a cell passes.
    #'                     Defaults to 25.
    #' @param min_rna      UMI count above which a cell passes. Defaults to
    #'                     1000.
    #' @param max_rna      UMI count below which a cell passes. Defaults to
    #'                     15000.
    #'
    #' @return A data frame with one row per sample, in order of first
    #'         appearance, and columns Patient (the sample `id`), PreQC and
    #'         PostQC.
    generate_cell_count_summary = function(mt_threshold = 25, min_rna = 1000,
                                           max_rna = 15000) {
      meta <- self$seurat_obj@meta.data
      if (is.null(meta$id) || anyNA(meta$id)) {
        stop("The Seurat object needs an 'id' metadata column that gives ",
             "every cell its sample.")
      }
      # Computed as Preprocessor computes it. Storing it as metadata matches
      # the values to cells by name: PercentageFeatureSet() returns them layer
      # by layer, which is not the cell order when layers are split by sample.
      mitochondrial_genes <-
        grep("^MT-", rownames(self$seurat_obj), value = TRUE)
      percent_mt <- PercentageFeatureSet(self$seurat_obj,
                                         features = mitochondrial_genes,
                                         col.name = "percent.mt")$percent.mt
      # Cells whose mitochondrial percentage is undefined (no counts) fail,
      # as they are dropped by Preprocessor's subset().
      passes <- percent_mt < mt_threshold &
        meta$nCount_RNA > min_rna & meta$nCount_RNA < max_rna
      passes[is.na(passes)] <- FALSE

      sample_ids <- unique(meta$id)
      summary_table <- data.frame(
        Patient = sample_ids,
        PreQC = vapply(sample_ids, function(i) sum(meta$id == i), integer(1),
                       USE.NAMES = FALSE),
        PostQC = vapply(sample_ids, function(i) sum(passes[meta$id == i]),
                        integer(1), USE.NAMES = FALSE)
      )
      write.csv(summary_table,
                file = file.path(self$base_output_path,
                                 "cell_counts_summary.csv"),
                row.names = FALSE)

      return(summary_table)
    }
  ),

  #############################################################################
  #                           PRIVATE METHODS                                 #
  #############################################################################
  private = list()
)
