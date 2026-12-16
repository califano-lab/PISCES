#' Fix the Sign of Each Principal Component
#'
#' @description
#' The sign of a principal component is arbitrary: the SVD can return a
#' component or its negative, and which one `RunPCA()` (via irlba) returns can
#' change with rounding, for example with the number of BLAS threads. Any
#' computation that is not invariant to these signs, such as the silhouette
#' distance used by [Clusterer] (1 - Pearson correlation of two cells' PC
#' coordinates), then changes too. `orient_pca()` makes the signs
#' deterministic: each component whose largest loading in absolute value is
#' negative is multiplied by -1 (its loadings, its projected loadings if any,
#' and its cell embeddings), so that the largest loading in absolute value of
#' every component is positive. A reduction without feature loadings is
#' oriented by its cell embeddings instead.
#'
#' Distances that are invariant to sign flips (Euclidean, cosine), and hence
#' the neighbor graph, clusters and UMAP, are unchanged, exactly.
#' [Clusterer]`$run_clustering()` applies it to the PCA it computes.
#'
#' @param object    A Seurat object.
#' @param reduction Name of the dimensional reduction to orient.
#'
#' @return The Seurat object with the reduction oriented.
#' @examples
#' set.seed(1)
#' counts <- matrix(rpois(100 * 60, 5), 100, 60,
#'                  dimnames = list(paste0("g", 1:100), paste0("c", 1:60)))
#' obj <- Seurat::CreateSeuratObject(counts)
#' obj <- Seurat::ScaleData(Seurat::NormalizeData(obj, verbose = FALSE),
#'                          features = rownames(obj), verbose = FALSE)
#' obj <- Seurat::RunPCA(obj, features = rownames(obj), npcs = 5,
#'                       verbose = FALSE)
#' obj <- orient_pca(obj)
#' loadings <- SeuratObject::Loadings(obj, "pca")
#' apply(loadings, 2, function(v) v[which.max(abs(v))] > 0)
#' @export
orient_pca <- function(object, reduction = "pca") {
  if (!inherits(object, "Seurat")) stop("`object` must be a Seurat object.")
  if (!is.character(reduction) || length(reduction) != 1 ||
        !reduction %in% SeuratObject::Reductions(object)) {
    stop("No reduction `", paste(reduction, collapse = ", "), "` in the object.")
  }
  red <- object[[reduction]]
  loadings <- Loadings(red)
  basis <- if (nrow(loadings) > 0) loadings else Embeddings(red)
  s <- pc_signs(basis)
  if (all(s == 1)) return(object)
  flip <- function(m) if (length(m) == 0) m else sweep(m, 2, s, `*`)
  red@feature.loadings <- flip(loadings)
  red@feature.loadings.projected <- flip(Loadings(red, projected = TRUE))
  red@cell.embeddings <- flip(Embeddings(red))
  object[[reduction]] <- red
  object
}

# Sign That Orients Each Column
#
# @param basis Numeric matrix, one column per component.
#
# @return      For each column, -1 where its largest value in absolute value
#              is negative and 1 otherwise (also for a column of zeros).
pc_signs <- function(basis) {
  s <- apply(basis, 2, function(v) if (v[which.max(abs(v))] < 0) -1 else 1)
  as.numeric(s)
}
