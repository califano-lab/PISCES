#' @keywords internal
"_PACKAGE"

# glmGamPoi is never called directly, but SCTransform (v2) uses it to fit its
# model only when it is installed, and otherwise falls back to a different
# estimator ("nb_offset" instead of "glmGamPoi_offset"), which gives different
# results. It is imported so that it is always installed and normalization
# does not depend on what else happens to be on the system.
#
#' @importFrom glmGamPoi glm_gp
NULL

# Functions the R6 classes call without a `pkg::` prefix. The classes were
# written to run with these packages attached, so each name must resolve here
# to the same function it resolved to then.
#
# rowMeans, rowSums, colMeans, colSums, t and as.matrix come from Matrix
# because their arguments can be sparse matrices (e.g. the data layer that
# FindAllMarkers passes to `mean.fxn` in Clusterer$find_top_regulators()):
# base::rowMeans() fails on a dgCMatrix, Matrix's generic dispatches to its
# sparse method and, for an ordinary matrix, to the base function.
#
#' @importFrom cluster silhouette
#' @importFrom dplyr %>% bind_rows filter top_n
#' @importFrom ggplot2 aes element_blank element_line element_text
#'   geom_boxplot geom_dotplot ggplot ggsave ggtitle position_dodge theme
#'   theme_update
#' @importFrom graphics legend lines
#' @importFrom grDevices colorRampPalette dev.off png
#' @importFrom Hmisc errbar
#' @importFrom Matrix as.matrix colMeans colSums rowMeans rowSums t
#' @importFrom pheatmap pheatmap
#' @importFrom R6 R6Class
#' @importFrom scales hue_pal
#' @importFrom Seurat CreateSeuratObject DefaultAssay DefaultAssay<- DimPlot
#'   Embeddings FindAllMarkers FindClusters FindIntegrationAnchors
#'   FindNeighbors FindVariableFeatures GetAssayData Idents Idents<-
#'   IntegrateData NoLegend NormalizeData PercentageFeatureSet
#'   PrepSCTIntegration Read10X RenameCells RunPCA RunUMAP SCTransform
#'   ScaleData SelectIntegrationFeatures VariableFeatures VariableFeatures<-
#'   VlnPlot
#' @importFrom SeuratObject JoinLayers LayerData Layers Loadings
#' @importFrom SingleR SingleR
#' @importFrom stats as.dist cor quantile sd setNames
#' @importFrom utils head read.csv read.delim read.table tail write.csv
#'   write.table
#' @importFrom viper aracne2regulon
NULL

# These packages are only called as `pkg::fun()`, mostly inside the R6
# classes, where R CMD check does not look for such calls; one import each
# records the dependency. The code keeps calling them with the prefix.
#
#' @importFrom celldex BlueprintEncodeData
#' @importFrom parallel mclapply
#' @importFrom plyr mapvalues
#' @importFrom RhpcBLASctl blas_set_num_threads
#' @importFrom tools file_path_sans_ext
NULL

# Column names used inside data-masking calls (subset(), dplyr verbs and
# ggplot2::aes()), which R CMD check would otherwise report as undefined
# globals.
utils::globalVariables(c(
  "avg_diff", "avg_log2FC", "cluster", "gene", "frequency", "type",
  "percent.mt", "nCount_RNA", "id"
))
