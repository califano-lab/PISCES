#' Regulator Lists Bundled with PISCES
#'
#' Returns the paths of the regulator lists that ship with the package (HGNC
#' symbols, one per line): transcriptional co-factors (`cotfs`), surface
#' proteins (`surface`), signalling proteins (`sig`) and transcription factors
#' (`tfs`). ARACNe3 builds one network per list and network group; see the
#' README in `system.file("extdata", "regulators", package = "PISCES")` for
#' how the lists were assembled.
#'
#' The list is in the order the workflow has always used (`cotfs`, `surface`,
#' `sig`, `tfs`). [Runner] runs ARACNe3 and combines the networks in this
#' order, so keep it to reproduce earlier results.
#'
#' @param species Organism of the lists. Only `"human"` is available.
#'
#' @return A named list of four file paths: `cotfs`, `surface`, `sig` and
#'   `tfs`, as expected by the `regulator_files` argument of [Runner].
#' @export
#'
#' @examples
#' files <- regulator_files()
#' names(files)
#' head(readLines(files$tfs))
regulator_files <- function(species = "human") {
  species <- match.arg(species, "human")
  dir <- system.file("extdata", "regulators", "human_hugo", package = "PISCES",
                     mustWork = TRUE)
  list(
    cotfs = file.path(dir, "cotfs-hugo.txt"),
    surface = file.path(dir, "surface-hugo.txt"),
    sig = file.path(dir, "sig-hugo.txt"),
    tfs = file.path(dir, "tfs-hugo.txt")
  )
}
