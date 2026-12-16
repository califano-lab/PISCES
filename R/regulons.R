#' Write a Matrix in ARACNe3 Input Format
#'
#' @description
#' Writes an expression matrix (genes x samples, e.g. a metacell matrix from
#' [MetacellGenerator]) as the tab-separated file ARACNe3 reads with `-e`: a
#' header line of sample names after an empty first field, then one line per
#' gene, the gene name followed by its values. Duplicated gene names keep
#' their first row. [Runner]`$run_aracne()` writes its inputs with this
#' function.
#'
#' @param x    Numeric matrix, genes x samples, with row and column names.
#' @param file Path of the file to write (overwritten if it exists).
#'
#' @return `file`, invisibly.
#' @examples
#' m <- matrix(c(1.5, 2, 0, 4), 2, dimnames = list(c("g1", "g2"), c("m1", "m2")))
#' f <- tempfile(fileext = ".tsv")
#' write_aracne_input(m, f)
#' readLines(f)
#' @export
write_aracne_input <- function(x, file) {
  if (is.null(colnames(x)) || is.null(rownames(x))) {
    stop("Expression matrix must have row and column names.", call. = FALSE)
  }
  if (!is.character(file) || length(file) != 1) {
    stop("`file` must be a single path.", call. = FALSE)
  }
  x <- x[!duplicated(rownames(x)), , drop = FALSE]
  # The header line starts with an empty field for the gene column.
  cat("\t", file = file, append = FALSE)
  suppressWarnings(
    write.table(x, file = file, sep = "\t", quote = FALSE, row.names = TRUE,
                col.names = TRUE, append = TRUE)
  )
  invisible(file)
}

#' Build Pruned Regulons from ARACNe3 Networks
#'
#' @description
#' Converts ARACNe3 consolidated networks into VIPER regulons exactly as
#' [Runner]`$run_viper()` does. For each network:
#' 1. the regulator, target and mutual information columns are read;
#' 2. a network in which no regulator has 25 targets (VIPER's `minsize`) is
#'    skipped with a message, as it would score nothing;
#' 3. [viper::aracne2regulon()] builds the regulon, estimating each edge's
#'    mode of regulation on `expression`, which should be the matrix the
#'    network was inferred from (its metacells);
#' 4. [viper::pruneRegulon()] prunes it with `cutoff = 50`,
#'    `adaptive = TRUE` and `eliminate = TRUE`.
#'
#' @param network_files Paths of ARACNe3 consolidated networks
#'                      (`consolidated-net_<run id>.tsv`).
#' @param expression    The expression matrix (genes x samples) the networks
#'                      were inferred from, or a list with one such matrix per
#'                      network, in the order of `network_files`.
#' @param output_dir    If not NULL, each regulon is also saved there as
#'                      `<name>_unpruned.rds` and `<name>_pruned.rds`.
#' @param ids           One unique name per network, used for the returned
#'                      list and the saved files. Defaults to the name of the
#'                      folder that holds each network, which for networks
#'                      written by [Runner]`$run_aracne()` is the run id
#'                      (`<regulator set>_clust-<group>`).
#' @param cores         Networks processed in parallel (forked processes).
#' @param verbose       Print the progress messages of the conversion.
#'
#' @return A named list of pruned regulons (class `regulon`), one per network
#'         that was not skipped, in the order of `network_files`; an empty
#'         list if every network was skipped.
#' @examples
#' \dontrun{
#' # Networks of an earlier run and the metacells they were inferred from
#' mats <- readRDS("out/metacell_all_cells_matrices.rds")
#' files <- Sys.glob("out/aracne_results/*_clust-all/consolidated-net_*.tsv")
#' regulons <- build_regulons(files, mats$all, output_dir = "out", cores = 4)
#' }
#' @export
build_regulons <- function(network_files, expression, output_dir = NULL,
                           ids = basename(dirname(network_files)),
                           cores = 1, verbose = TRUE) {
  if (!is.character(network_files) || length(network_files) == 0) {
    stop("`network_files` must be a non-empty character vector of paths.", call. = FALSE)
  }
  missing <- network_files[!file.exists(network_files)]
  if (length(missing) > 0) {
    stop("ARACNe3 network(s) not found:\n", paste(missing, collapse = "\n"), call. = FALSE)
  }
  if (!is.list(expression) || is.data.frame(expression)) {
    expression <- rep(list(expression), length(network_files))
  }
  if (length(expression) != length(network_files)) {
    stop("`expression` must be one matrix, or a list with one matrix per network.", call. = FALSE)
  }
  if (!all(vapply(expression, function(m) !is.null(dim(m)), logical(1)))) {
    stop("Expression matrix is not correctly formatted or is NULL.", call. = FALSE)
  }
  if (!is.character(ids) || length(ids) != length(network_files) ||
        anyNA(ids) || any(!nzchar(ids)) || anyDuplicated(ids)) {
    stop("`ids` must be one unique, non-empty name per network.", call. = FALSE)
  }
  check_whole_number(cores, "cores")
  if (!is.null(output_dir)) dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

  # A skipped network returns this marker: mclapply() reports a worker that
  # died as NULL, so NULL cannot mean "skipped".
  skip <- "skip"
  regulons <- parallel::mclapply(seq_along(network_files), function(i) {
    net <- read_aracne_network(network_files[i], verbose)
    # A network in which no regulator has 25 targets (viper()'s minsize), as
    # ARACNe3 can learn from a group with few metacells, scores nothing, and
    # aracne2regulon() can fail on it.
    if (max(c(0, table(net$regulator))) < 25) {
      message(sprintf("  skipping network %s: no regulator has 25 targets (%d edges)",
                      ids[i], nrow(net)))
      return(skip)
    }
    regulon <- network_to_regulon(net, expression[[i]], verbose)
    if (!is.null(output_dir)) {
      saveRDS(regulon, file.path(output_dir, paste0(ids[i], "_unpruned.rds")))
    }
    pruned <- viper::pruneRegulon(regulon, 50, adaptive = TRUE, eliminate = TRUE)
    if (!is.null(output_dir)) {
      saveRDS(pruned, file.path(output_dir, paste0(ids[i], "_pruned.rds")))
    }
    pruned
  }, mc.cores = cores, mc.preschedule = FALSE)
  failed <- vapply(regulons, inherits, logical(1), "try-error")
  if (any(failed)) {
    stop("Regulon construction failed for: ",
         paste(network_files[failed], collapse = ", "), "\n",
         as.character(regulons[[which(failed)[1]]]), call. = FALSE)
  }
  check_workers(regulons, "Regulon construction")
  names(regulons) <- ids
  Filter(function(r) !identical(r, skip), regulons)
}

# Read the Edges of an ARACNe3 Consolidated Network
#
# @param file    Path of the network (a header line, then regulator, target,
#                mutual information and further columns).
# @param verbose Print which file is read.
#
# @return        A data frame with columns regulator, target and mi; no rows
#                for a network with no edges.
read_aracne_network <- function(file, verbose = TRUE) {
  if (verbose) cat("Loading ARACNe output file:", file, "\n")
  if (length(readLines(file, n = 2)) < 2) {
    return(data.frame(regulator = character(), target = character(), mi = numeric()))
  }
  net <- read.table(file, header = FALSE, sep = "\t", check.names = FALSE,
                    stringsAsFactors = FALSE, skip = 1)
  net <- net[, 1:3]
  colnames(net) <- c("regulator", "target", "mi")
  net$mi <- as.numeric(net$mi)
  net
}

# Convert Network Edges to a Regulon With viper::aracne2regulon()
#
# @param net        Edges from read_aracne_network().
# @param expression The matrix the network was inferred from (genes x
#                   samples), on which the mode of regulation is estimated.
# @param verbose    Passed to aracne2regulon().
#
# @return           The unpruned regulon.
network_to_regulon <- function(net, expression, verbose = TRUE) {
  if (nrow(net) == 0) stop("ARACNe data is empty or not available.", call. = FALSE)
  # aracne2regulon() reads a headerless three-column file.
  edges_file <- tempfile(fileext = ".tsv")
  on.exit(unlink(edges_file), add = TRUE)
  write.table(net, edges_file, sep = "\t", row.names = FALSE, col.names = FALSE,
              quote = FALSE)
  regulon <- tryCatch(aracne2regulon(afile = edges_file, eset = expression,
                                     format = "3col", verbose = verbose),
                      error = function(e) {
                        stop("Failed to convert ARACNe output to regulon object: ",
                             conditionMessage(e), call. = FALSE)
                      })
  if (is.null(regulon) || length(regulon) == 0) {
    stop("Regulon object is NULL or empty.", call. = FALSE)
  }
  regulon
}
