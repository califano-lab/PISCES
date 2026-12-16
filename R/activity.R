#' The VIPER Signature of a Seurat Object
#'
#' @description
#' Builds the gene expression signature that [Runner]`$run_viper()` scores:
#' the SCT assay's `data` layer (SCT-corrected log counts), restricted to
#' genes with a nonzero sum, z-scored gene by gene within each sample (the
#' `id` metadata column; all cells form one sample if the object has no such
#' column), so that each cell is compared with the other cells of its own
#' sample. A gene that does not vary within a sample gets 0 there. A warning
#' names samples with fewer than 10 cells, whose z-scores are unreliable.
#'
#' @param seurat_obj A Seurat object with an SCT assay and, for several
#'                   samples, an `id` column without missing values.
#'
#' @return A dense matrix, genes x cells.
#' @examples
#' set.seed(1)
#' counts <- matrix(rpois(50 * 20, 3), 50, 20,
#'                  dimnames = list(paste0("g", 1:50), paste0("c", 1:20)))
#' obj <- Seurat::CreateSeuratObject(counts)
#' suppressWarnings(obj[["SCT"]] <- Seurat::CreateAssayObject(data = log1p(counts)))
#' obj$id <- rep(c("s1", "s2"), each = 10)
#' sig <- viper_signature(obj)
#' round(rowMeans(sig[1:3, obj$id == "s1"]), 12)
#' @export
viper_signature <- function(seurat_obj) {
  if (!inherits(seurat_obj, "Seurat") || !"SCT" %in% SeuratObject::Assays(seurat_obj)) {
    stop("`seurat_obj` must be a Seurat object with an SCT assay.", call. = FALSE)
  }
  dat <- LayerData(seurat_obj, assay = "SCT", layer = "data")
  dat <- dat[Matrix::rowSums(dat) > 0, , drop = FALSE]
  groups <- if ("id" %in% colnames(seurat_obj@meta.data)) {
    as.character(seurat_obj$id)
  } else {
    rep("all", ncol(seurat_obj))
  }
  if (anyNA(groups)) stop("The `id` column has missing values; every cell needs a sample id.", call. = FALSE)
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
  sig
}

#' Score a Signature With Several Networks (metaVIPER)
#'
#' @description
#' Infers regulator activity, as normalized enrichment scores (NES), for every
#' column of a signature, with the scoring [Runner]`$run_viper()` uses. It is
#' equivalent to `viper::viper(signature, regulons, method = "none")` with
#' its default network weighting: a regulator's NES is the mean of its NES
#' over the networks that contain it, weighted by |NES|. Two differences
#' make it scale:
#' - networks are accumulated one at a time, whereas `viper()` stacks every
#'   network's NES into one regulators x samples x networks array;
#' - with `method = "none"` each column is scored on its own, so the columns
#'   are split into chunks of at most `chunk_size`, scored by `cores` forked
#'   workers.
#'
#' The chunks depend only on the number of columns and `chunk_size`, so for a
#' given signature, regulons and `chunk_size` the result is identical whatever
#' `cores`. A different `chunk_size` can change the scores by floating-point
#' rounding (of the order of 1e-15): `viper()` scores a chunk with matrix
#' products whose rounding can depend on the number of columns.
#'
#' Each chunk is scored with one BLAS and one OpenMP thread (set with
#' RhpcBLASctl), so the scores do not depend on the number of threads; a
#' chunk scored in the calling process restores the caller's setting
#' afterwards. A network in which no regulator has 25
#' targets in the signature (VIPER's `minsize`) scores nothing and is
#' skipped. Regulators no network scores are dropped; rows are sorted in the
#' C locale, so their order does not depend on the session's locale.
#'
#' @param signature  Numeric matrix, genes x samples (e.g. cells), with row
#'                   and column names, such as [viper_signature()] returns.
#' @param regulons   A list of regulons (each as from [build_regulons()] or
#'                   `viper::aracne2regulon()`), or a single regulon. A regulon
#'                   is a named list of regulators, each a list with a named
#'                   numeric `tfmode` (the mode of regulation of each target)
#'                   and a numeric `likelihood` of the same length.
#' @param cores      Parallel workers (forked processes).
#' @param chunk_size Maximum number of columns per task; NULL: all columns in
#'                   one chunk, scored in this process. Every chunk has at
#'                   least 2 columns, as `viper()` needs.
#'
#' @return The NES matrix, regulators x samples, in the column order of
#'         `signature`.
#' @examples
#' set.seed(1)
#' sig <- matrix(rnorm(200 * 6), 200, 6,
#'               dimnames = list(paste0("g", 1:200), paste0("s", 1:6)))
#' net <- function(regs) {
#'   r <- lapply(regs, function(x) {
#'     targets <- sample(rownames(sig), 40)
#'     list(tfmode = setNames(sample(c(-1, 1), 40, TRUE), targets),
#'          likelihood = runif(40))
#'   })
#'   structure(setNames(r, regs), class = "regulon")
#' }
#' nes <- run_metaviper(sig, list(net(c("A", "B")), net(c("B", "C"))))
#' dim(nes)
#' @export
run_metaviper <- function(signature, regulons, cores = 1, chunk_size = 2000) {
  if (!is.matrix(signature) || !is.numeric(signature) ||
        is.null(rownames(signature)) || is.null(colnames(signature))) {
    stop("`signature` must be a numeric matrix with row (gene) and column names.", call. = FALSE)
  }
  if (inherits(regulons, "regulon") || is_regulon(regulons)) regulons <- list(regulons)
  if (!is.list(regulons) || length(regulons) == 0) {
    stop("`regulons` must be a regulon or a non-empty list of regulons.", call. = FALSE)
  }
  bad <- which(!vapply(regulons, is_regulon, logical(1)))
  if (length(bad) > 0) {
    stop("`regulons` must be a regulon or a non-empty list of regulons. Not a valid ",
         "regulon: element(s) ", paste(bad, collapse = ", "), " (a regulon is a named ",
         "list of regulators, each a list with a named numeric `tfmode` and a numeric ",
         "`likelihood` of the same length).", call. = FALSE)
  }
  check_whole_number(cores, "cores")
  if (!is.null(chunk_size)) check_whole_number(chunk_size, "chunk_size")

  # method = "radix" sorts in the C locale, so the order of regulators (the
  # rows of the NES matrix) does not depend on the session's locale.
  regs <- sort(unique(as.character(unlist(lapply(regulons, names)))), method = "radix")
  parent_pid <- Sys.getpid()
  score_chunk <- function(cols) {
    # One BLAS and OpenMP thread while scoring, so that scores do not depend
    # on the number of threads, and forked workers do not each start a BLAS
    # sized to the whole node (oversubscription slows scoring considerably).
    # A chunk scored in this process (one chunk, or one worker) restores the
    # caller's setting afterwards.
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
    x <- signature[, cols, drop = FALSE]
    one <- ncol(x) == 1   # viper() fails on a one-column matrix
    if (one) x <- cbind(x, x)
    num <- matrix(0, length(regs), ncol(x), dimnames = list(regs, colnames(x)))
    den <- num
    for (r in regulons) {
      # viper() errors ("wts^2: non-numeric argument") when no regulator has
      # minsize (25) targets in the signature, as in a network learned from a
      # group with very few cells; such a network scores nothing.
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
  # Equal-sized chunks of at most chunk_size columns (one chunk if NULL); they
  # depend only on the number of columns and chunk_size, never on `cores`, so
  # the result does not depend on `cores` either. viper() fails on a
  # one-column matrix, so every chunk gets >= 2 columns.
  n <- ncol(signature)
  n_chunks <- if (is.null(chunk_size)) 1 else ceiling(n / chunk_size)
  n_chunks <- max(1, min(n_chunks, floor(n / 2)))
  chunks <- if (n_chunks == 1) list(seq_len(n)) else
    split(seq_len(n), cut(seq_len(n), n_chunks, labels = FALSE))
  parts <- parallel::mclapply(chunks, score_chunk, mc.cores = min(cores, n_chunks),
                              mc.preschedule = FALSE)
  check_workers(parts, "VIPER scoring")
  # viper() skips regulators with fewer than 25 targets in the signature (its
  # minsize); a regulator no network scored is dropped rather than reported
  # as an all-zero row. Chunks can differ only through columns whose NES is
  # exactly 0 everywhere, so keep regulators any chunk scored.
  keep <- unique(as.character(unlist(lapply(parts, rownames))))
  if (length(keep) == 0) {
    stop("No regulator was scored: no regulon has 25 targets in the signature.", call. = FALSE)
  }
  keep <- sort(keep, method = "radix")
  parts <- lapply(parts, function(p) {
    m <- matrix(0, length(keep), ncol(p), dimnames = list(keep, colnames(p)))
    m[rownames(p), ] <- p
    m
  })
  do.call(cbind, parts)[, colnames(signature), drop = FALSE]
}

# Is `x` a VIPER Regulon?
#
# @param x Any object.
#
# @return  TRUE for a non-empty named list of regulators, each a list with a
#          named numeric `tfmode` and a numeric `likelihood` of the same
#          length; FALSE otherwise.
is_regulon <- function(x) {
  if (!is.list(x) || length(x) == 0 || is.null(names(x)) || anyNA(names(x)) ||
        any(!nzchar(names(x)))) {
    return(FALSE)
  }
  all(vapply(x, function(g) {
    is.list(g) && is.numeric(g[["tfmode"]]) && !is.null(names(g[["tfmode"]])) &&
      is.numeric(g[["likelihood"]]) && length(g[["likelihood"]]) == length(g[["tfmode"]])
  }, logical(1)))
}
