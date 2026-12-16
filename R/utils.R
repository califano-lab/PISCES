#' Utils Class
#'
#' @description
#' The `Utils` class provides various utility functions for path
#' creation/checking, distance matrix calculation, and other small helper tasks
#' used throughout the pipeline.
#' @examples
#' u <- Utils$new()
#' m <- matrix(rnorm(40), nrow = 10)
#' u$compute_distance_matrix(m)
#' u$check_whole_number(5, "n")
#' out <- file.path(tempdir(), "pisces_example")
#' u$create_directories(file.path(out, c("plots", "tables")))
#' dir.exists(file.path(out, "plots"))
#' @export
Utils <- R6Class( # nolint
  "Utils",
  public = list(

    #' @description
    #' Initialize Utility Paths
    #'
    #' This method initializes paths for plotting, ARACNe, and VIPER output
    #' directories based on the specified base paths. It also checks whether
    #' certain required directories/files exist.
    #'
    #' @param base_data_path     A character string specifying the base path
    #'                           containing patient data or other input files
    #'                           for analysis.
    #' @param base_output_path   A character string specifying the base path
    #'                           for all output files/directories.
    #' @param aracne_binary_path A character string specifying the path to the
    #'                           ARACNe3 binary executable.
    #' @param regulator_dir_path A character string specifying the path to the
    #'                           directory containing regulator .txt files.
    #'
    #' @return A named list containing the following elements:
    #'         - plot_output_path
    #'         - plot_viper_output_path
    #'         - aracne_output_path
    #'         - viper_output_path
    init = function(base_data_path, base_output_path, aracne_binary_path,
                    regulator_dir_path) {
      plot_output_path <- file.path(base_output_path, "plots")
      plot_viper_output_path <-
        file.path(plot_output_path, "reclustered_viper_plots")
      aracne_output_path <- file.path(base_output_path, "aracne_results")
      viper_output_path <- file.path(base_output_path, "viper_results")

      self$create_directories(c(
        base_output_path,
        plot_output_path,
        plot_viper_output_path,
        aracne_output_path,
        viper_output_path
      ))

      self$do_paths_exist(
        c(base_data_path, base_output_path,
          aracne_binary_path, regulator_dir_path)
      )

      return(list(
        plot_output_path = plot_output_path,
        plot_viper_output_path = plot_viper_output_path,
        aracne_output_path = aracne_output_path,
        viper_output_path = viper_output_path
      ))
    },

    #' @description
    #' Compute Distance Matrix
    #'
    #' Calculates a distance matrix using Pearson correlation.
    #'
    #' @param dat_mat A matrix of gene expression data (genes x samples).
    #'
    #' @return        A distance matrix.
    compute_distance_matrix = function(dat_mat) {
      pearson_distance(dat_mat)
    },

    #' @description
    #' Notify Non-Existent Paths
    #'
    #' This function checks a list of paths and notifies the user
    #' which paths do not exist.
    #'
    #' @param paths A character vector of paths to be checked.
    #'
    #' @return      A character vector of non-existent paths.
    do_paths_exist = function(paths) {
      normalized_paths <-
        sapply(paths, normalizePath, winslash = "/", mustWork = FALSE)
      non_existent_paths <- normalized_paths[!file.exists(normalized_paths)]

      if (length(non_existent_paths) > 0) {
        message("The following paths do not exist:")
        stop(non_existent_paths)
      }
      return(non_existent_paths)
    },

    #' @description
    #' Check That an Argument Is a Single Whole Number
    #'
    #' Stops with an informative error otherwise.
    #'
    #' @param value   The value to check.
    #' @param name    The argument name, used in the error message.
    #' @param minimum The smallest accepted value.
    #'
    #' @return None.
    check_whole_number = function(value, name, minimum = 1) {
      check_whole_number(value, name, minimum)
    },

    #' @description
    #' Create Multiple Directories
    #'
    #' This function creates multiple directories if they do not already exist.
    #'
    #' @param dir_paths A character vector of directory paths to be created.
    #'
    #' @return None.
    create_directories = function(dir_paths) {
      for (dir_path in dir_paths) {
        if (!dir.exists(dir_path)) {
          dir.create(dir_path, recursive = TRUE)
        }
      }
    }
  ),

  #############################################################################
  #                           PRIVATE METHODS                                 #
  #############################################################################
  private = list()
)

# Internal helpers shared by the classes and the exported functions. Each is
# the only implementation of what it does.

# 1 - Pearson Correlation Between Columns
#
# @param x A numeric matrix (or an object `as.matrix()` turns into one),
#          variables x samples.
#
# @return  A `dist` object over the columns of `x`.
pearson_distance <- function(x) {
  if (!is.matrix(x)) x <- as.matrix(x)
  as.dist(1 - cor(x, method = "pearson"))
}

# Stop Unless a Value Is a Single Whole Number >= `minimum`
check_whole_number <- function(value, name, minimum = 1) {
  if (!is.numeric(value) || length(value) != 1 || !is.finite(value) ||
        value != round(value) || value < minimum) {
    stop(sprintf("`%s` must be a single whole number >= %d.", name, minimum),
         call. = FALSE)
  }
}

# Seed the RNG and Return a Function That Undoes It
#
# Sets the seed and returns a function that restores the previous
# `.Random.seed` (or removes it if there was none), so that seeding has no
# side effect on the caller's later draws.
#
# @param seed The seed to set.
#
# @return     A function with no arguments that restores the RNG state.
seed_rng <- function(seed) {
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
}

# Stop if a Forked Worker Failed or Died
#
# `mclapply()` returns a "try-error" for a worker that failed and NULL (with
# only a warning) for one that was killed, e.g. out of memory; neither may
# pass as a result.
#
# @param results The list `mclapply()` returned.
# @param what    What the workers computed, for the error message.
check_workers <- function(results, what) {
  failed <- vapply(results, inherits, logical(1), "try-error")
  if (any(failed)) stop(as.character(results[[which(failed)[1]]]), call. = FALSE)
  if (any(vapply(results, is.null, logical(1)))) {
    stop(what, ": a parallel worker died without a result (out of memory?). ",
         "Use fewer parallel jobs or more memory.", call. = FALSE)
  }
}
