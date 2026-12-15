# Tests for Plotter$plot_violin().

violin_object <- function() {
  set.seed(1)
  counts <- matrix(rpois(5 * 40, 5), 5, 40,
                   dimnames = list(paste0("GENE", 1:5),
                                   paste0("cell", 1:40)))
  obj <- suppressWarnings(
    CreateSeuratObject(Matrix::Matrix(counts, sparse = TRUE)))
  obj <- NormalizeData(obj, verbose = FALSE)
  obj$group <- rep(c("x", "y"), each = 20)
  obj
}

test_that("plot_violin writes one PNG per feature", {
  out <- tempfile("plots_")
  dir.create(out)
  plotter <- Plotter$new(violin_object(), plot_output_path = out)
  paths <- suppressMessages(
    plotter$plot_violin(c("GENE1", "GENE2", "GENE3"), group_by = "group"))
  expect_equal(paths, file.path(out, c("GENE1_violin_plot.png",
                                       "GENE2_violin_plot.png",
                                       "GENE3_violin_plot.png")))
  expect_true(all(file.exists(paths)))
  expect_true(all(file.size(paths) > 0))
})

test_that("plot_violin with one feature writes one file", {
  out <- tempfile("plots_")
  dir.create(out)
  plotter <- Plotter$new(violin_object(), plot_output_path = out)
  paths <- suppressMessages(plotter$plot_violin("GENE4", group_by = "group"))
  expect_equal(list.files(out), "GENE4_violin_plot.png")
  expect_equal(paths, file.path(out, "GENE4_violin_plot.png"))
})
