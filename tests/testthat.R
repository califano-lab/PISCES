# Runs the PISCES test suite during R CMD check.
#
# To run it against an installed PISCES from the repository root:
#   Rscript -e 'testthat::test_dir("tests/testthat", package = "PISCES",
#                                  load_package = "installed")'
# The end-to-end ARACNe3 tests run only when the environment variable
# ARACNE3_BIN points to an ARACNe3 executable; otherwise they are skipped.

library(testthat)
library(PISCES)

test_check("PISCES")
