# Packages that conda does not provide at the tested versions, then PISCES itself.
# Run once inside the activated environment, from the repository root:
#   conda env create -f environment.yml && conda activate r-env && Rscript install_extra.R

# Bioconductor 3.20 patch releases (bioconda has only the earlier 3.20 versions).
bioc <- c(BiocNeighbors = "2.0.1", Biostrings = "2.74.1", DelayedMatrixStats = "1.28.1",
          GenomeInfoDb = "1.42.3", IRanges = "2.40.1", MatrixGenerics = "1.18.1",
          SingleCellExperiment = "1.28.1", SparseArray = "1.6.2", assorthead = "1.0.1",
          rhdf5 = "2.50.2", rhdf5filters = "1.18.1")
BiocManager::install(names(bioc), version = "3.20", update = FALSE, ask = FALSE)

# CRAN packages whose conda builds do not install with R 4.4.3 at these versions.
# R.methodsS3, R.oo and R.utils are needed to build SeuratWrappers.
cran <- c(V8 = "6.0.3", R.methodsS3 = "1.8.2", R.oo = "1.27.0", R.utils = "2.13.0")
for (p in names(cran)) remotes::install_version(p, version = cran[[p]], upgrade = "never",
                                                repos = "https://cloud.r-project.org")

# SeuratWrappers 0.4.0 (fastMNN integration) is on GitHub only.
remotes::install_github("satijalab/seurat-wrappers@a1eb0d8b039ad6d5ef0ff1332fd8eb1c0c223553",
                        upgrade = "never")

# Check every R package pinned in environment.yml, and the packages above.
yml <- readLines("environment.yml")
pins <- regmatches(yml, regexec("^  - (r|bioconductor)-([^=]+)==?([^=]+)$", yml))
pins <- do.call(rbind, lapply(Filter(length, pins), function(m) data.frame(name = m[3], version = m[4])))
pins <- pins[pins$name != "base", ]
ip <- installed.packages()
installed <- setNames(ip[, "Version"], tolower(rownames(ip)))
want <- rbind(data.frame(name = tolower(names(bioc)), version = unname(bioc)),
              data.frame(name = tolower(names(cran)), version = unname(cran)),
              data.frame(name = "seuratwrappers", version = "0.4.0"),
              pins[!pins$name %in% tolower(c(names(bioc), names(cran))), ])
norm <- function(v) gsub("[-_]", ".", v)
got <- installed[want$name]
bad <- want[is.na(got) | norm(got) != norm(want$version), ]
if (nrow(bad)) {
  bad$installed <- installed[bad$name]
  print(bad, row.names = FALSE)
  stop(nrow(bad), " package(s) differ from the tested versions")
}
cat("All", nrow(want), "R packages match the tested versions.\n")

# Install PISCES from this repository (run from the repository root).
install.packages(".", repos = NULL, type = "source")
