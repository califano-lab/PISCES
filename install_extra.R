# Packages not available from conda; run once inside the activated environment:
#   conda env create -f environment.yml && conda activate r-env && Rscript install_extra.R
remotes::install_github("satijalab/seurat-wrappers@a1eb0d8b039ad6d5ef0ff1332fd8eb1c0c223553",
                        upgrade = "never")  # SeuratWrappers 0.4.0, fastMNN integration
