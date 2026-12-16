# PISCES 1.0.1

## Reproducibility

* `Clusterer$run_clustering()` fixes the sign of each principal component
  with the new `orient_pca()`: every component is multiplied by -1 where
  needed so that its largest loading in absolute value is positive. The sign
  irlba returns could change with rounding, for example with the number of
  BLAS threads, and the silhouette distance (1 - Pearson correlation of PC
  coordinates) depends on it, so silhouette scores, and in rare cases the
  chosen resolution, could differ between otherwise identical runs. Stored
  PCA embeddings and loadings, and silhouette scores, can therefore differ
  from 1.0.0; neighbor graphs, clusters and UMAP are unchanged.
* `Runner$new()` gains `aracne_threads`: the number of threads of every
  ARACNe3 run. With it set, `floor(threads / aracne_threads)` runs execute at
  once. ARACNe3 is bit-reproducible for a given seed only with one thread,
  and `aracne_jobs` could not guarantee one thread per run;
  `aracne_threads = 1` does. The default (`NULL`) keeps the previous
  behavior. `aracne_jobs` now defaults to `NULL`, which means 1 as before;
  giving both `aracne_jobs` and `aracne_threads` is an error. The Runner's message on its ARACNe3 runs now reports the threads
  per run.
* Activity scoring uses one BLAS and OpenMP thread also for chunks scored in
  the calling R process (previously only in forked workers), so the scores
  do not depend on the number of threads; the caller's setting is restored
  afterwards. RhpcBLASctl, which sets the threads, is now a required
  dependency (it was suggested), so this always holds.
* Regulators (the rows of the activity matrix) are sorted in the C locale,
  and metacell groups are processed in C-locale order, so neither depends on
  the session's locale. In a C locale the results are unchanged.
* `environment.yml` pins OpenBLAS (0.3.28, pthreads build) to the tested
  version.

## New functions

The steps of the Runner and the Clusterer are available as functions, and
the classes call these same functions:

* `write_aracne_input()` writes a matrix in ARACNe3 input format.
* `build_regulons()` converts ARACNe3 networks into pruned regulons.
* `viper_signature()` builds the per-sample z-scored VIPER signature of a
  Seurat object.
* `run_metaviper()` scores a signature with a list of regulons (metaVIPER,
  chunked and parallel).
* `silhouette_scores()` scores any clustering or labelling of cells with the
  Clusterer's silhouette procedure.
* `orient_pca()` fixes the signs of a PCA (see above).

## Other changes

* With `viper_chunk_size = NULL` (`chunk_size = NULL` in `run_metaviper()`),
  all cells are scored in one chunk; previously there was one chunk per
  worker, so the scores depended (by floating-point rounding) on
  `viper_cores`. The chunks now depend only on the number of cells and the
  chunk size, so for a given chunk size the scores are identical whatever
  the number of workers. The default (2,000 cells) is unchanged.
* `run_metaviper()` checks that each regulon is a valid VIPER regulon and
  says which one is not.
* `Runner$aracne_jobs` is `NULL` when `aracne_threads` is given.
* `Runner$run_viper()` stops with a clear error when networks set in
  `aracne_files` sit in folders of the same name, since the folder names
  identify the regulons (1.0.0 returned regulons with duplicate names).
* `Clusterer$calc_silhouette_scores()` ignores, with a warning, resolutions
  whose mean silhouette score is undefined, and stops if no resolution has
  one (1.0.0 returned an empty `best_resolution`).
* A silhouette subsample in which every cell is its own cluster scores `NA`
  (ignored in the mean) instead of stopping with an error.
* The message that a network's mode of regulation comes from the signature
  is shown only for networks that are used.
* Errors about whole-number arguments no longer show the internal call.
* The example workflow no longer runs a PCA on the VIPER assay before the
  Clusterer, which computes its own.
* The documentation of `Clusterer$calc_silhouette_scores()` now states that
  the scores are returned in the order of `resolutions` (unnamed).

# PISCES 1.0.0

* First release as an R package.
