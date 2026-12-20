# Table of Contents

- [Table of Contents](#table-of-contents)
- [`Utils` Class](#utils-class)
  - [Overview](#overview)
  - [Public Methods](#public-methods)
    - [1. `init()`](#1-init)
    - [2. `compute_distance_matrix()`](#2-compute_distance_matrix)
    - [3. `do_paths_exist()`](#3-do_paths_exist)
    - [4. `create_directories()`](#4-create_directories)
    - [5. `check_whole_number()`](#5-check_whole_number)
  - [Example Usage](#example-usage)
- [`Converter` Class](#converter-class)
  - [Overview](#overview-1)
  - [Public Methods](#public-methods-1)
    - [1. `initialize()`](#1-initialize)
    - [2. `convert_ensembl_to_gene_names()`](#2-convert_ensembl_to_gene_names)
  - [Example Usage](#example-usage-1)
- [`Loader` Class](#loader-class)
  - [Overview](#overview-2)
  - [Public Methods](#public-methods-2)
    - [1. `initialize()`](#1-initialize-1)
    - [2. `load_data()`](#2-load_data)
  - [Example Usage](#example-usage-2)
- [`Preprocessor` Class](#preprocessor-class)
  - [Overview](#overview-3)
  - [Public Methods](#public-methods-3)
    - [1. `initialize()`](#1-initialize-2)
    - [2. `preprocess_data()`](#2-preprocess_data)
  - [Example Usage](#example-usage-3)
- [`Integrator` Class](#integrator-class)
  - [Overview](#overview-4)
  - [Public Methods](#public-methods-4)
    - [1. `initialize()`](#1-initialize-3)
    - [2. `integrate_data()`](#2-integrate_data)
  - [Example Usage](#example-usage-4)
- [`Clusterer` Class](#clusterer-class)
  - [Overview](#overview-5)
  - [Public Methods](#public-methods-5)
    - [1. `initialize()`](#1-initialize-4)
    - [2. `run_clustering()`](#2-run_clustering)
    - [3. `calc_silhouette_scores()`](#3-calc_silhouette_scores)
    - [4. `set_best_clusters()`](#4-set_best_clusters)
    - [5. `find_top_genes()`](#5-find_top_genes)
    - [6. `find_top_regulators()`](#6-find_top_regulators)
  - [Example Usage](#example-usage-5)
- [`Plotter` Class](#plotter-class)
  - [Overview](#overview-6)
  - [Public Methods](#public-methods-6)
    - [1. `initialize()`](#1-initialize-5)
    - [2. `plot_violin()`](#2-plot_violin)
    - [3. `plot_silhouette_scores()`](#3-plot_silhouette_scores)
    - [4. `plot_umap_clusters()`](#4-plot_umap_clusters)
    - [5. `plot_umap_with_labels()`](#5-plot_umap_with_labels)
    - [6. `plot_gene_heatmap()`](#6-plot_gene_heatmap)
    - [7. `plot_cluster_freq_by()`](#7-plot_cluster_freq_by)
  - [Example Usage](#example-usage-6)
- [`MetacellGenerator` Class](#metacellgenerator-class)
  - [Overview](#overview-7)
  - [Public Methods](#public-methods-7)
    - [1. `initialize()`](#1-initialize-6)
    - [2. `generate_metacell_matrices()`](#2-generate_metacell_matrices)
    - [3. `generate_network_groups()`](#3-generate_network_groups)
  - [Example Usage](#example-usage-7)
- [`Runner` Class](#runner-class)
  - [Overview](#overview-8)
  - [Public Methods](#public-methods-8)
    - [1. `initialize()`](#1-initialize-7)
    - [2. `run_aracne()`](#2-run_aracne)
    - [3. `run_viper()`](#3-run_viper)
  - [Example Usage](#example-usage-8)
- [`TableGenerator` Class](#tablegenerator-class)
  - [Overview](#overview-9)
  - [Public Methods](#public-methods-9)
    - [1. `initialize()`](#1-initialize-8)
    - [2. `generate_cell_count_summary()`](#2-generate_cell_count_summary)
  - [Example Usage](#example-usage-9)
- [Functions](#functions)
  - [`write_aracne_input()`](#write_aracne_input)
  - [`build_regulons()`](#build_regulons)
  - [`viper_signature()`](#viper_signature)
  - [`run_metaviper()`](#run_metaviper)
  - [`silhouette_scores()`](#silhouette_scores)
  - [`orient_pca()`](#orient_pca)

For any additional questions or contributions, please refer to the repository’s [README.md](./README.md) or open an issue/pull request on GitHub.

All classes below are exported by the PISCES package: load them with `library(PISCES)`. The bundled regulator lists are returned by `regulator_files()`, and the workflow script is installed as `system.file("scripts", "main_workflow.R", package = "PISCES")`. The steps the `Runner` and the `Clusterer` run are also exported as [functions](#functions), which the classes call.

# `Utils` Class

The **`Utils`** class provides a set of utility methods that perform various common tasks within the analysis pipeline. Most of these tasks revolve around directory setup, path checking, and data manipulation (like generating distance matrices). 

---

## Overview

- **Author**: *Luka Jovanovic / Obradović Lab / Columbia University*
- **Created**: *January, 2025*
- **Dependencies**: `R6`, `stats`, `utils`

The `Utils` class is built on the R6 OOP system. An instance of this class is typically created only once at the beginning of the pipeline to initialize paths for subsequent modules and perform sanity checks on user-defined paths. However, you are free to instantiate it any time you need its functionality.

---

## Public Methods

### 1. `init()`

**Description**  
Initializes key directories for plotting, ARACNe, and VIPER output, ensuring they exist. Also checks if certain critical user-defined paths (like the base data path and ARACNe binary) exist.

**Usage**  
```r
utils$init(
  base_data_path,
  base_output_path,
  aracne_binary_path,
  regulator_dir_path
)
```

**Arguments**  
- `base_data_path`  
  A **character** string specifying the path where the raw data files or patient directories are located.  
  *Example:* `"/home/user/scRNAseq_data"`

- `base_output_path`  
  A **character** string specifying where you want to write all output files and folders.  
  *Example:* `"/home/user/output"`

- `aracne_binary_path`  
  A **character** string specifying the path to the ARACNe3 binary executable.  
  *Example:* `"/home/user/bin/ARACNe3_app_release"`

- `regulator_dir_path`  
  A **character** string specifying the path to the directory containing regulator .txt files.  
  *Example:* `"/home/user/regulators/human_hugo"`

**Details**  
1. Constructs subdirectories under `base_output_path`:
   - `plots`
   - `plots/reclustered_viper_plots`
   - `aracne_results`
   - `viper_results`
2. Calls [`create_directories()`](#4-create_directories) to ensure these directories exist.
3. Calls [`do_paths_exist()`](#3-do_paths_exist) to verify that `base_data_path`, `base_output_path`, `aracne_binary_path`, and `regulator_dir_path` are valid paths on the file system.

**Value / Return**  
Returns a **named list** with the following paths:
```r
list(
  plot_output_path = "path/to/plots",
  plot_viper_output_path = "path/to/plots/reclustered_viper_plots",
  aracne_output_path = "path/to/aracne_results",
  viper_output_path = "path/to/viper_results"
)
```

**Side Effects**  
- Creates directories if they do not exist.  
- Throws an error if any required path does not exist.

---

### 2. `compute_distance_matrix()`

**Description**  
Computes a **distance matrix** from a given data matrix using **1 - Pearson correlation**. This is useful in hierarchical clustering or other methods that require a distance measure rather than a similarity measure.

**Usage**  
```r
utils$compute_distance_matrix(dat_mat)
```

**Arguments**  
- `dat_mat`  
  A **matrix** (or a data frame that can be coerced to a matrix) containing gene expression or other numerical data. Rows typically represent genes (features), and columns represent samples (cells or metacells).  
  *Example:* A 10000 (genes) x 500 (samples) matrix.

**Details**  
1. If `dat_mat` is not already a matrix, it is converted via `as.matrix(dat_mat)`.  
2. The function computes the Pearson correlation matrix using `cor(dat_mat, method = "pearson")`.  
3. It then transforms this correlation matrix into a distance matrix by doing `1 - correlation`.  
4. Finally, it wraps the resulting distance values in a `dist` object (as provided by base R).

**Value / Return**  
An object of class **`dist`** suitable for clustering functions like `hclust()` or for use in other dimensionality reduction or clustering workflows.

---

### 3. `do_paths_exist()`

**Description**  
Verifies that a set of paths exist on the local file system. If any path does not exist, the method prints a message and **stops** execution with an error.

**Usage**  
```r
utils$do_paths_exist(paths)
```

**Arguments**  
- `paths`  
  A **character vector** of file/directory paths to be checked.  
  *Example:* `c("/path/to/data", "/path/to/ARACNe3_app_release", "/some/other/path")`

**Details**  
1. Each path in `paths` is normalized using `normalizePath()`, handling different OS path separators.  
2. Checks each path using `file.exists()`.  
3. Collects and prints any non-existent paths.  
4. If at least one path does not exist, the function calls `stop()`—halting execution with an error message.

**Value / Return**  
A **character vector** of non-existent paths. In most usage scenarios, this vector will be empty (and the function will continue silently). However, if non-existent paths are found, the function will raise an error instead of returning.

**Side Effects**  
- Throws an error if any path fails to exist, thus halting the pipeline until the user corrects the input paths.

---

### 4. `create_directories()`

**Description**  
Ensures that a list of directories all exist. If a directory does not exist, it is created (recursively if necessary).

**Usage**  
```r
utils$create_directories(dir_paths)
```

**Arguments**  
- `dir_paths`  
  A **character vector** specifying one or more directories to create if they do not already exist.  
  *Example:* `c("/home/user/output/plots", "/home/user/output/aracne_results")`

**Details**  
1. Iterates over each directory path in `dir_paths`.  
2. Uses `dir.exists()` to check if the directory is present.  
3. If it is missing, calls `dir.create(dir_path, recursive = TRUE)` to create it (and any missing parent directories) automatically.

**Value / Return**  
None (invisibly returns `NULL`). This is a utility method and is primarily invoked for its side effects.

**Side Effects**  
- Creates new directories on the file system.

---

### 5. `check_whole_number()`

**Description**  
Validates that an argument is a single whole number no smaller than a given minimum, and stops with an informative error otherwise. `MetacellGenerator` and `Runner` use it to check counts such as `sub_size`, `threads`, `seed` and `num_subnets`.

**Usage**  
```r
utils$check_whole_number(value, name, minimum = 1)
```

**Arguments**  
- `value`  
  The value to check.  
- `name`  
  A **character** string naming the argument, used in the error message.  
- `minimum`  
  The smallest accepted value. Defaults to `1`.

**Value / Return**  
None. Called for its check.

**Side Effects**  
- Stops with an error such as ``"`num_subnets` must be a single whole number >= 1."`` if the check fails.

---

## Example Usage

```r
# ---------------------------------------------------------------
# Example: Initializing the pipeline using the Utils class
# ---------------------------------------------------------------

# 1. Instantiate the Utils class
utils <- Utils$new()

# 2. Define necessary paths
base_data_path     <- "/path/to/data"
base_output_path   <- "/path/to/output"
aracne_binary_path <- "/path/to/ARACNe3_app_release"
regulator_dir_path <- "/path/to/regulators"

# 3. Initialize paths, which creates the required output subdirectories
paths <- utils$init(
  base_data_path,
  base_output_path,
  aracne_binary_path,
  regulator_dir_path
)
# 'paths' is a list containing subdirectory paths for plots, ARACNe, etc.

# 4. Compute a distance matrix from a sample matrix
dummy_matrix <- matrix(rnorm(1000), nrow = 100)  # 100 genes x 10 samples
distance_mat <- utils$compute_distance_matrix(dummy_matrix)
# 'distance_mat' is now a dist object

# 5. Check if certain paths exist
tryCatch({
  utils$do_paths_exist(c(base_data_path, "/some/random/nonexistent/path"))
}, error = function(e) {
  message("Caught error (as expected): ", e$message)
})

# 6. (Manually) create any additional directories you might need
utils$create_directories(c("/home/user/output/additional_plots"))

# 7. Optionally, clean up
rm(utils)
```
[Back to Table of Contents](#table-of-contents)


# `Converter` Class

The **`Converter`** class enables users to transform non-Read10X single-cell RNA-seq data into a format compatible with the Read10X workflow. Its main function is converting ENSEMBL IDs into gene symbols (HUGO), allowing downstream analysis tools (e.g., Seurat) to recognize and work with consistent feature names.

## Overview

- **Author**: *Luka Jovanovic / Obradović Lab / Columbia University*
- **Created**: *January, 2025* 
- **Dependencies**: `R6`, `AnnotationDbi`, `org.Hs.eg.db`, `tools`  

An instance of `Converter` is typically needed only if you have non-Read10X data. It scans `.rds` files within a specified directory (`base_data_path`), attempts to convert ENSEMBL IDs to gene symbols, and then saves the processed data back as `.rds`.

---

## Public Methods

### 1. `initialize()`

**Description**  
Constructor method that stores the `base_data_path` for your data directory. This path is used when scanning for `.rds` files to convert.

**Usage**  
```r
converter <- Converter$new(base_data_path)
```

### 2. `convert_ensembl_to_gene_names()`

**Description**  
Converts ENSEMBL IDs to gene symbols (HUGO) for **all `.rds` files** located in `base_data_path`. This is particularly useful if you have single-cell data saved with ENSEMBL IDs as row names, and you need to switch to readable gene symbols for downstream tools (e.g., Seurat).

**Usage**  
```r
converter$convert_ensembl_to_gene_names()
```

**Arguments**  
_None._  

**Details**  
1. **Scan for `.rds` files** in `base_data_path`:  
   - Gathers all file paths ending with the `.rds` extension.  
2. **Attempt to read** each file using `readRDS()`.  
3. **Extract gene expression** data from the object—assumed to be in `@assayData$exprs`.  
4. **Convert ENSEMBL IDs** to gene symbols using `org.Hs.eg.db`. Rows without a corresponding SYMBOL entry are excluded.  
5. **Save the modified data** back to an `.rds` file (overwriting the original, or creating a new file with the same name).  
6. If any file fails to process (due to a malformed `.rds` or unexpected structure), the method prints a message and raises an error via `stop()`.

**Value / Return**  
- **None**. This method primarily operates by writing updated `.rds` files to disk, returning invisibly.

**Side Effects**  
- Replaces or overwrites `.rds` files with new versions containing gene symbols as row names.  
- Terminates execution (`stop()`) if any file fails to process, preventing silent errors in the pipeline.

---

## Example Usage

```r
# ---------------------------------------------------------------
# Example: Converting ENSEMBL IDs to Gene Symbols
# ---------------------------------------------------------------

# 1. Instantiate the Converter with your base data path
converter <- Converter$new("/path/to/non_read10x_data")

# 2. Run the conversion process
#    This scans .rds files in /path/to/non_read10x_data, 
#    converts ENSEMBL IDs to gene symbols, and saves
#    updated files back to the same directory.
converter$convert_ensembl_to_gene_names()

# 3. Optionally, remove or reassign the converter object
rm(converter)
```
[Back to Table of Contents](#table-of-contents)


# `Loader` Class

The **`Loader`** class is responsible for loading patient data from one or more directories, constructing Seurat objects, and attaching relevant metadata. It automates the process of reading in multiple patients’ data, whether you have it as `.rds` files or from 10X feature-barcode matrices.

## Overview

- **Author**: *Luka Jovanovic / Obradović Lab / Columbia University*  
- **Created**: *January, 2025*  
- **Dependencies**: `R6`, `Seurat`  

The `Loader` class can handle two main data-loading scenarios:  
1. **`.rds` files** (which might already be partially processed).  
2. **Feature-barcode matrices** in the standard 10X format.

Each loaded dataset becomes a Seurat object. Patient metadata is automatically attached as object metadata.

---

## Public Methods

### 1. `initialize()`

**Description**  
Constructs a new `Loader` object. Stores a reference to your patient list and the base/relative paths for data so it can seamlessly locate patient files or directories.

**Usage**  
```r
loader <- Loader$new(
  patients,
  base_data_path,
  patient_data_path
)
```

**Arguments**  
- `patients`  
  A **list** of patient metadata. Each element is typically a named list or a small dictionary containing fields like `id`, `type`, etc.  
  *Example:*  
  ```r
  list(
    list(id = "Patient1", type = "Early"),
    list(id = "Patient2", type = "Late")
  )
  ```

- `base_data_path`  
  A **character** string specifying the path that contains patient directories (or `.rds` files).  
  *Example:* `"/home/user/scRNAseq_data"`

- `patient_data_path`  
  A **character** string specifying the **relative** path, within each patient’s folder, that leads to the feature-barcode matrix directory if you’re using 10X data.  
  *Example:* `"outs/filtered_feature_bc_matrix"`

**Details**  
1. **Stores** the `patients`, `base_data_path`, and `patient_data_path` internally for use by other methods (particularly `load_data()`).  
2. **Does not** immediately load any data. That step happens when you call `load_data()`.

**Value / Return**  
- Returns a **`Loader`** object (invisibly) that can then be used to load data in subsequent method calls.

**Side Effects**  
- None at this stage. No data is actually read until `load_data()` is invoked.

---

### 2. `load_data()`

**Description**  
Iterates over each patient entry in `patients`, checks for an `.rds` file named `"<patient_id>.rds"` in `base_data_path`, and if found, loads that as a Seurat object. Otherwise, it tries to load the standard 10X feature-barcode matrix under `[base_data_path]/[patient_id]/[patient_data_path]`. In either case, the method then attaches all patient metadata to the Seurat object.

**Usage**  
```r
patient_seurat_list <- loader$load_data()
```

**Arguments**  
_None._ (This method uses arguments from the class fields set during `initialize()`.)

**Details**  
1. **Scans** the `base_data_path` for each patient’s ID to see if a corresponding `<ID>.rds` file exists.  
2. If the `.rds` file is found, it loads the data via a private helper `load_rds_file()`. Otherwise, it uses `Read10X()` (by default) from the directory `[patient_id]/[patient_data_path]`.  
3. **Creates** a Seurat object with a minimal filter (e.g., `min.features = 200`, `min.cells = 50`) to remove very sparse cells.  
4. **Renames** the cells with `add.cell.id = patient$id`.  
5. **Attaches** each key-value pair in the patient metadata list (e.g., `type`, `id`, etc.) to the Seurat object’s metadata.  
6. **Returns** a list containing one Seurat object per patient.

**Value / Return**  
- A **list** of Seurat objects, each corresponding to a patient.  
- Each object has the raw counts or expression data loaded and the relevant metadata fields attached.

**Side Effects**  
- Prints status messages (e.g., “Loading patient: XYZ”) unless suppressed.  
- If any patient data fails to load, the method **stops** with an error.  
- On successful completion, you have a ready-to-use list of Seurat objects for immediate downstream analysis.

---

## Example Usage

```r
# ---------------------------------------------------------------
# Example: Loading multiple patients' data into Seurat objects
# ---------------------------------------------------------------

# 1. Define your patient metadata
patients <- list(
  list(id = "Patient1", type = "Early"),
  list(id = "Patient2", type = "Late")
)

# 2. Instantiate the Loader
loader <- Loader$new(
  patients = patients,
  base_data_path = "/path/to/data",
  patient_data_path = "outs/filtered_feature_bc_matrix"
)

# 3. Load data for each patient
patient_seurat_list <- loader$load_data()

# Now you can explore or combine these Seurat objects.
# For instance:
# patient_seurat_list[[1]]  # Seurat object for Patient1
# patient_seurat_list[[2]]  # Seurat object for Patient2

# 4. Clean up or keep the loader in your workspace
rm(loader)
```
[Back to Table of Contents](#table-of-contents)


# `Preprocessor` Class

The **`Preprocessor`** class handles a series of common data-cleaning and normalization steps on a list of Seurat objects. Its workflow includes:

1. Calculating mitochondrial gene percentages per cell.
2. Filtering cells by mitochondrial gene content and total RNA count.
3. Pooling samples too small to normalize and integrate on their own.
4. Normalizing data with **SCTransform**.
5. Annotating cells using the **SingleR** approach with a blueprint-encode reference.

## Overview

- **Author**: *Luka Jovanovic / Obradović Lab / Columbia University*  
- **Created**: *January, 2025*  
- **Dependencies**: `R6`, `Seurat`, `SingleR`, `celldex`

A typical usage scenario involves providing one or more Seurat objects (e.g., from multiple patients) with varying quality or coverage. The `Preprocessor` methods then unify and clean the data, returning improved Seurat objects ready for downstream analysis.

---

## Public Methods

### 1. `initialize()`

**Description**  
Constructs a new `Preprocessor` object, storing references to your Seurat objects as well as user-defined thresholds for filtering.

**Usage**  
```r
preprocessor <- Preprocessor$new(
  seurat_list,
  mt_threshold = 25,
  min_rna = 1000,
  max_rna = 15000,
  verbose = FALSE,
  do_filter = TRUE,
  conserve_memory = FALSE,
  variable_features_n = 16000,
  sct_min_cells = 0,
  min_sample_cells = 100
)
```

**Arguments**  
- `seurat_list`  
  A **list of Seurat objects** to preprocess. Typically, these objects come from an earlier data-loading step.  
  *Example:*  
  ```r
  list(
    SeuratObject_patient1,
    SeuratObject_patient2
  )
  ```
- `mt_threshold`  
  A **numeric** threshold (as a percentage) for mitochondrial gene content. Cells are kept only if `percent.mt` is below this value. Defaults to `25`.
- `min_rna`  
  A **numeric**: cells are kept only if `nCount_RNA` is above this value. Defaults to `1000`.
- `max_rna`  
  A **numeric**: cells are kept only if `nCount_RNA` is below this value. Defaults to `15000`.
- `verbose`  
  A **logical** indicating whether to print detailed log messages. Defaults to `FALSE`.
- `do_filter`  
  A **logical**: apply the cell filter above. Set `FALSE` for input that was already quality-filtered; `percent.mt` is still computed (SCTransform regresses it out), and SCTransform and SingleR still run. Defaults to `TRUE`.
- `conserve_memory`  
  Passed to `SCTransform(conserve.memory = )`. With `TRUE`, Seurat keeps residuals only for each sample's variable genes, which shrinks the gene space shared across samples at integration. Defaults to `FALSE`.
- `variable_features_n`  
  Passed to `SCTransform(variable.features.n = )`: the number of variable genes per sample, from which integration features are selected. Defaults to `16000`.
- `sct_min_cells`  
  Passed to `SCTransform(min_cells = )`: genes detected in fewer cells of a sample are dropped from that sample's SCT model. Defaults to `0` (no per-sample gene filter, so all samples keep the same genes).
- `min_sample_cells`  
  A **numeric**: samples with at most this many cells after filtering are pooled into one sample before normalization (its `id` becomes `"pooled_small_samples"`; each cell's original `id` is kept in `orig_sample`). If the pool itself has at most this many cells and other samples remain, it is merged into the smallest remaining sample, which keeps its `id`. Set to `0` to disable. Defaults to `100`. A sample in which no cell passes the filters is dropped; if no sample remains, preprocessing stops.

**Details**  
1. **Instantiates** a `Preprocessor` object with all user-defined thresholds.  
2. **Retrieves** blueprint-encode reference data from `celldex::BlueprintEncodeData()` for SingleR-based annotation (downloaded on first use).

**Value / Return**  
- A **`Preprocessor`** object used to call `preprocess_data()`.

**Side Effects**  
- None immediately. The actual preprocessing occurs in `preprocess_data()`.

---

### 2. `preprocess_data()`

**Description**  
Performs the entire preprocessing workflow on each Seurat object in `seurat_list`, including:

1. Calculating `percent.mt` (mitochondrial gene percentage).
2. Filtering cells by `percent.mt`, `nCount_RNA` minimum/maximum (unless `do_filter = FALSE`).
3. Pooling small samples (`min_sample_cells`).
4. Running **SCTransform** for normalization.
5. Annotating cells using **SingleR** with the blueprint-encode reference.

**Usage**  
```r
processed_seurat_list <- preprocessor$preprocess_data()
```

**Arguments**  
_None._ (Uses the fields set in `initialize()`.)

**Details**  
1. **Iterates** over each Seurat object in `seurat_list`.  
2. **Calculates** mitochondrial gene percentages (`percent.mt`, genes starting with `MT-`).  
3. **Filters** cells (if `do_filter`): keeps cells with `percent.mt < mt_threshold` and `min_rna < nCount_RNA < max_rna`.  
4. **Drops** samples left empty and **pools** samples with at most `min_sample_cells` cells (see `min_sample_cells`), so the returned list can be shorter than the input.  
5. **Normalizes** each object with `SCTransform()` (residuals for all genes, `return.only.var.genes = FALSE`), regressing out `nCount_RNA` and `percent.mt`. SCTransform fits its model with `glmGamPoi`, which PISCES installs as a dependency.  
6. **Annotates** each cell with SingleR (on the SCT counts) against the Blueprint/ENCODE main labels: `blueprint_labels` holds the predicted label and `blueprint_pruned_labels` SingleR's pruned label (`NA` where the assignment is low-confidence).  
7. Returns the updated list of Seurat objects, each now containing additional metadata.

**Value / Return**  
- A **list** of **preprocessed** Seurat objects, each with an `SCT` assay and new metadata fields (`percent.mt`, `orig_sample`, `blueprint_labels`, `blueprint_pruned_labels`).

**Side Effects**  
- Prints a message per sample with the number of cells removed by the filter, and one when samples are pooled.  
- Raises an error (via `stop()`) naming the sample if normalization or annotation fails for any sample.

---

## Example Usage

```r
# ---------------------------------------------------------------
# Example: Preprocessing a list of Seurat objects
# ---------------------------------------------------------------

# Suppose we already have a list of Seurat objects (patient_seurat_list):
# patient_seurat_list <- list(seurat_obj_1, seurat_obj_2, ...)

# 1. Instantiate the Preprocessor with desired thresholds
preprocessor <- Preprocessor$new(
  seurat_list = patient_seurat_list,
  mt_threshold = 25,   # Drop cells with > 25% mt genes
  min_rna = 1000,      # Retain cells with >= 1000 RNA counts
  max_rna = 15000,     # Retain cells with <= 15000 RNA counts
  verbose = TRUE       # Print detailed logs
)

# 2. Run the preprocessing pipeline
processed_list <- preprocessor$preprocess_data()

# 3. Each element in 'processed_list' is a fully preprocessed Seurat object,
#    ready for downstream steps (integration, clustering, etc.)
# processed_list[[1]]
# processed_list[[2]]

# 4. Cleanup or keep the preprocessor for reference
rm(preprocessor)
```
[Back to Table of Contents](#table-of-contents)


# `Integrator` Class

The **`Integrator`** class handles the important task of combining multiple Seurat objects into a single, integrated dataset. It supports two primary methods for integration:

1. **Seurat-based Integration** (SCT-based workflow).
2. **FastMNN** (via **batchelor** and **SeuratWrappers**).

## Overview

- **Author**: *Luka Jovanovic / Obradović Lab / Columbia University*  
- **Created**: *January, 2025*  
- **Dependencies**: `R6`, `Seurat`, `SeuratWrappers`, `batchelor`

A typical usage scenario is to bring together multiple batches or patient datasets, correct for batch effects, and create a more cohesive representation of the combined data. The choice between “seurat” and “fastMNN” integration methods can depend on user preference or performance considerations.

---

## Public Methods

### 1. `initialize()`

**Description**  
Constructs a new `Integrator` object. Users can control the integration approach—either **Seurat** or **fastMNN**—and specify key parameters like the number of features to use or the reference dataset index (for Seurat-based integration).

**Usage**  
```r
integrator <- Integrator$new(
  seurat_list,
  nfeatures = 4000,
  reference = 1,
  integration_type = "seurat",
  verbose = FALSE
)
```

**Arguments**  
- `seurat_list`  
  A **list** of Seurat objects that will be integrated.  
  *Example:*  
  ```r
  list(
    SeuratObject_patient1,
    SeuratObject_patient2,
    ...
  )
  ```
- `nfeatures`  
  A **numeric** specifying how many variable features to select for integration. Defaults to `4000`.
- `reference`  
  A **numeric** index (e.g., `1`, `2`) indicating which Seurat object should serve as the reference dataset when running Seurat-based integration. Defaults to `1`.
- `integration_type`  
  A **character** string specifying the integration method—either `"seurat"` or `"fastMNN"`. Defaults to `"seurat"`.
- `verbose`  
  A **logical** indicating whether to print detailed messages during integration. Defaults to `FALSE`.

**Details**  
- **Initialization** merely captures these parameters; the actual integration is triggered when you call `integrate_data()`.
- The choice of `reference` is relevant **only** if `integration_type` is `"seurat"`.
- If `integration_type` is `"fastMNN"`, the `reference` argument is ignored.

**Value / Return**  
A configured **`Integrator`** object.

**Side Effects**  
_None._ No integration is performed during object instantiation.

---

### 2. `integrate_data()`

**Description**  
Executes the integration process on the provided list of Seurat objects using one of the two available methods: **Seurat SCT-based** or **fastMNN**. Returns a single integrated Seurat object.

**Usage**  
```r
integrated_seurat <- integrator$integrate_data()
```

**Arguments**  
_None._ (This method relies on class fields specified at initialization.)

**Details**  
1. **Single sample**: if `seurat_list` holds one object (e.g. after the Preprocessor pooled every sample into one), there is nothing to integrate. The object is returned with `DefaultAssay` set to `"SCT"` and its variable features cut to the top `nfeatures`; `integration_type` is not used.  
2. Otherwise, **checks** the selected `integration_type`:
   - If `"seurat"`, runs a **Seurat-based** integration workflow:
     1. **SelectIntegrationFeatures** to find `nfeatures` integration features.  
     2. **PrepSCTIntegration** and `RunPCA` on each object.  
     3. **FindIntegrationAnchors** using `rpca` reduction (`dims = 1:30`, `k.anchor = 20`, `reference`).  
     4. **IntegrateData** (`dims = 1:30`) to produce a merged Seurat object with an `integrated` assay. It starts with `k.weight = 100`; if Seurat stops because too few anchor cells support that value and names a smaller usable one, integration is retried with that value (logged; a later merge step can lower it again), down to a minimum of 10. If even that is too high, it stops and suggests pooling small samples with a larger `min_sample_cells` in `Preprocessor$new()`.  
   - If `"fastMNN"`, log-normalizes the RNA assay of each object, selects `nfeatures` variable features, and runs `RunFastMNN()`. The result's default assay is the scaled `mnn.reconstructed` assay (all its features variable); clustering is left to the `Clusterer`, as for the Seurat method. The SCT assay is left unchanged.  
   - If neither, raises an error.  
3. **Returns** the integrated Seurat object, which you can then further analyze (e.g., run UMAP, clustering, differential expression, etc.).

**Value / Return**  
A **Seurat object** containing the integrated assay (or, for a single sample, the SCT assay) and metadata.

**Side Effects**  
- Prints messages about the progress if `verbose = TRUE`.  
- Raises an error (`stop()`) if an unsupported integration method is selected, or (Seurat integration) if a sample has no RNA counts.

---

## Example Usage

```r
# ---------------------------------------------------------------
# Example: Integrating multiple Seurat objects
# ---------------------------------------------------------------

# 1. Suppose we already have a list of preprocessed Seurat objects
#    from different patients/batches
preprocessed_seurat_list <- list(
  seurat_obj_batch1,
  seurat_obj_batch2,
  ...
)

# 2. Instantiate the Integrator for a Seurat-based integration
integrator <- Integrator$new(
  seurat_list = preprocessed_seurat_list,
  nfeatures = 3000,            # e.g., select 3000 features
  reference = 1,               # Use the first object as reference
  integration_type = "seurat", # alternatively, fastMNN by setting
  verbose = TRUE
)

# 3. Integrate the data
integrated_seurat <- integrator$integrate_data()

rm(integrator)
```
[Back to Table of Contents](#table-of-contents)


# `Clusterer` Class

The **`Clusterer`** class facilitates clustering operations on integrated Seurat objects. It allows you to:

1. Run dimensionality reductions (PCA, UMAP).
2. Perform neighbor finding and Louvain clustering across multiple resolutions.
3. Identify an optimal clustering resolution via silhouette scores.
4. Assign “best” clusters to the Seurat object.
5. Detect top marker genes for each cluster, or top regulators for clusters of VIPER activity.

## Overview

- **Author**: *Luka Jovanovic / Obradović Lab / Columbia University*  
- **Created**: *January, 2025*  
- **Dependencies**: `R6`, `Seurat`, `dplyr`, `cluster`, `pheatmap`, `Hmisc`, `plyr`, `ggplot2`, `scales`

The `Clusterer` computes silhouette scores with [`silhouette_scores()`](#silhouette_scores) and fixes the signs of its principal components with [`orient_pca()`](#orient_pca). It’s typically used after data integration to examine different granularity levels of clusters and to identify biologically relevant groupings.

---

## Public Methods

### 1. `initialize()`

**Description**  
Sets up a `Clusterer` object with a target Seurat object, verbosity settings, a range of resolutions to test, the PCA dimensions to use in clustering, and a random seed.

**Usage**  
```r
clusterer <- Clusterer$new(
  seurat_obj,
  verbose = FALSE,
  resolutions = seq(0.1, 1, by = 0.1),
  dims = 1:50,
  seed = 1234
)
```

**Arguments**  
- `seurat_obj`  
  A **Seurat** object containing integrated single-cell data.  
  *Example:*  
  ```r
  integrated_seurat
  ```
- `verbose`  
  A **logical** indicating whether to print detailed progress messages. Defaults to `FALSE`.
- `resolutions`  
  A **numeric vector** of possible resolution values for **Louvain clustering**. Defaults to `seq(0.1, 1, by = 0.1)`.
- `dims`  
  A **numeric vector** specifying which PCA dimensions to use (for example, `1:30` to use the first 30 PCs). Defaults to `1:50`. `run_clustering()` drops dimensions beyond the number of components PCA returns.
- `seed`  
  A **numeric** RNG seed, set at the start of `run_clustering()` and of `calc_silhouette_scores()` (whose subsampling of cells is random) and used as the `random.seed` of `find_top_regulators()`, so the chosen resolution and markers are reproducible. Defaults to `1234`.

**Details**  
- Storing multiple resolutions lets you evaluate different cluster granularities via **silhouette scores** and pick the best resolution automatically.

**Value / Return**  
- A **`Clusterer`** object ready to run the clustering pipeline on your `seurat_obj`.

**Side Effects**  
_None at this stage. Actual clustering occurs in `run_clustering()`._

---

### 2. `run_clustering()`

**Description**  
Executes a standard clustering workflow on the Seurat object. It runs **PCA**, **UMAP**, identifies neighbors, and then runs Louvain clustering at each specified resolution.

**Usage**  
```r
clustered_seurat <- clusterer$run_clustering()
```

**Arguments**  
_None._ (Uses the fields in `initialize()`.)

**Details**  
1. **RunPCA** using the variable features, then [`orient_pca()`](#orient_pca): each principal component is multiplied by -1 where needed so that its largest loading in absolute value is positive. A PC's sign is arbitrary, the sign irlba returns can change with rounding (for example with the number of BLAS threads), and the silhouette distance depends on it; orienting makes it deterministic. Neighbors, clusters and UMAP do not depend on the signs.  
2. **RunUMAP** to embed the data into a 2D space for visualization.  
3. **FindNeighbors** on the PCA embeddings (dimensions set in `dims`).  
4. **FindClusters** (Louvain, `algorithm = 1`) across all `resolutions`, assigning each cell to multiple cluster columns in the Seurat object’s metadata, named `<DefaultAssay>_snn_res.<resolution>` (e.g., `integrated_snn_res.0.1`, `integrated_snn_res.0.2`, etc.).

**Value / Return**  
- The **Seurat object** (same as `self$seurat_obj`), updated with:
  - PCA embeddings (`seurat_obj@reductions$pca`).
  - UMAP embeddings (`seurat_obj@reductions$umap`).
  - Neighbor graph.
  - Clustering results for each tested resolution.

**Side Effects**  
- Mutates `self$seurat_obj` in place with new dimensional reductions and cluster assignments.

---

### 3. `calc_silhouette_scores()`

**Description**  
Evaluates how well each resolution separates cells into clusters by computing **silhouette scores** across the tested resolutions (e.g., `0.1`, `0.2`, ... , `1`). Repeated subsampling of cells ensures a robust score estimate.

**Usage**  
```r
sil_results <- clusterer$calc_silhouette_scores()
best_res <- sil_results$best_resolution
mean_scores <- sil_results$mean_scores
sd_scores <- sil_results$sd_scores
```

**Arguments**  
_None._ (Uses the resolutions from initialization and the PCA dimensions via `self$dims`.)

**Details**  
1. Sets the RNG seed (`seed`).  
2. Extracts the cluster assignments for each resolution (the `<DefaultAssay>_snn_res.*` columns; stops if there are none).  
3. Scores them with [`silhouette_scores()`](#silhouette_scores) on the PCA embeddings (dimensions `dims`): for each resolution, 100 times, 1,000 cells (all if fewer) are drawn at random, the distance between two cells is **1 - Pearson correlation** of their PC coordinates, and the silhouette widths of the drawn cells are averaged (0 if they all share one cluster).  
4. Aggregates into mean ± SD silhouette scores, returning:
   - **`best_resolution`**: the resolution with the highest mean silhouette (the highest such resolution if tied).  
   - **`mean_scores`** and **`sd_scores`**: unnamed vectors, in the order of `resolutions`.

**Value / Return**  
A **list** with elements:
- `best_resolution`  
- `mean_scores`  
- `sd_scores`

**Side Effects**  
- None, aside from printing progress if `verbose` is on.

---

### 4. `set_best_clusters()`

**Description**  
Assigns a single “best” resolution as the **active identity** in the Seurat object, making it easier to refer to or plot a single cluster solution.

**Usage**  
```r
seurat_obj <- clusterer$set_best_clusters(best_resolution)
```

**Arguments**  
- `best_resolution`  
  A **numeric** indicating which resolution to select. Typically, you supply the `best_resolution` from `calc_silhouette_scores()`.

**Details**  
1. Looks up the metadata column `<DefaultAssay>_snn_res.<best_resolution>` (e.g., `integrated_snn_res.0.3`); stops, listing the available columns, if it does not exist.  
2. Moves that column to `seurat_clusters` for standard usage in Seurat.  
3. Sets **`Idents`** to the same cluster IDs.

**Value / Return**  
- The updated **Seurat object**, with the chosen resolution set as the main clustering identity.

**Side Effects**  
- Overrides the `seurat_clusters` column in your Seurat object metadata.

---

### 5. `find_top_genes()`

**Description**  
Identifies the top marker genes for each cluster by performing a simple log fold-change analysis between each cluster and all other cells. Useful for quick inspection of distinctive genes in each cluster.

**Usage**  
```r
top_genes_df <- clusterer$find_top_genes(
  assay_name = NULL,
  n_top_genes = 5,
  logfc_threshold = 0.25
)
```

**Arguments**  
- `assay_name`  
  A **character** string specifying which assay to use (e.g., `"SCT"`, `"RNA"`). Defaults to `NULL`, which uses the object's `DefaultAssay` (after Seurat integration, `"integrated"`); pass `"SCT"` explicitly for gene-expression markers, as `main_workflow.R` does.
- `n_top_genes`  
  A **numeric** specifying how many top genes to return for each cluster. Defaults to `5`.
- `logfc_threshold`  
  A **numeric** threshold for the minimum average log2 fold change. Genes must exceed this difference to be considered markers. Defaults to `0.25`.

**Details**  
1. **Extracts** the `scale.data` layer of the specified assay.  
2. **Separates** cells into cluster vs. non-cluster groups for each cluster (the active `Idents`).  
3. **Computes** average logFC for each gene (mean cluster expression minus mean “all other” expression).  
4. **Filters** by `logfc_threshold` and returns the top `n_top_genes` based on the largest logFC.

**Value / Return**  
A **data frame** with columns:
- `gene`
- `cluster`
- `avg_log2FC`

**Side Effects**  
- None. It merely returns a table of candidate marker genes.

---

### 6. `find_top_regulators()`

**Description**  
Finds the top regulators of each cluster when the Clusterer holds VIPER activity (NES) as its default assay, as in Step 7 of `main_workflow.R`. It is the activity counterpart of `find_top_genes()`.

**Usage**  
```r
markers <- clusterer$find_top_regulators(
  n_top_genes = 5,
  max_cells_per_ident = 500,
  assay_name = NULL,
  regulator_classes = NULL
)
top <- markers$top
all <- markers$all
```

**Arguments**  
- `n_top_genes`  
  A **numeric**: regulators kept per cluster (per cluster and class when `regulator_classes` is given). Defaults to `5`.
- `max_cells_per_ident`  
  A **numeric**: cells sampled per cluster for the test (`FindAllMarkers(max.cells.per.ident = )`). Defaults to `500`.
- `assay_name`  
  A **character** assay name. Defaults to `NULL`, which uses the object's `DefaultAssay`.
- `regulator_classes`  
  An optional **named list** of gene vectors, e.g. the regulator lists `list(tfs = ..., cotfs = ..., sig = ..., surface = ...)` read with `readLines()`. When given, each regulator is assigned a class (a gene in several lists takes the first list that contains it; genes in none are `"other"`) and regulators are ranked within each cluster and class, so the large signalling and surface lists do not crowd out transcription factors. Defaults to `NULL` (rank within each cluster only).

**Details**  
1. Runs `FindAllMarkers()` on the `data` layer with `only.pos = TRUE`, `test.use = "t"`, `min.pct = 0`, `logfc.threshold = 0`, a plain mean (`mean.fxn = rowMeans`) and `fc.name = "avg_diff"`, so the effect size is the difference in mean NES between a cluster and all other cells, not a log fold change. `random.seed` is the Clusterer's `seed`.  
2. Stops if no markers are returned (e.g. a single cluster).  
3. Keeps the `n_top_genes` regulators with the largest `avg_diff` per cluster (and class), dropping repeated cluster/regulator pairs.

**Value / Return**  
A **list** with:
- `top`: the selected regulators (columns of `FindAllMarkers()`, including `cluster`, `gene` and `avg_diff`, plus `class` when `regulator_classes` is given).
- `all`: the full marker table (`main_workflow.R` writes it to `viper_cluster_markers.csv`).

**Side Effects**  
- Prints the number of regulators tested and kept.

---

## Example Usage

```r
# ---------------------------------------------------------------
# Example: Clustering an integrated Seurat object
# ---------------------------------------------------------------

# 1. Instantiate the Clusterer
clusterer <- Clusterer$new(
  seurat_obj = integrated_seurat,
  verbose = TRUE,           # Print progress
  resolutions = seq(0.1, 1, 0.1),
  dims = 1:30,              # Use first 30 PCs
  seed = 1234               # Reproducible resolution choice
)

# 2. Run the clustering pipeline
clustered_seurat <- clusterer$run_clustering()

# 3. Calculate silhouette scores and pick best resolution
sil_results <- clusterer$calc_silhouette_scores()
best_res <- sil_results$best_resolution

# 4. Assign best resolution clusters as active identity
integrated_seurat <- clusterer$set_best_clusters(best_res)

# 5. Find top marker genes for each cluster
top_markers <- clusterer$find_top_genes(
  assay_name = "SCT",
  n_top_genes = 5,
  logfc_threshold = 0.25
)

# 6. top_markers now has a row for each cluster’s top genes
head(top_markers)

# 7. Clean up if desired
rm(clusterer)
```
[Back to Table of Contents](#table-of-contents)


# `Plotter` Class

The **`Plotter`** class centralizes various plotting routines for visualizing clustering results from a Seurat object. It can produce:

- Violin plots of gene expression by group,
- Silhouette score diagnostic plots,
- UMAP cluster maps (with refined labeling options),
- Gene heatmaps,
- Cluster frequency comparisons across metadata categories.

## Overview

- **Author**: *Luka Jovanovic / Obradović Lab / Columbia University*  
- **Created**: *January, 2025*  
- **Dependencies**: `R6`, `Seurat`, `ggplot2`, `plyr`, `pheatmap`

By delegating plotting logic to this class, you keep your main workflow scripts more concise. `Plotter` relies on a properly clustered Seurat object and, optionally, a user-defined set of cluster labels to make final figures publication-ready.

---

## Public Methods

### 1. `initialize()`

**Description**  
Constructs a `Plotter` object tied to a specific Seurat object, an output directory for saving plots, and optional cluster labels.

**Usage**  
```r
plotter <- Plotter$new(
  seurat_obj,
  plot_output_path,
  cluster_labels = NULL,
  resolutions = seq(0.1, 1, by = 0.1)
)
```

**Arguments**  
- `seurat_obj`  
  A **Seurat** object containing clustering and dimension-reduction (UMAP) results.  
- `plot_output_path`  
  A **character** specifying where to save generated plots (e.g., `"/path/to/plots"`).  
- `cluster_labels`  
  A **character vector** of labels to assign to clusters (e.g., `c("CD8 T-cell", "B-cell", ...)`).  
  If `NULL`, numeric cluster IDs are used.  
- `resolutions`  
  A **numeric vector** of resolution values used for clustering. Defaults to `seq(0.1, 1, by = 0.1)`.

**Details**  
- This simply stores references. Actual plots are generated by calling the appropriate methods.
- If `cluster_labels` is shorter (or longer) than the number of clusters, warnings may arise and any extra clusters remain unlabeled (or trimmed).

**Value / Return**  
A **`Plotter`** object for generating various cluster-related figures.

**Side Effects**  
_None._ No plots are created until you call the methods below.

---

### 2. `plot_violin()`

**Description**  
Creates a **violin plot** of each feature across a grouping variable, and saves one PNG per feature, `<feature>_violin_plot.png`, to **`plot_output_path`**. Returns the file paths invisibly.

**Usage**  
```r
plotter$plot_violin(
  features = "geneX",
  group_by = "seurat_clusters",
  pt_size = 0
)
```

**Arguments**  
- `features`  
  A **character vector** of features (e.g., gene names) to plot.
- `group_by`  
  A **metadata column** in `seurat_obj` to group cells by (e.g., `"seurat_clusters"`, `"type"`, etc.).
- `pt_size`  
  A **numeric** controlling the overlaid point size. Defaults to `0` (no points).

**Details**  
- Internally uses **`VlnPlot`** from Seurat.
- Saves one PNG file per feature, named `"<feature>_violin_plot.png"`, in the `plot_output_path`.

**Value / Return**  
Invisibly, the paths of the PNG files, one per feature.

**Side Effects**  
- One PNG file per feature is written to **`plot_output_path`**.

---

### 3. `plot_silhouette_scores()`

**Description**  
Visualizes **silhouette scores** (mean ± standard deviation) against multiple resolutions. Highlights the “best” resolution with the highest mean silhouette.

**Usage**  
```r
plotter$plot_silhouette_scores(
  mean_scores,
  sd_scores
)
```

**Arguments**  
- `mean_scores`  
  A **numeric vector** of mean silhouette scores for each resolution.
- `sd_scores`  
  A **numeric vector** of standard deviations corresponding to `mean_scores`.

**Details**  
- Creates an **error-bar** style plot using base graphics (`errbar`) plus a line connecting the mean scores.
- Displays a **legend** with “Best Resolution = X”.
- Saves the result as `silhouette_scores.png`.

**Value / Return**  
_None._ The silhouette scores plot is saved to disk.

**Side Effects**  
- Writes a `silhouette_scores.png` file to `plot_output_path`.

---

### 4. `plot_umap_clusters()`

**Description**  
Draws a **UMAP** layout colored by cluster IDs. Optionally updates cluster labels if you provided `cluster_labels`.

**Usage**  
```r
updated_seurat <- plotter$plot_umap_clusters()
```

**Arguments**  
_None._

**Details**  
1. Checks how many clusters exist vs. how many labels were provided.  
2. Maps cluster IDs to user-specified labels if possible, or appends generic labels (e.g., `"Cluster1"`) if the user labels are insufficient.  
3. **Saves** a file named `umap_clustering_results.png` in `plot_output_path`.

**Value / Return**  
- Returns the **Seurat object** with updated `seurat_clusters` metadata if label remapping occurs.

**Side Effects**  
- Creates a UMAP cluster plot (PNG) on disk.

---

### 5. `plot_umap_with_labels()`

**Description**  
Generates a UMAP plot colored by **refined labels**—an additional metadata column named `"refined_labels"`. This can be helpful after using SingleR or other label-refinement methods.

**Usage**  
```r
plotter$plot_umap_with_labels()
```

**Arguments**  
_None._

**Details**  
1. Calls a private function that sets `refined_labels` to `blueprint_labels`, then to `NA` where SingleR's pruned label is `NA` (low-confidence assignment; `blueprint_pruned_labels`, if present) and for labels with fewer than 50 cells.  
2. Plots a labeled UMAP using `"refined_labels"`.  
3. Saves as `umap_refined_labels.png` in `plot_output_path`.

**Value / Return**  
_None._ The plot is saved to disk.

**Side Effects**  
- **Stops** with an error if `blueprint_labels` is missing.  
- Writes a `umap_refined_labels.png` file.

---

### 6. `plot_gene_heatmap()`

**Description**  
Creates a **heatmap** of selected genes (optionally grouped by cluster). It can also incorporate top genes per cluster, row-wise scaling, and color annotations.

**Usage**  
```r
plotter$plot_gene_heatmap(
  genes,
  genes_by_cluster = TRUE,
  n_top_genes_per_cluster = 5,
  color_palette = NULL,
  scaled = TRUE,
  assay = NULL,
  max_cells = 10000
)
```

**Arguments**  
- `genes`  
  A **character vector** of genes to display in the heatmap.  
- `genes_by_cluster`  
  A **logical** indicating whether to group or annotate genes by cluster membership. Defaults to `TRUE`.  
- `n_top_genes_per_cluster`  
  A **numeric** controlling how many top genes to select for each cluster if `genes_by_cluster` is `TRUE`.  
- `color_palette`  
  A **character vector** of custom colors for cluster annotation. By default, uses `hue_pal` from **`scales`**.  
- `scaled`  
  A **logical** indicating if data is already scaled. If `FALSE`, row-wise z-score scaling is applied within the function.
- `assay`  
  A **character** assay whose `scale.data` layer is plotted. Defaults to `NULL`, which uses the object's `DefaultAssay`; `main_workflow.R` passes `"SCT"` for gene expression, and the VIPER assay is the default after Step 7.
- `max_cells`  
  A **numeric**: at most this many cells (columns) are drawn, sampled at random with a fixed seed so the same object gives the same figure. Defaults to `10000`.

**Details**  
1. Reads the `scale.data` layer of `assay` (stops if it is empty) and keeps the requested genes found there (warning about, and listing, the others; stops if none are found); samples up to `max_cells` cells; z-scores each row if `scaled = FALSE`.  
2. Orders columns by `seurat_clusters`, coloring columns by cluster identity.  
3. Optionally uses a row annotation if `genes_by_cluster` is `TRUE`.  
4. Generates a **pheatmap** with user-defined or auto-generated color palette.  
5. Saves the heatmap to **`gene_heatmap.png`**.

**Value / Return**  
- Returns the **pheatmap object** (invisibly).  
- Also writes the heatmap to disk.

**Side Effects**  
- May issue warnings if some requested genes are not found in the expression matrix.

---

### 7. `plot_cluster_freq_by()`

**Description**  
Visualizes how often clusters appear across different **group_by** categories (e.g., early vs. late patients). Outputs either a **dot plot** or a **box plot**.

**Usage**  
```r
plotter$plot_cluster_freq_by(
  plot_title,
  group_by,
  plot_type = "dot",
  binwidth = 0.01,
  group_levels = NULL
)
```

**Arguments**  
- `plot_title`  
  A **character** string for the plot’s title.
- `group_by`  
  A **metadata column** used to define grouping (“type”, “condition”, etc.).
- `plot_type`  
  A **character** either `"dot"` or `"box"` specifying the plot style. Defaults to `"dot"`.
- `binwidth`  
  A **numeric** controlling the bin width for the dot plot. Defaults to `0.01`.
- `group_levels`  
  An optional **character vector** fixing the order of the groups (e.g. `c("Early", "Late")`). Defaults to the order in the data; levels absent from the data are dropped with a warning.

**Details**  
1. Validates required metadata columns (`id`, `seurat_clusters`, and `group_by`).  
2. Constructs a **frequency table** of cluster occurrences under each group.  
3. Computes per-`id` cluster proportions for every level of `group_by` (any number of levels).  
4. Draws either a **dot plot** or **box plot**, saving to `plot_output_path`.

**Value / Return**  
_None._ A figure (`cluster_frequencies_by_<group_by>_<plot_type>.png`) is saved.

**Side Effects**  
- Halts with an error if the relevant metadata columns are missing.  
- Writes a PNG to disk in `plot_output_path`.

---

## Example Usage

```r
# ---------------------------------------------------------------
# Example: Using Plotter on an integrated, clustered Seurat object
# ---------------------------------------------------------------

# 1. Instantiate the Plotter
plotter <- Plotter$new(
  seurat_obj = integrated_seurat,
  plot_output_path = "/path/to/plots",
  cluster_labels = c("Cluster1", "Cluster2", "Tumor", "B-cells", "T-cells")
)

# 2. Plot a violin of geneX, grouped by seurat_clusters
plotter$plot_violin(features = "geneX", group_by = "seurat_clusters", pt_size = 0)

# 3. Suppose we have silhouette scores from the Clusterer
mean_scores <- c(0.35, 0.40, 0.42, 0.38, 0.30, 0.29, 0.25, 0.23, 0.20)
sd_scores   <- c(0.05, 0.04, 0.03, 0.06, 0.05, 0.05, 0.03, 0.02, 0.01)
plotter$plot_silhouette_scores(mean_scores, sd_scores)

# 4. Plot UMAP with cluster labels
plotter$plot_umap_clusters()

# 5. If SingleR-based refined labels exist, visualize them
plotter$plot_umap_with_labels()

# 6. Plot a heatmap of some top marker genes
top_markers <- c("CD3D", "CD3E", "MS4A1", "CD79A", "EPCAM")
plotter$plot_gene_heatmap(genes = top_markers, scaled = TRUE)

# 7. Display cluster frequencies across "type" (e.g., Early vs. Late)
plotter$plot_cluster_freq_by(plot_title = "Cluster Frequency",
                             group_by = "type", plot_type = "dot",
                             group_levels = c("Early", "Late"))

# 8. Cleanup
rm(plotter)
```
[Back to Table of Contents](#table-of-contents)


# `MetacellGenerator` Class

The **`MetacellGenerator`** class builds the **metacell matrices** that ARACNe3 infers networks from. A metacell sums the counts of a cell and its most similar cells, which raises the sequencing depth of each profile so that gene–gene dependencies can be estimated.

## Overview

- **Author**: *Luka Jovanovic / Obradović Lab / Columbia University*  
- **Created**: *January, 2025*  
- **Dependencies**: `R6`, `Seurat`, `Matrix`  
- **Utilities**: Uses **`Utils`** to validate arguments.

For each group of cells (by default, each broad lineage plus all cells; see `generate_network_groups()`):

- **Metacell size follows UMI depth.** Each metacell pools `cells_per_metacell = max(min_cells_per_metacell, ceiling(target_depth / mean UMIs per cell))` cells, so that metacells average at least `target_depth` UMIs (10,000 by default) and pool at least `min_cells_per_metacell` cells (6 by default: a cell and its 5 nearest neighbours, the size of earlier versions). Depth is each cell's observed UMI count (`nCount_RNA`). Data of 1,667 or more UMIs per cell get 6-cell metacells; shallower data get larger ones (e.g. 1,000 UMIs per cell: 10 cells; 500: 20 cells). Without the floor (`min_cells_per_metacell = 1`, the rule of the Califano lab's pyviper, `pp.repr_metacells(min_median_depth = 10000)`, and the original PISCES recommendation) deep data get one cell per metacell (no pooling). A fixed size can be set instead with `num_neighbors`.
- **Members**: a metacell is a randomly drawn seed cell plus its `cells_per_metacell - 1` nearest neighbours in the same group (highest Pearson correlation of SCT-corrected counts); their SCT-corrected counts are summed.
- **Independent samples**: ARACNe3's significance test assumes independent samples. At most `sub_size` metacells (1,000) are built per group, and `max_overlap = 1` further caps them at `n / cells_per_metacell`, so each cell is used in at most one metacell on average. Groups left with fewer than `min_metacells` (100) metacells are skipped.
- **Normalisation**: every metacell is normalised to counts per million (CPM), as ARACNe3 requires depth-normalised input.

---

## Public Methods

### 1. `initialize()`

**Usage**  
```r
metacell_gen <- MetacellGenerator$new(seurat_obj, base_output_path, seed = 42)
```

**Arguments**  
- `seurat_obj`: a **Seurat** object with an `SCT` assay (counts layer), `seurat_clusters`, and each cell's UMI count in `nCount_RNA` (otherwise the `RNA` assay counts are summed).  
- `base_output_path`: folder where the metacell matrices and their summary are saved.  
- `seed`: a **whole number** seeding the choice of seed cells, so reruns build the same metacells. Your session's random number stream is restored afterwards. `NULL` draws from the session's current random state. Defaults to `42`.

---

### 2. `generate_metacell_matrices()`

**Description**  
Builds the ARACNe input matrix for every group of cells defined by a metadata column.

**Usage**  
```r
metacell_matrices <- metacell_gen$generate_metacell_matrices(
  out_name = "metacell", size_thresh = 50, target_depth = 10000,
  num_neighbors = NULL, min_cells_per_metacell = 6, sub_size = 1000,
  max_overlap = 1, min_metacells = 100, group_by = "seurat_clusters", allow_empty = FALSE,
  depth_col = "nCount_RNA"
)
```

**Arguments**  
- `out_name`: prefix of the saved files.  
- `size_thresh`: groups with this many cells or fewer are skipped.  
- `target_depth`: mean UMIs per metacell to reach (default 10,000); sets the metacell size per group when `num_neighbors` is `NULL`.  
- `num_neighbors`: `NULL` (default) for depth-based size; a whole number for a fixed size (each metacell sums a seed cell and this many neighbours; earlier versions used 5).  
- `min_cells_per_metacell`: floor on the depth-based size (default 6; 1 = none, deep groups then get single-cell metacells). Cannot be combined with `num_neighbors`.  
- `sub_size`: the maximum number of metacells per group (must be at least `min_metacells` when `max_overlap` is set).  
- `max_overlap`: cap so that each cell is used in at most this many metacells on average (default 1); `NULL` disables it.  
- `min_metacells`: groups left with fewer metacells are skipped (with `max_overlap`).  
- `group_by`: metadata column defining the groups.  
- `allow_empty`: return an empty list instead of stopping when no group is large enough.  
- `depth_col`: metadata column with each cell's raw UMI count (default `nCount_RNA`; if that column is absent, the RNA counts are summed). Another column name must exist when the depth rule is used. With a fixed `num_neighbors`, depth is optional (reported only).

**Value / Return**  
A **named list** (one entry per kept group) of CPM-normalised metacell matrices (genes x metacells). Pass it to [`Runner$new()`](#runner-class); ARACNe3 runs on exactly these matrices.

**Side Effects**  
- Saves the list as `{out_name}_matrices.rds` and a per-group summary as `{out_name}_summary.csv` in `base_output_path`: cells, mean and median UMIs per cell, cells per metacell, number of metacells, mean reuse of each cell, and the mean and median UMIs of the metacells. The same rows are appended to the `summary` field.  
- Stops with the number of cells needed if no group is large enough (score small datasets with precomputed regulons, `regulon_library`).

---

### 3. `generate_network_groups()`

**Description**  
Builds the metacells for the default PISCES network groups: one network per broad lineage plus one network from all cells. Each SingleR Blueprint/ENCODE main label maps to a lineage: `lymphoid` (B-cells, CD4+ T-cells, CD8+ T-cells, NK cells), `myeloid` (DC, Eosinophils, Macrophages, Monocytes, Neutrophils), `progenitor` (HSC, Erythrocytes), `endothelial` (Endothelial cells), `epithelial` (Epithelial cells, Keratinocytes), `stromal` (Adipocytes, Chondrocytes, Fibroblasts, Mesangial cells, Myocytes, Pericytes, Skeletal muscle, Smooth muscle) or `neural` (Astrocytes, Neurons, Melanocytes); any other label maps to `other`. Each expression cluster (`seurat_clusters`) then takes the most frequent lineage of its cells, and all its cells are assigned that lineage.

**Usage**  
```r
metacell_matrices <- metacell_gen$generate_network_groups(
  mode = "lineage_all", label_col = "blueprint_labels", ...
)
```

**Arguments**  
- `mode`: one of  
  - `"lineage_all"` (default): one network per lineage plus one from all cells. If one lineage holds at least 95% of the cells, its network would repeat the all-cells network, so only the all-cells network is built. Lineages too small for metacells are skipped without error (the all-cells network is kept).  
  - `"lineage"`: one network per lineage.  
  - `"all"`: one network from all cells.  
  - `"clusters"`: one network per expression cluster (`seurat_clusters`).  
- `label_col`: metadata column with the SingleR labels (used by the lineage modes; default `"blueprint_labels"`).  
- `...`: passed to `generate_metacell_matrices()`, e.g. `target_depth`, `min_cells_per_metacell`, `sub_size`, `max_overlap`. `out_name`, `group_by` and `allow_empty` are set by this method and cannot be passed through `...` (R stops with "formal argument matched by multiple actual arguments").

**Value / Return**  
A named list of metacell matrices: `"all"` for the all-cells network, lineage names (e.g. `"lymphoid"`), or cluster names.

**Side Effects**  
- Adds an `all_cells` metadata column (`"all"` for every cell) and, in the lineage modes, a `lineage` column to the generator's `seurat_obj`.  
- Calls `generate_metacell_matrices()` once per grouping with `out_name = paste0("metacell_", <grouping>)`, so the files in `base_output_path` are `metacell_all_cells_matrices.rds` / `metacell_all_cells_summary.csv`, `metacell_lineage_matrices.rds` / `metacell_lineage_summary.csv`, and, for `mode = "clusters"`, `metacell_seurat_clusters_matrices.rds` / `metacell_seurat_clusters_summary.csv`.  
- Stops if `label_col` is missing in a lineage mode, if `mode` is unknown, or if no group is large enough.

---

## Example Usage

```r
metacell_gen <- MetacellGenerator$new(integrated_seurat, "/path/to/output")

# Default: lineage networks plus an all-cells network; metacells of
# >= 10,000 UMIs on average, up to 1,000 per group, each cell used at most once
metacell_matrices <- metacell_gen$generate_network_groups(mode = "lineage_all")

metacell_gen$summary          # cells per metacell and metacell depth per group
sapply(metacell_matrices, ncol)
colSums(metacell_matrices[[1]])[1:3]  # each metacell sums to 1e6 (CPM)
```
[Back to Table of Contents](#table-of-contents)


# `Runner` Class

The **`Runner`** class runs **ARACNe3** on the metacell matrices, converts the networks into regulons, and infers protein activity with **VIPER**. Passing all networks to `viper()` at once gives metaVIPER: each regulator's NES is the |NES|-weighted mean over the networks that contain it.

## Overview

- **Author**: *Luka Jovanovic / Obradović Lab / Columbia University*  
- **Created**: *January, 2025*  
- **Dependencies**: `R6`, `Seurat`, `viper`, `RhpcBLASctl`

ARACNe3 runs on **exactly the matrices passed to the Runner**, and `run_viper()` reads only the networks produced for those matrices and regulator sets, so files left behind by earlier runs are never mixed in. The VIPER signature covers every gene of the SCT assay with nonzero values: the SCT `data` layer (log-corrected counts) z-scored gene by gene within each sample (`id`; one sample if the column is absent). The integrated assay is not used.

---

## Public Methods

### 1. `initialize()`

**Usage**  
```r
runner <- Runner$new(
  metacell_mat, base_output_path, aracne_binary_path, aracne_output_path,
  regulator_files, seurat_obj, viper_output_path,
  threads = 4, seed = 42, aracne_args = "-x 10", viper_cores = min(threads, 8),
  viper_chunk_size = 2000, regulon_library = NULL, aracne_jobs = NULL,
  extra_regulons = NULL, extra_regulons_mode = c("separate", "merge"),
  num_subnets = NULL, aracne_threads = NULL
)
```

**Arguments**  
- `metacell_mat`: the named list from `MetacellGenerator` (an empty list when scoring with `regulon_library`). Names are made file-safe for run ids and file names (characters other than letters, digits, `.`, `_`, `+` and `-` become `_`) and must stay distinct after that; regulator-set names (the names of `regulator_files`) are treated the same way. The Runner stops if two names collide.  
- `base_output_path`: where regulon objects are saved.  
- `aracne_binary_path`: the ARACNe3 executable.  
- `aracne_output_path`: where ARACNe3 inputs and networks are written.  
- `regulator_files`: a named list of regulator lists, e.g. `list(tfs = ..., cotfs = ..., sig = ..., surface = ...)`.  
- `seurat_obj`: the Seurat object to score (SCT assay; `id` for samples).  
- `viper_output_path`: where `viper_results.rds` (and, with `extra_regulons` in `"separate"` mode, `viper_results_curated.rds`) is written.  
- `threads`: a whole number. It is shared by the concurrent ARACNe3 runs (by default up to `threads` runs of one thread each; see `aracne_threads` and `aracne_jobs`), caps the workers that build regulons at `min(threads, 8)`, and sets the `viper_cores` default. Defaults to `4`.  
- `seed`: ARACNe3's seed only (a whole number from 0 to 2^31 - 1); it does not seed VIPER or R. A run retried after an ARACNe3 abort uses `seed + attempt - 1`. Defaults to `42`.  
- `aracne_args`: extra ARACNe3 arguments (default `"-x 10"`: 10 subnetworks).  
- `num_subnets`: optional number of subnetworks (`-x`); replaces any `-x` in `aracne_args`.  
- `aracne_jobs`: ARACNe3 runs (matrix x regulator set) executed at once, capped by the number of runs and by `threads`; each run gets `floor(threads / concurrent runs)` threads, at least 1. `NULL` (default): one thread per run (see `aracne_threads`). Give `aracne_jobs` or `aracne_threads`, not both (giving both is an error).  
- `aracne_threads`: the number of threads of every ARACNe3 run, at most `threads`. `NULL` (default) means `1`, unless `aracne_jobs` is given (then `threads` is split between `aracne_jobs` runs, as above, and the field stays `NULL`). Every run uses exactly this many threads, and `floor(threads / aracne_threads)` runs (at most the number of runs) execute at once, so by default up to `threads` runs of one thread each. **With one thread per run, ARACNe3 gives identical networks for a given seed**, however many runs execute at once; more threads per run are faster, but the networks are not reproducible.  
- `viper_cores`, `viper_chunk_size`: parallel VIPER workers (default `min(threads, 8)`) and the maximum number of cells per task (default 2,000; `NULL`: all cells in one chunk). For a given `viper_chunk_size` the activity is identical whatever `viper_cores`; a different `viper_chunk_size` can change it by floating-point rounding (of the order of 1e-15). Cells are scored with one BLAS thread (in the workers and in this R process, whose setting is restored afterwards).  
- `regulon_library`: precomputed pruned regulon `.rds` files to score with instead of new networks.  
- `extra_regulons`, `extra_regulons_mode`: optional curated regulons (e.g. CollecTRI): a data frame or `.csv`/`.tsv` path with columns `source` (or `tf`), `target` and optionally `weight` (its sign is the mode of regulation). `"separate"` (default) scores them on their own into `viper_results_curated.rds`; `"merge"` adds them to metaVIPER as one more network.

Validates `threads`, `seed`, `aracne_jobs`, `aracne_threads` (a whole number no larger than `threads`; not together with `aracne_jobs`), `viper_cores`, `viper_chunk_size`, `num_subnets` and that every `regulon_library` file exists.

---

### 2. `run_aracne()`

Validates the metacell matrices (a non-empty, uniquely named list of numeric matrices with gene and metacell names) and the regulator files, writes each matrix to `{aracne_output_path}/inputs/clust-{name}.tsv` (with [`write_aracne_input()`](#write_aracne_input)), and runs ARACNe3 once per matrix and regulator set into `{aracne_output_path}/{reg}_clust-{name}/` (`{reg}` and `{name}` in their file-safe form; the folder is emptied first):

`ARACNe3 -e <input> -r <regulators> -o <folder> --runid {reg}_clust-{name} --threads <t> --seed <seed> <aracne_args>`

`floor(threads / aracne_threads)` runs of `aracne_threads` threads each execute at once (by default, up to `threads` runs of one thread each), or, with `aracne_jobs` given, up to `aracne_jobs` runs with `threads` split between them; a message reports the number of runs, how many execute at once and the threads per run. Each run uses its own working directory (ARACNe3 caches its null model there; the cache is removed afterwards). Only an ARACNe3 abort (exit status 134, or `std::out_of_range` in its error output) is retried, up to twice, from a fresh cache with seed `seed + attempt - 1`; the error output of each failed attempt is kept as `aracne3.attempt<i>.stderr` and a warning names the retried runs. Any other failure stops at once. The Runner stops if ARACNe3 still fails or writes no consolidated network (`consolidated-net_{reg}_clust-{name}.tsv`). Returns the network paths invisibly (also stored in `aracne_files`).

---

### 3. `run_viper()`

1. Builds the VIPER signature (see the overview; [`viper_signature()`](#viper_signature)).  
2. Reads this Runner's networks: those written by `run_aracne()` (or set in `aracne_files`), otherwise the networks expected for this Runner's matrices and regulator sets, stopping if any is missing; or the `regulon_library`.  
3. Converts each network to a regulon (`aracne2regulon`, mode of regulation estimated on the metacells ARACNe3 saw; for networks whose metacells are not in this session, on the signature), saved in `base_output_path` as `{reg}_clust-{name}_unpruned.rds`, and prunes it with `viper::pruneRegulon(regulon, 50, adaptive = TRUE, eliminate = TRUE)`, saved as `{reg}_clust-{name}_pruned.rds`. In this adaptive mode each regulator keeps its targets in order of decreasing likelihood while the cumulative sum of the squared relative likelihood, `(likelihood / max likelihood)^2`, is at most 50. A regulator with at least 50 targets therefore keeps at least 50, and more when its likelihoods fall off; `eliminate` has no effect in adaptive mode, so no regulator is removed here (VIPER ignores regulons with fewer than 25 targets in the signature, its `minsize`). Networks in which no regulator has 25 targets are skipped. Up to `min(threads, 8)` networks are processed in parallel. This step is [`build_regulons()`](#build_regulons).  
4. Runs metaVIPER ([`run_metaviper()`](#run_metaviper)) on all regulons (plus the curated regulons in `"merge"` mode) and saves the NES matrix (regulators x cells, regulators sorted in the C locale) as `viper_results.rds` in `viper_output_path`; it is also returned invisibly.  
5. With `extra_regulons` in `"separate"` mode, also scores the curated regulons on their own and saves that NES matrix as `viper_results_curated.rds`.

**Outputs**  
- `base_output_path`: `{reg}_clust-{name}_unpruned.rds` and `{reg}_clust-{name}_pruned.rds` per network.  
- `viper_output_path`: `viper_results.rds` and, in `"separate"` mode with `extra_regulons`, `viper_results_curated.rds`.

---

## Example Usage

```r
runner <- Runner$new(
  metacell_mat = metacell_matrices,
  base_output_path = "/path/to/output",
  aracne_binary_path = "/path/to/ARACNe3_app_release",
  aracne_output_path = "/path/to/output/aracne_results",
  regulator_files = regulator_files(),
  seurat_obj = integrated_seurat,
  viper_output_path = "/path/to/output/viper_results",
  threads = 16, seed = 42   # one thread per ARACNe3 run (default), 16 at a time: identical networks for a given seed
)
runner$run_aracne()
nes <- runner$run_viper()   # also saved as viper_results.rds
```
[Back to Table of Contents](#table-of-contents)


# `TableGenerator` Class

The **`TableGenerator`** class creates summary tables from a **Seurat** object’s metadata. It currently generates a **cell count summary**: the number of cells per sample before and after the Preprocessor's cell filter.

## Overview

- **Author**: *Luka Jovanovic / Obradović Lab / Columbia University*  
- **Created**: *January, 2025*  
- **Dependencies**: `R6`, `Seurat`  

This class is useful when you want a quick tabular overview of how many cells per sample pass the QC filter. The tables are saved in **CSV** format to `base_output_path`.

---

## Public Methods

### 1. `initialize()`

**Description**  
Constructs a `TableGenerator` object, holding references to your Seurat object and the output path for generated CSV files.

**Usage**  
```r
table_generator <- TableGenerator$new(
  seurat_obj,
  base_output_path
)
```

**Arguments**  
- `seurat_obj`  
  A **Seurat** object containing single-cell data. This object is expected to have a metadata column `id` indicating the patient or sample ID.  
- `base_output_path`  
  A **character** string specifying where output files (e.g., CSV summaries) will be saved.  

**Details**  
- No table generation is performed here. Call [`generate_cell_count_summary()`](#2-generate_cell_count_summary) to create the actual summary.

**Value / Return**  
A **`TableGenerator`** object.

**Side Effects**  
_None._ Initialization is strictly for storing references.

---

### 2. `generate_cell_count_summary()`

**Description**  
Builds a **cell count summary table** for each sample (`id` in the Seurat metadata). Call it on the cells **before** preprocessing. It calculates:  
1. **PreQC**: the number of cells in the object.  
2. **PostQC**: the number of cells that pass the same cell filter as `Preprocessor`:  
   - mitochondrial percentage (genes starting with `MT-`) below `mt_threshold`  
   - `nCount_RNA` above `min_rna` and below `max_rna`  

The resulting table is written to a CSV file named **`cell_counts_summary.csv`** in `base_output_path`.

**Usage**  
```r
summary_df <- table_generator$generate_cell_count_summary(
  mt_threshold = 25,
  min_rna = 1000,
  max_rna = 15000
)
```

**Arguments**  
- `mt_threshold`, `min_rna`, `max_rna`  
  The thresholds given to `Preprocessor$new()`. The defaults (25, 1000 and 15000) are the `Preprocessor` defaults.

**Value / Return**  
A **data frame** with one row per sample, in order of first appearance, containing columns: `Patient` (the sample `id`), `PreQC`, and `PostQC`.

**Side Effects**  
- Stops with an error if the Seurat metadata has no `id` column, or if any cell's `id` is missing.  
- A CSV file, `cell_counts_summary.csv`, is created in `base_output_path`.

---

## Example Usage

```r
# ---------------------------------------------------------------
# Example: Generating a Cell Count Summary
# ---------------------------------------------------------------

# 1. Suppose you have a Seurat object with several samples, before preprocessing
head(my_seurat@meta.data)

# 2. Instantiate the TableGenerator
table_generator <- TableGenerator$new(
  seurat_obj = my_seurat,
  base_output_path = "/path/to/output"
)

# 3. Create the cell count summary, with the thresholds given to Preprocessor$new()
summary_df <- table_generator$generate_cell_count_summary(
  mt_threshold = 25, min_rna = 1000, max_rna = 15000
)

# 4. Check the resulting data frame
print(summary_df)

# 5. A 'cell_counts_summary.csv' file is now saved in /path/to/output
#    with per-sample cell counts before/after the cell filter.
rm(table_generator)
```
[Back to Table of Contents](#table-of-contents)


# Functions

The steps the `Runner` and the `Clusterer` run are exported as functions, so that a step can be run on its own, for example on networks or regulons built elsewhere. The classes call these same functions, so the results are identical. Each has a help page (e.g. `?build_regulons`).

---

## `write_aracne_input()`

```r
write_aracne_input(x, file)
```

Writes an expression matrix (genes x samples, with row and column names; e.g. a metacell matrix) as the tab-separated file ARACNe3 reads with `-e`: a header line of sample names after an empty first field, then one line per gene. Duplicated gene names keep their first row. Returns `file` invisibly. `Runner$run_aracne()` writes its inputs with it.

---

## `build_regulons()`

```r
build_regulons(network_files, expression, output_dir = NULL,
               ids = basename(dirname(network_files)), cores = 1, verbose = TRUE)
```

Converts ARACNe3 consolidated networks into pruned VIPER regulons, as `Runner$run_viper()` does. For each network: reads the regulator, target and mutual information columns; skips it, with a message, if no regulator has 25 targets; builds the regulon with `viper::aracne2regulon()`, estimating the mode of regulation on `expression`; and prunes it with `viper::pruneRegulon(regulon, 50, adaptive = TRUE, eliminate = TRUE)`.

- `expression`: the matrix the networks were inferred from (their metacells), or a list with one matrix per network.  
- `output_dir`: if set, saves `{id}_unpruned.rds` and `{id}_pruned.rds` there.  
- `ids`: one unique name per network (default: the folder of each network, which for the Runner's networks is the run id `{reg}_clust-{name}`).  
- `cores`: networks processed in parallel (forked processes).

Returns a named list of pruned regulons, one per network not skipped (an empty list if all were skipped).

---

## `viper_signature()`

```r
viper_signature(seurat_obj)
```

The signature `Runner$run_viper()` scores: the SCT assay's `data` layer, genes with a nonzero sum, z-scored gene by gene within each sample (`id`; one sample if the column is absent). A gene constant within a sample gets 0 there; samples with fewer than 10 cells are named in a warning. Returns a dense genes x cells matrix.

---

## `run_metaviper()`

```r
run_metaviper(signature, regulons, cores = 1, chunk_size = 2000)
```

Scores every column of `signature` (genes x samples, with row and column names) with a list of regulons, as `Runner$run_viper()` does: equivalent to `viper::viper(signature, regulons, method = "none")` with its default network weighting (a regulator's NES is the |NES|-weighted mean over the networks that contain it), computed one network at a time and in chunks of at most `chunk_size` columns scored by `cores` forked workers (`NULL`: all columns in one chunk, scored in this process). The chunks depend only on the number of columns and `chunk_size`, so for a given `chunk_size` the result is identical whatever `cores`; a different `chunk_size` can change the scores by floating-point rounding (of the order of 1e-15), because `viper()` scores a chunk with matrix products whose rounding can depend on the number of columns. Each chunk is scored with one BLAS and one OpenMP thread, set with `RhpcBLASctl` (the caller's setting is restored afterwards), so the scores do not depend on the number of threads. Networks with no regulator of 25 targets in the signature are skipped; regulators no network scores are dropped. Returns the NES matrix, regulators (sorted in the C locale) x samples.

---

## `silhouette_scores()`

```r
silhouette_scores(embeddings, labels, n_subsamples = 100, subsample_size = 1000,
                  seed = NULL)
```

Scores one or more labellings of the same cells with the procedure `Clusterer$calc_silhouette_scores()` uses to choose the resolution: for each labelling, `n_subsamples` times, `subsample_size` cells (all if fewer) are drawn without replacement, the distance between two cells is 1 - the Pearson correlation of their rows of `embeddings` (cells x dimensions, e.g. PCs 1-50), and the silhouette widths of the drawn cells are averaged (0 if they share one label).

- `labels`: a vector or factor (one labelling), or a data frame or matrix with one column per labelling; no missing values.  
- `seed`: set before the first draw, and the caller's random number stream is restored afterwards; `NULL` draws from the current stream.

Returns a list with `means` and `sd` over the draws, one value per labelling (named by the columns of `labels`). With the PCA embeddings and the `<assay>_snn_res.*` columns, and the Clusterer's seed, it returns the Clusterer's scores.

---

## `orient_pca()`

```r
orient_pca(object, reduction = "pca")
```

Multiplies each principal component of a Seurat object's reduction by -1 where needed so that its largest loading in absolute value is positive (loadings, projected loadings and cell embeddings together; a reduction without loadings is oriented by its embeddings). The sign of a PC is arbitrary and the sign irlba returns can change with rounding; computations that depend on it, such as the silhouette distance, then become deterministic. Euclidean and cosine distances, and hence neighbors, clusters and UMAP, are unchanged. `Clusterer$run_clustering()` applies it.

[Back to Table of Contents](#table-of-contents)
