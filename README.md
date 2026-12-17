
# TD-TMA

**TD-TMA** is a tensor decomposition-based trimmed model averaging framework for sample clustering informed by ligand–receptor signaling modes. It combines signaling mode-specific tensor decomposition, similarity network fusion, and trimmed model averaging to identify groups of samples with similar cell–cell communication patterns. The framework supports the exploration of patient subtypes and sample subgroups, with interpretation through signaling-mode weights and tensor factor loadings.

TD-TMA returns a **consensus sample similarity matrix** and **signaling-mode weights**. The consensus matrix is used for spectral clustering, while the mode weights and tensor factor loadings help interpret the results.


## 1. Installation

TD-TMA runs in R and uses `reticulate` to call the Python package `cell2cell`.

Clone the repository:

```bash
git clone https://github.com/shanny01/TD-TMA.git
cd TD-TMA
```

Install the required R packages:

```r
install.packages(c(
  "reticulate", "dplyr", "tidyr", "forcats", "tibble", "tidyselect",
  "factoextra", "SNFtool", "cluster", "aricode", "ggplot2", "scales",
  "BiocManager", "remotes"
))
BiocManager::install("SingleCellExperiment")
remotes::install_github("saezlab/liana")
```

Create a Python environment with `cell2cell`:

```bash
conda create -n ccc_protocols python pip -y
conda run -n ccc_protocols python -m pip install cell2cell
```

Replace the machine-specific `use_python()` call in the function script with the following before loading the script in a fresh R session:

```r
reticulate::use_condaenv("ccc_protocols", required = TRUE)
```

## 2. Inputs

### Single-cell expression data

Provide a `SingleCellExperiment` (SCE) object with the following assays and metadata:

| Location | Field | Required? | Description |
|---|---|---|---|
| `assays(sce)` | `logcounts` | Yes | Log-normalized expression matrix. The workflow does not generate this assay automatically. |
| `colData(sce)` | `sample_new` | Yes | Sample identifier for each cell. |
| `colData(sce)` | `cell.type` | Yes | Cell-type annotation used to identify sender and receiver cell types. |
| `colData(sce)` | `orig.ident` | No | Original sample identifier, useful for preprocessing or traceability. It is not used directly by the core functions. |
| `colData(sce)` | `condition` | No | Reference sample label for optional NMI and ARI evaluation. Each evaluated sample must have exactly one non-missing label. |

The gene identifiers in the expression matrix should match the gene symbols in the ligand–receptor resource.

### Ligand–receptor resource

`prepare_lr_resource()` reads the local file `<project_dir>/data/ncomms8866_human.rda`. The file must contain an object named `ncomms8866_human` with at least these columns:

- `Ligand.ApprovedSymbol`
- `Receptor.ApprovedSymbol`
- `mode`

The function splits the resource by `mode`, excludes `UNCAT`, and drops modes with fewer than `min_rows` rows. Each remaining list element is a single-mode ligand–receptor table that can be passed to `calc_prod_weight_bysample()`.

You can also create your own annotation file, provided it contains an object named `ncomms8866_human` with the required columns listed above.

## 3. Quick start

Run the workflow from the repository root. Save your SCE object as `data/sce_data.rds`, or change `data_file` below to point to your own `.rds` file. Make sure the ligand–receptor annotation file is available at `data/ncomms8866_human.rda` or use your own annotation `.rda` file.


```r
source("functions.R") 
set.seed(0)

project_dir <- "."
data_file <- file.path(project_dir, "data", "sce_data.rds")
out_dir <- file.path(project_dir, "outputs")


# Load example single-cell gene expression data
# SCE metadata should include the following fields
# orig.ident: Original sample
# sample_new: Standardized sample name
# cell.type: Cell type annotation
# condition: Group label (used for clustering evaluation; optional if ground-truth labels are unavailable)
sce_data <- readRDS(data_file)
sce_data@colData

# Prepare ligand-receptor resources (provided by the software or user-defined)
lr_resource <- prepare_lr_resource(project_dir = project_dir, min_rows = 20)
summary(lr_resource)

# Run liana for each sample (see the corresponding source file for calc_prod_weight_bysample)
res_bysample <- lapply(lr_resource, function(lr) {
  calc_prod_weight_bysample(sce = sce_data, lr_mode = lr)
})

# Remove invalid signaling types if any sample table is empty

keep_flag <- vapply(res_bysample, function(x) {
  length(x) > 0L &&
    all(vapply(x, function(y) nrow(y) > 0L, logical(1)))
}, logical(1))
context_df_keep <- res_bysample[keep_flag]


if (length(context_df_keep) == 0L) {
  stop("No valid signaling modes remain.")
}

sample_order <- sort(Reduce(
  intersect,
  lapply(context_df_keep, names)
))

if (length(sample_order) < 11L) {
  stop("Fewer than 11 shared samples. Reduce k_range inside TD_TMA().")
}

context_df_keep <- lapply(
  context_df_keep,
  function(x) x[sample_order]
)

# Construct and decompose tensors across multiple signaling types (save intermediate results under outputs)
run_tensor_pipeline(
  context_df_keep = context_df_keep,
  context_order = sample_order,
  save_dir = out_dir,
  seed = 0
)

# Construct a sample similarity matrix for each signaling type
sim_list <- lapply(names(context_df_keep), get_sim_list, load_dir = out_dir,K = 5)
names(sim_list) <- names(context_df_keep) 

sim_list <- lapply(sim_list, function(x) {
  stopifnot(
    setequal(rownames(x), sample_order),
    setequal(colnames(x), sample_order)
  )
  x[sample_order, sample_order, drop = FALSE]
})

# Fusion (TD-TMA) + clustering
TD_TMA_result <- TD_TMA(sim_list, n.mode = length(sim_list), sub_k = min(3L, length(sim_list)), K = 5, t = 20)
clusters <- SpectralClusteringK(TD_TMA_result$fused_matrix, k_range = 2:10)

# Plot mode weights 
plot_mode_weight(mode_name = names(sim_list), weight = TD_TMA_result$weight)
```

### Optional: Evaluate clustering against reference labels

If `condition` is available, calculate normalized mutual information (NMI) and the adjusted Rand index (ARI). These metrics are computed separately from `SpectralClusteringK()`. If you do not have reference labels, skip this section or omit the evaluation step in `main_demo()`.

```r
clustered_samples <- rownames(TD_TMA_result$fused_matrix)
sample_ids <- as.character(sce_data$sample_new)
keep <- sample_ids %in% clustered_samples

labels_by_sample <- tapply(
  as.character(sce_data$condition[keep]),
  sample_ids[keep],
  function(x) {
    labels <- unique(x)
    if (length(labels) != 1L || anyNA(labels)) {
      stop("Each clustered sample must have one non-missing condition.")
    }
    labels
  }
)

stopifnot(all(clustered_samples %in% names(labels_by_sample)))
trueLabel <- unname(labels_by_sample[clustered_samples])

c(
  NMI = aricode::NMI(clusters$clustering, trueLabel),
  ARI = aricode::ARI(clusters$clustering, trueLabel)
)
```

### Optional: Identify the highest-loading elements of each factor

Format the loadings for the dimension of interest as a `data.frame` with one identifier column (`lr`, `sender`, or `receiver`) and one numeric loading column per factor. `get_top_elements()` ranks the elements separately for each factor.

```r
# lr_factors contains an "lr" column and one loading column per factor.
top_lr <- get_top_elements(lr_factors, n = 5, element_col = "lr")

# For cell-type loadings, use "sender" or "receiver" as both
# the identifier column name and the element_col argument.
```

## 4. Function reference

| Function | Main inputs or settings | Output |
|---|---|---|
| `prepare_lr_resource()` | `project_dir`, `min_rows = 20` | Ligand–receptor tables grouped by signaling mode |
| `calc_prod_weight_bysample()` | SCE object and **one** mode-specific resource table; fixed settings include `expr_prop = 0.1`, `min_cells = 5`, and `assay.type = "logcounts"` | Communication scores organized by sample |
| `run_tensor_pipeline()` | Mode-specific communication scores, `context_order`, `save_dir`, `seed = 0` | Tensor decomposition objects; one `.pkl` file per mode |
| `get_sim_list()` | Mode name, directory containing the `.pkl` file, nearest-neighbor count `K` | Sample affinity matrix for one mode |
| `TD_TMA()` | `sim_list`, `n.mode`, `sub_k`, SNF neighbor count `K`, diffusion iterations `t` | Consensus affinity matrix (`fused_matrix`) and mode weights (`weight`) |
| `SpectralClusteringK()` | Affinity matrix, `k_range = 2:10` | Selected cluster count (`nc`), average silhouette width (`best_sil`), and cluster labels (`clustering`) |
| `plot_mode_weight()` | Mode names and corresponding weights | A `ggplot` object with an equal-weight reference line at `1 / number of modes` |
| `get_top_elements()` | Factor loading table, `n = 5`, `element_col`, `with_ties = FALSE` | A table of the highest-loading elements for each factor |


## Support

For questions or bug reports, please open a GitHub issue or contact **Nayang Shan** at <shanny01@foxmail.com>.
