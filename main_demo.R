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


### Optional: Evaluate clustering against reference labels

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

# Identify the highest-loading elements of each factor
# lr_factors contains an "lr" column and one loading column per factor.
top_lr <- get_top_elements(lr_factors, n = 5, element_col = "lr")

# For cell-type loadings, use "sender" or "receiver" as both
# the identifier column name and the element_col argument.