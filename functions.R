#####################################################
# 1. initial setting
#####################################################
library(reticulate, quietly = TRUE)
use_python("/opt/anaconda3/envs/ccc_protocols/bin/python", required = TRUE)

suppressMessages({
  library(dplyr, quietly = TRUE)
  library(tidyr, quietly = TRUE)
  library(forcats, quietly = TRUE)
  library(tibble, quietly = TRUE) 
  library(factoextra, quietly = TRUE)
  library(SNFtool, quietly = TRUE)
  library(aricode, quietly = TRUE)
  library(cluster, quietly = TRUE)
  library(ggplot2, quietly = TRUE) 
  library(scales, quietly = TRUE)
  library(liana, quietly = TRUE) 
  c2c <- reticulate::import(module = "cell2cell") 
})

############################################################
# Function : prepare_lr_resource
# Purpose  : Download, load, and preprocess the ligand-
#            receptor resource file, then split the resource
#            by mode for downstream analysis.
# Input    : project_dir - directory of the ligand-receptor resource
#            min_rows - minimum number of rows required for
#                       each mode to be retained
# Output   : A list of ligand-receptor resource tables
#            grouped by mode
############################################################

prepare_lr_resource <- function(
    project_dir = '.',
    min_rows = 20
) {
  # prepare ligand-receptor resource
  load(file.path(project_dir, "data", "ncomms8866_human.rda"))
  
  mode_levels <- names(table(ncomms8866_human$mode))
  ncomms8866_human$mode <- factor(ncomms8866_human$mode, levels = mode_levels)
  
  lr_resource <- split(ncomms8866_human, ncomms8866_human$mode, drop = TRUE)
  
  lr_resource <- lapply(lr_resource, function(df) {
    tibble::tibble(
      source_genesymbol = df$Ligand.ApprovedSymbol,
      target_genesymbol = df$Receptor.ApprovedSymbol
    )
  })
  
  names(lr_resource) <- names(table(ncomms8866_human$mode))
  
  # Remove modes labeled "UNCAT" and with fewer than min_rows rows.
  lr_resource <- lr_resource[names(lr_resource) != "UNCAT"]
  lr_resource <- lr_resource[sapply(lr_resource, nrow) >= min_rows]
  
  return(lr_resource)
}

############################################################
# Function : calc_prod_weight_bysample
# Purpose  : Calculate ligand-receptor communication scores
#            for each sample and preprocess the scores for
#            tensor construction.
# Input    : sce     - a SingleCellExperiment object
#            lr_mode - a custom ligand-receptor resource
#                      used for communication analysis
# Output   : A processed context data list containing
#            communication scores for downstream tensor
#            analysis
############################################################

calc_prod_weight_bysample <- function(sce, lr_mode) {
  sce_data <- liana_bysample(
    sce,
    sample_col = "sample_new", # context dimension column from SCE metadata
    idents_col = "cell.type", # cell types column from SCE metadata
    resource = "custom",
    external_resource = lr_mode,
    method = "natmi",
    expr_prop = 0.1, # must be expressed in expr_prop fraction of cells
    min_cells = 5,
    assay.type = "logcounts", # run on log- and library-normalized counts
    aggregate_how = NULL # aggregate magnitude and specificity
  )
  
  context_df_dict <- liana:::preprocess_scores(
    context_df_dict = sce_data@metadata[["liana_res"]],
    score_col = "prod_weight",
    outer_frac = 1/3, # Fraction of samples as threshold to include cells and LR pairs.
    invert = FALSE, # transform the scores
    non_negative = TRUE, # fills negative values
    non_negative_fill = 0 # set negative values to 0
  )
  
  return(context_df_dict)
}

############################################################
# Function : run_tensor_pipeline
# Purpose  : Build communication tensors for multiple input
#            datasets, perform tensor decomposition, and save
#            the decomposition results as pkl files.
# Input    : context_df_keep - a list of input data objects
#                              used to construct tensors
#            context_order   - List used to sort the contexts
#                              when building the tensor. 
#                              Elements must be all elements in 
#                              'names(context_df_dict)'.
#                              (NULL by default)
#            save_dir        - directory for saving output
#                              pkl files
#            seed            - random seed for reproducible
#                              tensor decomposition
# Output   : A list of tensor decomposition results saved to
#            disk, with one pkl file generated per input item
############################################################

run_tensor_pipeline <- function(context_df_keep,
                                context_order = NULL,
                                save_dir,
                                seed = 0) {
  dir.create(save_dir, recursive = TRUE, showWarnings = FALSE)
  
  results <- lapply(seq_along(context_df_keep), function(i) {
    order_use <- if (is.null(context_order)) {
      sort(names(context_df_keep[[i]]))
    } else {
      context_order
    }
    tensor <- liana_tensor_c2c(
      context_df_dict = context_df_keep[[i]],
      sender_col = "source", # Column name of the sender cells
      receiver_col = "target", # Column name of the receiver cells
      ligand_col = "ligand.complex", # Column name of the ligands
      receptor_col = "receptor.complex", # Column name of the receptors
      score_col = "prod_weight", # Column name of the communication scores to use
      how = "outer", # What to include across all samples
      context_order = order_use, # Order to store the contexts in the tensor
      conda_env = "ccc_protocols", # used to pass an existing conda env with cell2cell
      build_only = TRUE, # set this to FALSE to combine the downstream rank selection and decomposition steps all here
      device = NULL # Device to use when backend is pytorch.
    )
    
    message("Processing: ", names(context_df_keep)[i])
    print(tensor$shape)
    
    tensor <- liana::decompose_tensor(
      tensor = tensor,
      rank = NULL, # Number of factors to perform the factorization. If NULL, it is automatically determined by an elbow analysis
      tf_optimization = "regular", # To define how robust we want the analysis to be.
      seed = seed, # Random seed for reproducibility
      factors_only = FALSE
    )
    
    message("Estimated tensor rank: ", tensor$rank)
    
    save_path <- file.path(save_dir, paste0(names(context_df_keep)[i], ".pkl"))
    reticulate::py_save_object(tensor, save_path)
    
    return(tensor)
  })
  
  return(results)
}

############################################################
# Function : get_sim_list
# Purpose  : Load the tensor decomposition result file and
#            compute the similarity matrix based on context
#            factors using the K-nearest neighbor method.
# Input    : tensor_name - name of the tensor result file
#                          without the .pkl extension
#            load_dir    - directory containing pkl files
#                          generated from tensor decomposition
#            K           - number of nearest neighbors used
#                          to construct the affinity matrix
# Output   : A similarity matrix derived from context factors
############################################################

get_sim_list <- function(tensor_name,
                         load_dir,
                         K) {
  
  if (!is.character(tensor_name) || length(tensor_name) != 1 || is.na(tensor_name)) {
    stop("'tensor_name' must be a non-empty character string.")
  }
  
  if (!is.character(load_dir) || length(load_dir) != 1 || is.na(load_dir)) {
    stop("'load_dir' must be a valid directory path.")
  }
  
  if (!is.numeric(K) || length(K) != 1 || is.na(K) || K <= 0) {
    stop("'K' must be a positive integer.")
  }
  
  K <- as.integer(K)
  
  load_path <- file.path(load_dir, paste0(tensor_name, ".pkl"))
  tensor <- reticulate::py_load_object(load_path)
  
  ctx <- tensor$factors[["contexts"]]
  dist_mat <- get_dist(ctx, stand = TRUE, method = "euclidean")
  sim <- affinityMatrix(as.matrix(dist_mat), K = K, sigma = 0.5)
  
  dimnames(sim) <- list(rownames(ctx), rownames(ctx))
  
  return(sim)
}

############################################################
# Function : SpectralClusteringK
# Purpose  : Perform spectral clustering across a range of K
#            values and select the best K using silhouette
#            score computed on the spectral embedding.
# Input    : affinity - symmetric affinity (similarity) matrix
#            k_range  - integer vector of candidate cluster
#                       numbers (e.g., 2:10)
# Output   : A list containing:
#            nc         - selected best K
#            best_sil   - best average silhouette width
#            clustering - cluster labels for best K
############################################################

SpectralClusteringK <- function(affinity, k_range = 2:10) {
  d <- rowSums(affinity)
  d[d == 0] <- .Machine$double.eps
  L  <- diag(d) - affinity
  Di <- diag(1 / sqrt(d))
  NL <- Di %*% L %*% Di
  eig <- eigen(NL)
  
  res <- sort(abs(eig$values), index.return = TRUE)
  
  sil_scores <- numeric(length(k_range))
  names(sil_scores) <- k_range
  all_clusterings <- vector("list", length(k_range))
  names(all_clusterings) <- as.character(k_range)
  
  for (i in seq_along(k_range)) {
    k <- k_range[i]
    
    U <- eig$vectors[, res$ix[1:k], drop = FALSE]
    U <- U / sqrt(rowSums(U^2) + .Machine$double.eps)  
    
    labels <- SNFtool::spectralClustering(affinity = affinity, K = k, type = 3)
    
    dist_mat <- stats::dist(U)
    ss <- cluster::silhouette(labels, dist_mat)
    
    sil_scores[i] <- summary(ss)$avg.width
    all_clusterings[[i]] <- labels
  }
  
  best_k_idx <- which.max(sil_scores)
  best_k <- k_range[best_k_idx]
  
  list(
    nc = best_k,
    best_sil = sil_scores[best_k_idx],
    clustering = all_clusterings[[best_k_idx]]
  )
}

############################################################
# Function : TD_TMA
# Purpose  : Build an ensemble of SNF fusion submodels by
#            repeatedly sampling a subset of similarity
#            matrices, fusing them via SNF, scoring each
#            fused matrix by silhouette (via spectral
#            clustering), and producing a weighted average
#            fused matrix and mode weights.
# Input    : sim_list - list of similarity (affinity) matrices
#            n.mode   - number of similarity matrices
#            sub_k    - number of similarity matrices sampled
#                       for each submodel
#            K        - number of neighbors for SNF
#            t        - number of diffusion iterations for SNF
# Output   : A list containing:
#            fused_matrix - final weighted fused similarity matrix
#            weight       - mode aggregated weight scores
############################################################

TD_TMA <- function(sim_list, n.mode, sub_k, K, t) {
  
  B <- choose(n.mode,sub_k)
  Bc <- combn(1:n.mode, sub_k)
  n_samples <- nrow(sim_list[[1]])
  # ---------------------------
  # Main procedure
  # ---------------------------
  model_results <- vector("list", B)
  view_weighted_score <- numeric(n.mode)
  
  pb <- utils::txtProgressBar(min = 0, max = B, style = 3)
  on.exit(try(close(pb), silent = TRUE), add = TRUE)
  
  for (b in seq_len(B)) {
    selected_indices <- Bc[,b]
    if(sub_k ==1){
      subset_views <- sim_list[[selected_indices]]
      fused_matrix <- subset_views
      sck <- SpectralClusteringK(subset_views, k_range = 2:10)
    }else{
      subset_views <- sim_list[selected_indices]
      fused_matrix <- SNFtool::SNF(subset_views, K = K, t = t)
      sck <- SpectralClusteringK(fused_matrix, k_range = 2:10)
    }
    
    model_results[[b]] <- list(
      indices = selected_indices,
      fused_matrix = fused_matrix,
      silhouette = sck$best_sil
    )
    
    utils::setTxtProgressBar(pb, b)
  }
  
  sil <- vapply(model_results, function(x) x$silhouette, numeric(1))
  sil <- pmax(sil, 0)
  
  keep <- sil > 0.7
  print(paste("keep",length(which(sil > 0.7))))
  # Compute submodel weights (original logic + safe fallback)
  final_weights <- numeric(B)
  
  if (any(keep)) {
    valid_sil <- sil[keep]
    valid_weights <- exp(valid_sil)
    
    if (sum(valid_weights) <= 0 || !is.finite(sum(valid_weights))) {
      # fallback: uniform over kept models
      valid_weights <- rep(1 / length(valid_sil), length(valid_sil))
    } else {
      valid_weights <- valid_weights / sum(valid_weights)
    }
    
    final_weights[keep] <- valid_weights
  } else {
    # fallback: uniform weights across all models (prevents division-by-zero later)
    final_weights[] <- 1 / B
  }
  
  final_matrix <- matrix(0, nrow = n_samples, ncol = n_samples)
  
  for (b in seq_len(B)) {
    w <- final_weights[b]
    idx <- model_results[[b]]$indices
    
    final_matrix <- final_matrix + w * model_results[[b]]$fused_matrix
    view_weighted_score[idx] <- view_weighted_score[idx] + w
  }
  
  if (sum(view_weighted_score) > 0) {
    view_weighted_score <- view_weighted_score / sum(view_weighted_score)
  } else {
    view_weighted_score <- rep(1 / n.mode, n.mode)
  }
  
  sample_names <- rownames(sim_list[[1]])
  if (!is.null(sample_names)) {
    dimnames(final_matrix) <- list(sample_names, sample_names)
  }
  
  return(list(
    fused_matrix = final_matrix,
    weight = view_weighted_score
  ))
}


############################################################
# Function : plot_mode_weight
# Purpose  : Visualize the weight distribution of different
#            modes and compare each mode weight against a
#            reference value.
# Input    : mode_name - a vector of mode names
#            weight    - a numeric vector of mode weights
# Output   : A ggplot object showing the mode weights with
#            a reference line and percentage labels
############################################################


plot_mode_weight <- function(mode_name, weight) {
  if (length(mode_name) != length(weight)) {
    stop("'mode_name' and 'weight' must have the same length.")
  }
  
  if (!is.numeric(weight)) {
    stop("'weight' must be a numeric vector.")
  }
  
  reference <- 1 / length(mode_name)
  
  data_weight <- data.frame(
    mode_name = mode_name,
    weight = weight
  ) %>%
    dplyr::mutate(
      mode_name = forcats::fct_reorder(as.factor(mode_name), weight, .desc = FALSE),
      Status = ifelse(
        weight >= reference,
        "Above Reference",
        "Below Reference"
      )
    )
  
  cols <- c(
    "Above Reference" = "black",
    "Below Reference" = "#D9D9D9"
  )
  
  ggplot2::ggplot(data_weight, ggplot2::aes(x = weight, y = mode_name, color = Status)) +
    ggplot2::geom_segment(
      ggplot2::aes(x = 0, xend = weight, yend = mode_name),
      linewidth = 0.8,
      show.legend = FALSE
    ) +
    ggplot2::geom_point(
      size = 3.5,
      show.legend = FALSE
    ) +
    ggplot2::geom_text(
      ggplot2::aes(label = scales::percent(weight, accuracy = 0.1), color = Status),
      hjust = -0.3,
      size = 3.5,
      fontface = "bold",
      show.legend = FALSE
    ) +
    ggplot2::geom_vline(
      xintercept = reference,
      linetype = "dashed",
      color = "black",
      linewidth = 0.7
    ) +
    ggplot2::annotate(
      "text",
      x = reference + 0.002,
      y = 0.8,
      label = paste0("Reference weight: 1/", length(mode_name)),
      color = "black",
      hjust = 0,
      size = 4,
      fontface = "italic"
    ) +
    ggplot2::scale_color_manual(values = cols) +
    ggplot2::scale_x_continuous(
      name = "信号类型重要性评分",
      labels = scales::percent_format(accuracy = 1),
      expand = ggplot2::expansion(mult = c(0, 0.2))
    ) +
    ggplot2::labs(y = NULL) +
    ggplot2::theme_minimal(base_size = 14) +
    ggplot2::theme(
      axis.text.y = ggplot2::element_text(size = 12, color = "black"),
      axis.text.x = ggplot2::element_text(size = 12, color = "black"),
      axis.title.x = ggplot2::element_text(
        size = 12,
        margin = ggplot2::margin(t = 10),
        color = "black"
      ),
      panel.grid.minor = ggplot2::element_blank(),
      panel.grid.major.y = ggplot2::element_line(color = "#F0F0F0"),
      panel.grid.major.x = ggplot2::element_line(color = "#F5F5F5"),
      plot.title = ggplot2::element_text(
        face = "bold",
        size = 14,
        margin = ggplot2::margin(b = 5)
      ),
      plot.subtitle = ggplot2::element_text(
        size = 12,
        color = "#555555",
        margin = ggplot2::margin(b = 15)
      ),
      plot.margin = ggplot2::margin(10, 20, 10, 10)
    )
}


############################################################
# Function : get_top_elements
# Purpose  : For each factor, extract top-n elements (e.g.,
#            ligand-receptor pairs / sender cells / receiver
#            cells) with the highest loading values.
# Input    :
#   factors      -  a data.frame with one "lr", "sender", 
#                   or “receiver” column and
#                   multiple factor loading columns
#   n            - number of top entries per factor
#   element_col  - which column to rank (e.g. "lr", "sender",
#                  "receiver"). Must exist in interactions.
#   with_ties    - whether to keep ties (default FALSE)
# Output   : A wide-format data frame: each factor is a column,
#            rows are ranked top elements.
############################################################

get_top_elements <- function(factors,
                             n = 5,
                             element_col = c("lr", "sender","receiver"),
                             with_ties = FALSE) {
  # Validate input object
  if (!is.data.frame(factors)) {
    stop("'factors' must be a data frame.")
  }
  
  # Validate n
  if (!is.numeric(n) || length(n) != 1 || is.na(n) || n <= 0) {
    stop("'n' must be a positive integer.")
  }
  n <- as.integer(n)
  
  # Decide which column to use as element identifier
  element_col <- match.arg(element_col)
  if (!element_col %in% colnames(factors)) {
    stop(sprintf(
      "'factors' must contain a column named '%s'. Available columns: %s",
      element_col, paste(colnames(factors), collapse = ", ")
    ))
  }
  
  top_long <- factors |>
    tidyr::pivot_longer(
      cols = -tidyselect::all_of(element_col),
      names_to = "fact",
      values_to = "loadings"
    ) |>
    dplyr::group_by(.data$fact) |>
    dplyr::slice_max(order_by = .data$loadings, n = n, with_ties = with_ties) |>
    dplyr::arrange(.data$fact, dplyr::desc(.data$loadings)) |>
    dplyr::ungroup()
  
  top_wide <- top_long |>
    dplyr::group_by(.data$fact) |>
    dplyr::mutate(rank = dplyr::row_number()) |>
    dplyr::ungroup() |>
    dplyr::select(tidyselect::all_of(element_col), "fact", "rank") |>
    tidyr::pivot_wider(
      names_from = "fact",
      values_from = tidyselect::all_of(element_col),
      id_cols = "rank"
    ) |>
    dplyr::select(-"rank")
  
  top_wide
}
