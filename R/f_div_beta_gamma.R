#' Multiplicative partition of functional diversity
#' 
#' Calculate aggregated functional alpha, gamma, and beta Hill diversity for the complete data set or for groups selected when the function is called.
#' Functional alpha differs from the calculation in `f_div_alpha` where alpha values are computed through sample-wise calculation of attribute contributions. 
#' Here, alpha is a function of the abundances in each sample and the attribute contribution from the pooled assemblage as per Chao et al. (2014). Functional gamma is calculated from the pooled assemblage and the attribute contribution from the pooled assemblage (Chao et al., 2019). If groups are set then the attribute contribution of the pooled assemblage is calculated per group. Similarly, if `tau` is one of `min`, `mean`, `max` then tau is calculated based on the dissimilarity matrix belonging to that group.
#' Partition beta diversity is `functional gamma / functional alpha`.
#'
#' @inheritParams f_div_alpha
#' @param group_by Optional metadata column name, vector of metadata column
#'   names, or external vector with one value per sample. Multiple metadata
#'   columns are combined with `"."`. Existing metadata names take precedence
#'   over interpreting a character vector as external values. When `NULL`, all
#'   samples form one group.
#' 
#' @returns A tidy long-format data frame containing columns: `group`, `scale`, 
#'   `index`, `q`, `tau`, `tau_value`, and `value`.
#' 
#' @references Chao, A., Chiu, C.-H., & Jost, L. (2014). Unifying Species Diversity, Phylogenetic Diversity, Functional Diversity, and Related Similarity and Differentiation Measures Through Hill Numbers. Annual Review of Ecology, Evolution, and Systematics, 45(1), 297–324. https://doi.org/10.1146/annurev-ecolsys-120213-091540
#' @references Chao, A., Chiu, C., Villéger, S., Sun, I., Thorn, S., Lin, Y., Chiang, J., & Sherwin, W. B. (2019). 
#'   An attribute‐diversity approach to functional diversity, functional beta diversity, and related (dis)similarity measures. 
#'   Ecological Monographs, 89(2), e01343. https://doi.org/10.1002/ecm.1343
#' @export
#' @examples

f_div_beta_gamma <- function(data, d, q = c(0, 1, 2), tau = "mean", group_by = NULL) {

  .validate_biodiv_data(data)
  q <- .validate_q(q)
  d <- .validate_d(d)

  p <- as.matrix(data$relative)
  matched <- .match_species(p, d)
  p <- matched$p
  d <- matched$d

  group <- .resolve_group_by(data, group_by)
  groups <- .group_structure(group, nrow(p))

  .partition_f_long(p, d, q, tau, groups)
}


.partition_f_hill <- function(p, d, q, tau, groups) {
  n_groups <- length(groups$names)
  n_q      <- length(q)
  n_sites  <- nrow(p)
  n_spp    <- ncol(p)

  M <- groups$membership  

  tau_vec <- .process_tau_batch(d, tau, p, M)
  
  group_blocks <- .batch_group_f_hill(p, d, q, tau_vec, M)
  
  alpha_mat <- group_blocks$alpha
  gamma_mat <- group_blocks$gamma

  list(
    alpha     = alpha_mat,
    gamma     = gamma_mat,
    beta      = gamma_mat / alpha_mat,
    groups    = groups,
    tau_value = tau_vec
  )
}

.partition_f_long <- function(p, d, q, tau, groups) {
  partition <- .partition_f_hill(p = p, d = d, q = q, tau = tau, groups = groups)
  groups <- partition$groups
  n_q <- length(q)
  scales <- c("alpha", "beta", "gamma")

  blocks <- lapply(scales, function(scale) {
    values <- partition[[scale]]
    n_groups <- nrow(values)

    data.frame(
      group = rep(groups$output, each = n_q),
      scale = rep(scale, n_groups * n_q),
      index = rep("functional_hill", n_groups * n_q),
      q = rep(q, times = n_groups),
      tau = tau,
      tau_value = rep(partition$tau_value, each = n_q),
      value = as.vector(t(values)),
      stringsAsFactors = FALSE,
      check.names = FALSE
    )
  })

  result <- do.call(rbind, blocks)
  rownames(result) <- NULL
  result
}

.process_tau_batch <- function(d, tau_input, p, M) {
  if (!is.character(tau_input)) {
    return(rep(as.numeric(tau_input), ncol(M)))
  }
  
  if (tau_input == "mean") {
    p_pools <- crossprod(M, p) 
    p_pools <- p_pools / rowSums(p_pools)
    
    tau_vals <- rowSums((p_pools %*% d) * p_pools)
    return(tau_vals)
  }
  
  off_diag <- d[row(d) != col(d)]
  val <- if (tau_input == "min") min(off_diag, na.rm = TRUE) else max(off_diag, na.rm = TRUE)
  rep(val, ncol(M))
}

.batch_group_f_hill <- function(p, d, q, tau_vec, M) {
  n_groups <- ncol(M)
  n_q      <- length(q)
  n_spp    <- ncol(p)
  g_sizes  <- colSums(M)

  p_group_pooled <- crossprod(M, p)

  alpha_mat <- matrix(0, nrow = n_groups, ncol = n_q)
  gamma_mat <- matrix(0, nrow = n_groups, ncol = n_q)

  for (g in seq_len(n_groups)) {
    idx <- M[, g] == 1
    p_sub <- p[idx, , drop = FALSE]
    d_trunc <- .truncate_distance_matrix(d, tau_vec[g])

    P_grp <- .attribute_contributions(matrix(p_group_pooled[g, ], nrow = 1), d_trunc)
    gamma_mat[g, ] <- .f_hill_numbers(p = P_grp$P, ar = P_grp$ar, v = P_grp$v, q = q)

    v_pooled <- as.vector(P_grp$v)
    ar <- (p_sub / sum(p_sub)) %*% (1 - d_trunc)

    v_mat <- matrix(v_pooled, nrow = nrow(p_sub), ncol = n_spp, byrow = TRUE)
    v_mat[ar <= 0] <- 0

    p_flat <- matrix(as.vector(v_mat * ar), nrow = 1)
    ar_flat <- matrix(as.vector(ar), nrow = 1)
    v_flat <- matrix(as.vector(v_mat), nrow = 1)

    raw <- .f_hill_numbers(p = p_flat, ar = ar_flat, v = v_flat, q = q)
    alpha_mat[g, ] <- raw / g_sizes[g]
  }

  list(alpha = alpha_mat, gamma = gamma_mat)
}