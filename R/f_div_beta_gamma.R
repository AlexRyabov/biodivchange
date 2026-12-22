#' Multiplicative partition of functional diversity
#' 
#' Calculate aggregated functional alpha, gamma, and beta Hill diversity for the complete data set or for groups selected when the function is called.
#' Functional alpha differs from the calculation in `f_div_alpha` where alpha values are computed through sample-wise calculation of attribute contributions. 
#' Here, alpha is a function of the abundances in each sample and the attribute contribution from the pooled assemblage as per Chao et al. (2014). Functional gamma is calculated from the pooled assemblage and the attribute contribution from the pooled assemblage (Chao et al., 2019). If groups are set then the attribute contribution of the pooled assemblage is calculated per group. The threshold `tau` is the same for every group, so groups can be ranked against each other. With `tau = "mean"`, it is the mean distance between two individuals drawn at random from all samples pooled across groups, as in [f_div_alpha()]. With `tau = "min"` or `"max"`, it is taken from the full distance matrix. With `tau = "min"`, every pair of different species counts as fully distinct, even a pair with distance 0, so the results always equal [div_beta_gamma()].
#' Partition beta diversity is `functional gamma / functional alpha`.
#'
#' As in [div_beta_gamma()], the calculation uses cell probabilities `c_ki = w_k * p_ki`, where `p_ki` is the within-sample relative abundance and `w_k` is the sample weight set by [data_prepare()], normalised to sum to one within each group. For `tau = "mean"`, the same sample weights are normalised over all samples instead. Gamma, alpha and beta follow Eqs. 6, 7 and 8 in Chao et al. (2019), with `c_ki` as the abundance of species `i` in sample `k`.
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

f_div_beta_gamma <- function(data, d, q = c(0, 1, 2), tau = "mean", group_by = NULL) {

  .validate_biodiv_data(data)
  q <- .validate_q(q)
  d <- .validate_d(d)
  tau <- .validate_tau(tau)

  p <- as.matrix(data$relative)
  matched <- .match_species(p, d)
  p <- matched$p
  d <- matched$d

  group <- .resolve_group_by(data, group_by)
  groups <- .group_structure(group, nrow(p))

  # One threshold for all groups, from all samples pooled with their weights
  tau_value <- .process_tau(d, tau, p = p * data$weights)
  d_trunc <- .truncate_distance_matrix(d, tau_value, distinct = tau == "min")

  # Cell probabilities c_ki = w_k * p_ki, as in .partition_hill()
  weights <- .normalise_group_weights(data$weights, groups)
  p <- p * weights

  .partition_f_long(p, d_trunc, q, tau, tau_value, groups)
}


.partition_f_hill <- function(p, d_trunc, q, groups) {
  n_groups <- length(groups$names)
  n_q      <- length(q)
  n_sites  <- nrow(p)
  n_spp    <- ncol(p)

  M <- groups$membership  

  group_blocks <- .batch_group_f_hill(p, d_trunc, q, M)
  
  alpha_mat <- group_blocks$alpha
  gamma_mat <- group_blocks$gamma

  list(
    alpha     = alpha_mat,
    gamma     = gamma_mat,
    beta      = gamma_mat / alpha_mat,
    groups    = groups
  )
}

.partition_f_long <- function(p, d_trunc, q, tau, tau_value, groups) {
  partition <- .partition_f_hill(p = p, d_trunc = d_trunc, q = q, groups = groups)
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
      tau_value = tau_value,
      value = as.vector(t(values)),
      stringsAsFactors = FALSE,
      check.names = FALSE
    )
  })

  result <- do.call(rbind, blocks)
  rownames(result) <- NULL
  result
}

.batch_group_f_hill <- function(p, d_trunc, q, M) {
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