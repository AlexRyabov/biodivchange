#' Multiplicative partition of functional diversity
#' 
#' Calculate aggregated functional alpha, gamma, and beta Hill diversity for the complete data set or for groups selected when the function is called.
#' Functional alpha differs from the calculation in `f_div_alpha` where alpha values are computed through sample-wise calculation of attribute contributions. 
#' Here, alpha is a function of the abundances in each sample and the attribute contribution from the pooled assemblage as per Chao et al. (2014). Functional gamma is calculated from the pooled assemblage and the attribute contribution from the pooled assemblage (Chao et al., 2019). The `pooling` argument
#' controls where `tau` and the attribute contribution `v_i+(s)` are
#' computed from:
#' \describe{
#'   \item{`"group"`}{`tau` and `v` are computed separately within each
#'     group's own pooled assemblage (its own species pool and its own
#'     distance truncation). Groups are not comparable on a common
#'     functional yardstick, but each group's alpha/beta/gamma is
#'     internally consistent with Chao et al.'s (2019) framework applied
#'     to that group alone.}
#'   \item{`"global"`}{`tau` and `v` are computed once from the full,
#'     ungrouped data set, and reused identically for every group. This
#'     lets alpha/beta/gamma be compared directly across groups, since
#'     every group is judged against the same functional redundancy
#'     structure. Because nothing group-specific needs computing except
#'     the final aggregation, this mode is computationally faster.}
#' }   
#' Partition beta diversity is `functional gamma / functional alpha`.
#'
#' @inheritParams f_div_alpha
#' @param group_by Optional metadata column name, vector of metadata column
#'   names, or external vector with one value per sample. Multiple metadata
#'   columns are combined with `"."`. Existing metadata names take precedence
#'   over interpreting a character vector as external values. When `NULL`, all
#'   samples form one group.
#' @param pooling Either `"group"` (default) or `"global"`. See Details
#' 
#' @returns
#'
#' @export
#' @examples

f_div_beta_gamma <- function(data, d, q = c(0,1,2), tau = "mean", group_by = NULL){
 .validate_biodiv_data(data)
  q <- .validate_q(q)
  d <- .validate_d(d)

  p <- as.matrix(data$abundance)
  matched <- .match_species(p, d)
  p <- matched$p
  d <- matched$d

  tau_input <- .validate_tau(tau)
  tau <- .process_tau(d, tau_input, p = p)  
  d   <- .truncate_distance_matrix(d, tau)

  n_sites <- nrow(p)
  n_grand <- sum(p)

  pooled <- matrix(colSums(p), nrow = 1,
                    dimnames = list("gamma", colnames(p)))
  P <- .attribute_contributions(pooled, d)
  v_pooled <- as.vector(P$v)

  P_grand <- p / n_grand
  ar <- (p / n_grand) %*% (1 - d) 

  v_mat <- matrix(v_pooled, nrow = n_sites, ncol = ncol(ar), byrow = TRUE)
  v_mat[ar <= 0] <- 0

  v_flat  <- matrix(as.vector(v_mat), nrow = 1)
  ar_flat <- matrix(as.vector(ar),    nrow = 1)
  p_flat  <- v_flat * ar_flat  

  raw    <- .f_hill_numbers(p = p_flat, ar = ar_flat, v = v_flat, q = q)
  alpha_values <- raw / n_sites  

  gamma_values <- .f_hill_numbers(p = P$P, ar = P$ar, v = P$v, q = q)

  beta_values <- gamma_values / alpha_values

  data.frame(
    scale = rep(c("alpha", "beta", "gamma"), each = length(q)),
    index = "functional_hill",
    q = rep(q, 3),
    tau = tau_input,
    tau_value = tau,
    value = c(alpha_values, beta_values, gamma_values),
    stringsAsFactors = FALSE
  )
}


### 2.985361 vs 14.83211




data("fruits_traits", package = "mFD")
data("baskets_fruits_weights", package = "mFD")
data("fruits_traits_cat", package = "mFD")

fruits_gower <- mFD::funct.dist(
  sp_tr = fruits_traits,
  tr_cat = fruits_traits_cat,
  metric = "gower"
)

data = data_prepare(baskets_fruits_weights)
d = as.matrix(fruits_gower)
q = c(0,1,2)
tau = "mean"

p <- data$abundance
p <- as.matrix(p)
matched <- .match_species(p, d)
p <- matched$p
d <- matched$d

tau <- .validate_tau(tau)

tau_input = tau

tau <- .process_tau(d, tau, p = p)

d <- .truncate_distance_matrix(d, tau)

P <- .attribute_contributions(p, d)

npp <- sum(data$abundance)
aip <- sum(P$a)

gamma_q2 <- (sum(P$v) * (aip/npp)^2)^(1/1-2)


data("fruits_traits", package = "mFD")
  data("baskets_fruits_weights", package = "mFD")
  data("fruits_traits_cat", package = "mFD")

  fruits_gower <- mFD::funct.dist(
    sp_tr = fruits_traits,
    tr_cat = fruits_traits_cat,
    metric = "gower"
  )

  baskets_FD2max <- mFD::alpha.fd.hill(
  asb_sp_w = baskets_fruits_weights, 
  sp_dist  = fruits_gower, 
  tau      = "max", 
  q        = 2)

  baskets_FD2mean <- mFD::alpha.fd.hill(
  asb_sp_w = baskets_fruits_weights, 
  sp_dist  = fruits_gower, 
  tau      = "mean", 
  q        = 2)

  baskets_hill_max <- f_div_alpha(data = data_prepare(baskets_fruits_weights), d = as.matrix(fruits_gower), q = 2, tau = "max")
  baskets_hill_mean <- f_div_alpha(data = data_prepare(baskets_fruits_weights), d = as.matrix(fruits_gower), q = 2, tau = baskets_FD2mean$tau_dist) # calculation of mean differs, so we use the tau value calculated by mFD to compare results

  # species richness
  baskets_summary    <- mFD::asb.sp.summary(baskets_fruits_weights)
  baskets_fruits_occ <- baskets_summary$"asb_sp_occ"

  baskets_FD0mean <- mFD::alpha.fd.hill(
  asb_sp_w = baskets_fruits_occ, 
  sp_dist  = fruits_gower, 
  tau      = "mean", 
  q        = 0)

  baskets_hill0_mean <- f_div_alpha(data = data_prepare(baskets_fruits_occ), d = as.matrix(fruits_gower), q = 0, tau = baskets_FD2mean$tau_dist) # calculation of mean differs, so we use the tau value calculated by mFD to compare results




f_div_beta_gamma(data = data_prepare(baskets_fruits_weights), d = as.matrix(fruits_gower), q = 2, tau = "mean")








.process_tau <- function(d, tau, p = NULL) {
  if (!is.character(tau)) {
    return(as.numeric(tau))
  }

  if (!tau %in% c("mean", "min", "max")) {
    stop("`tau` must be numeric or one of 'mean', 'min', or 'max'.")
  }

  if (tau == "mean") {
    if (is.null(p)) {
      stop(
        "`p` is required when `tau = 'mean'`; provide a sample × species ",
        "abundance matrix."
      )
    }

    p <- as.matrix(p)

    if (is.null(colnames(p))) {
      stop("`p` must have species names as column names.")
    }

    missing_from_p <- setdiff(rownames(d), colnames(p))

    if (length(missing_from_p) > 0) {
      stop(
        "`p` is missing species present in `d`: ",
        paste(missing_from_p, collapse = ", ")
      )
    }

    p <- p[, rownames(d), drop = FALSE]

    if (any(!is.finite(p)) || any(p < 0)) {
      stop("`p` must contain finite, non-negative abundances.")
    }

    n_pool <- colSums(p)

    if (sum(n_pool) <= 0) {
      stop("The pooled abundance total must be positive.")
    }

    p_pool <- n_pool / sum(n_pool)

    return(as.numeric(crossprod(p_pool, d %*% p_pool)))
  }

  off_diagonal <- d[row(d) != col(d)]

  if (tau == "min") {
    return(min(off_diagonal, na.rm = TRUE))
  }

  max(off_diagonal, na.rm = TRUE)
}

.truncate_distance_matrix <- function(d, tau) {
  d_truncated <- pmin(d, tau)
  if (tau != 0) {
    d_normalized <- d_truncated / tau
  } else {
    d_normalized <- d_truncated
  }
  d_normalized
}

.match_species <- function(p, d) {
  p_species <- colnames(p)
  d_species <- rownames(d)

  common_species <- intersect(p_species, d_species)

  if (length(common_species) == 0) {
    stop("No shared species between `data` and `d`; check that column names of the abundance matrix match the row/column names of the distance matrix.")
  }

  missing_from_d <- setdiff(p_species, d_species)
  missing_from_p <- setdiff(d_species, p_species)

  if (length(missing_from_d) > 0 || length(missing_from_p) > 0) {
    warning(
      sprintf(
        "%d species dropped: %s absent from distance matrix `d`; %s absent from abundance data. Proceeding with %d shared species.",
        length(missing_from_d) + length(missing_from_p),
        if (length(missing_from_d) > 0) paste(missing_from_d, collapse = ", ") else "none",
        if (length(missing_from_p) > 0) paste(missing_from_p, collapse = ", ") else "none",
        length(common_species)
      ),
      call. = FALSE
    )
  }

  list(
    p = p[, common_species, drop = FALSE],
    d = d[common_species, common_species]
  )
}

.attribute_contributions <- function(p, d){
  m <- as.matrix(p)
  present <- m != 0

  # zero-filled copy for the linear algebra (absent species contribute 0)
  row_totals <- rowSums(m)              # sum(abundance) per sample
  P <- m / row_totals                   # relative abundance (row-wise; recycles over nrow, correct)

  # denom[s, i] = sum_j (1 - d[i,j]) * P[s, j]   -- requires d symmetric
  ar <- P %*% (1 - d)             # samples x species, single matmul replaces per-row subsetting

  v  <- P / ar
  v[!present] <- 0

  a  <- m / v   
  
  a[is.na(a)] <- 0

  list(P = P, v = v, a = a, ar = ar)
}