#' Sample level functional alpha diversity
#' 
#' Calculate observed functional Hill numbers independently for every sample. For species relative abundances `p`, relative attribute abundances `ar`, and attribute contributions `v = p / ar`, functional Hill numbers are calculated following the attribute-diversity framework of Chao et al. (2019). For `q != 1`, functional diversity is `(sum(v * ar^q))^(1 / (1 - q))`, equivalently `(sum(p * ar^(q - 1)))^(1 / (1 - q))`; the analytic limit at `q = 1` is `exp(-sum(p * log(ar)))`. Thus `q = 0` is functional richness (`sum(v)`), `q = 1` is the exponential of the abundance-weighted mean log relative attribute abundance, and `q = 2` is the inverse abundance-weighted mean relative attribute abundance. If all species are functionally distinct, these reduce to species richness, exponential Shannon diversity, and the inverse Simpson index, respectively.
#'
#' Calculations use the relative-abundance matrix prepared once by
#' [data_prepare()]. There is no loop over samples or taxa.
#' 
#' A functional distance matrix `d` is used to calculate the contribution of each species to the functional diversity of each sample. The distance matrix is truncated at a threshold `tau`, which can be specified as a positive number or as "mean", "min", or "max". For "min" and "max", it is the smallest or largest off-diagonal distance in `d`, using the species shared by `data` and `d`. With "min", every pair of different species counts as fully distinct, even a pair with distance 0, so the results always equal taxonomic diversity ([div_alpha()]). With any other `tau`, species with distance 0 count as one species. 
#' 
#' For tau = "mean", all samples in `data` are first pooled with the sample weights set by [data_prepare()]: `weighting = "equal"` pools relative abundances and `weighting = "abundance"` pools raw abundances. The threshold is the mean distance between two individuals drawn at random from this pool, including pairs of the same species (Eq. 3a in Chao et al., 2019). The same threshold is used for every sample, and by [f_div_beta_gamma()] for the same `data` and `d`. Diversities can only be ranked at the same threshold, so supply a number for `tau` to compare results from different data sets.
#' 
#' NB Note that even with q = 0, weights of species are still accounted for in the calculation of functional diversity, so the functional diversity at q = 0 may not equal the species richness of the sample. If the goal is to compute a richness-like index (i.e. accounting only for distance between species present), function [f_div_alpha()] should be applied to species occurrence data (i.e. presence/absence data) rather than abundance data.
#' 
#' @param data A `biodiv_data` object returned by [data_prepare()].
#' @param d A square distance matrix of pairwise functional distances between species. The row and column names must match the column names of the abundance matrix in `data`.
#' @param q Numeric vector of finite diversity orders greater than or equal to
#'   zero.
#' @param tau A positive number or one of "mean", "min", or "max". If a number, it is the threshold for truncating the distance matrix. If "mean", the threshold is the abundance-weighted mean distance in the pooled samples (see Details). If "min" or "max", it is the smallest or largest off-diagonal distance in `d`, using the species shared by `data` and `d`. With "min", all different species count as fully distinct, so the results equal taxonomic diversity. Defaults to "mean"
#'
#' @returns A tidy long-format data frame with columns:
#'   \describe{
#'     \item{sample}{Sample identifier.}
#'     \item{scale}{Diversity scale; always `"alpha"` for `f_div_alpha()`.}
#'     \item{index}{Diversity index name; currently `"functional_hill"`.}
#'     \item{q}{Diversity order.}
#'     \item{tau}{The threshold used for truncating the distance matrix as inputted by the user.}
#'     \item{tau_value}{The actual value of the threshold used for truncating the distance matrix.}
#'     \item{value}{Calculated Hill-number diversity value.}
#'   }
#'
#' @references Gotelli, N. J., Chao, A., and Colwell, R. K. (2024).
#'   Measuring and Estimating Species Richness, Taxonomic and Phylogenetic
#'   Diversity, and Related Biotic (Dis)similarity Indices From Sampling Data.
#'   Encyclopedia of Biodiversity, 3rd edition, 5, 314-339.
#' @references Chao, A., Chiu, C., Villéger, S., Sun, I., Thorn, S., Lin, Y., Chiang, J., & Sherwin, W. B. (2019). 
#'   An attribute‐diversity approach to functional diversity, functional beta diversity, and related (dis)similarity measures. 
#'   Ecological Monographs, 89(2), e01343. https://doi.org/10.1002/ecm.1343
#' 
#' @export

f_div_alpha <- function(data, d, q = c(0, 1, 2), tau = "mean") {
  .validate_biodiv_data(data)

  q <- .validate_q(q)

  d <- .validate_d(d)

  p <- data$relative

  p <- as.matrix(p)

  matched <- .match_species(p, d)
  p <- matched$p
  d <- matched$d

  tau <- .validate_tau(tau)

  tau_input = tau

  # Pool samples with their weights, as in f_div_beta_gamma()
  tau <- .process_tau(d, tau, p = p * data$weights)

  d <- .truncate_distance_matrix(d, tau, distinct = tau_input == "min")

  P <- .attribute_contributions(p, d)

  values <- .f_hill_numbers(p = P$P, ar = P$ar, v = P$v, q = q)

  n_q <- length(q)
  q_long <- rep(q, times = nrow(p))

  data.frame(
    sample = rep(data$sample_id, each = n_q),
    scale = rep("alpha", nrow(p) * n_q),
    index = rep("functional_hill", nrow(p) * n_q),
    q = q_long,
    tau = rep(tau_input, nrow(p) * n_q),
    tau_value = rep(tau, nrow(p) * n_q),
    value = as.vector(t(values)),
    stringsAsFactors = FALSE,
    check.names = FALSE
  )
}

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

# With `distinct = TRUE` (tau = "min"), all different species are fully distinct,
# including pairs with distance 0, so diversity equals taxonomic diversity.
.truncate_distance_matrix <- function(d, tau, distinct = FALSE) {
  if (distinct) {
    d[] <- 1
    diag(d) <- 0
    return(d)
  }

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
