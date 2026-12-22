#' Cumulative multiplicative partition of functional diversity
#'
#' Calculate aggregated functional alpha, gamma, and beta Hill diversity as communities accumulate along a user-supplied ordering variable. This is the functional counterpart of [div_beta_gamma_cum()] and applies the partition in [f_div_beta_gamma()] to the samples included at every step. Calculations are performed for the complete data set or independently within groups selected at call time. Samples with the same accumulation value are added together.
#'
#' At every step, the pooled assemblage and its attribute contributions are recalculated from the samples included so far. As in [f_div_beta_gamma()], samples are pooled with the weights set by [data_prepare()], renormalised to one over the included samples.
#'
#' The threshold `tau` is held fixed over all steps and groups, so changes along the accumulation reflect the added samples and not a shifting threshold. With `tau = "mean"`, it is the mean distance between two individuals drawn at random from all samples in `data`, pooled with their weights, as in [f_div_alpha()] and [f_div_beta_gamma()]. It therefore also depends on samples that are added at later steps. With `tau = "min"` or `"max"`, it is taken from the full distance matrix. With `tau = "min"`, every pair of different species counts as fully distinct, even a pair with distance 0, so the results always equal [div_beta_gamma_cum()].
#'
#' The last step of each group equals the result of [f_div_beta_gamma()] for that group.
#'
#' @inheritParams f_div_beta_gamma
#' @param cumulate_by One metadata column name or an external orderable vector
#'   with one value per sample. Missing values are not allowed.
#'
#' @returns A tidy long-format data frame with columns:
#'   \describe{
#'     \item{group}{Group label. When `group_by = NULL`, all samples are
#'       returned as group `"all"`.}
#'     \item{step}{Current accumulation value from `cumulate_by`. The column
#'       preserves the type of `cumulate_by`.}
#'     \item{scale}{Diversity scale; one of `"alpha"`, `"beta"`, or
#'       `"gamma"`.}
#'     \item{index}{Diversity index name; currently `"functional_hill"`.}
#'     \item{q}{Diversity order.}
#'     \item{tau}{The threshold as supplied by the user.}
#'     \item{tau_value}{The value of the threshold used for truncating the
#'       distance matrix. It is the same for every step and group.}
#'     \item{value}{Calculated cumulative functional diversity value. For
#'       `"beta"`, this is `gamma / alpha`.}
#'     \item{n_samples}{Number of samples included up to and including the
#'       current step.}
#'   }
#'
#' @references Chao, A., Chiu, C., Villéger, S., Sun, I., Thorn, S., Lin, Y., Chiang, J., & Sherwin, W. B. (2019). 
#'   An attribute‐diversity approach to functional diversity, functional beta diversity, and related (dis)similarity measures. 
#'   Ecological Monographs, 89(2), e01343. https://doi.org/10.1002/ecm.1343
#' @export
f_div_beta_gamma_cum <- function(data, d, cumulate_by, q = c(0, 1, 2),
                                 tau = "mean", group_by = NULL) {
  .validate_biodiv_data(data)
  if (missing(cumulate_by)) {
    .stop_bad("`cumulate_by` is required.")
  }
  q <- .validate_q(q)
  d <- .validate_d(d)
  tau <- .validate_tau(tau)
  steps <- .resolve_cumulate_by(data, cumulate_by)

  matched <- .match_species(as.matrix(data$relative), d)
  p <- matched$p
  d <- matched$d

  group <- .resolve_group_by(data, group_by)
  groups <- .group_structure(group, nrow(p))

  # One threshold for all steps and groups, as in f_div_beta_gamma()
  tau_value <- .process_tau(d, tau, p = p * data$weights)
  d_trunc <- .truncate_distance_matrix(d, tau_value, distinct = tau == "min")

  # Cell probabilities c_ki = w_k * p_ki, as in .partition_hill()
  weights <- .normalise_group_weights(data$weights, groups)
  p <- p * weights

  blocks <- lapply(seq_along(groups$names), function(group_index) {
    rows <- which(groups$id == group_index)
    cumulative <- .cumulative_group_f_hill(
      p = p[rows, , drop = FALSE],
      d_trunc = d_trunc,
      steps = steps[rows],
      q = q
    )

    n_steps <- length(cumulative$steps)
    n_q <- length(q)
    scales <- c("alpha", "beta", "gamma")
    n_rows <- n_steps * length(scales) * n_q
    values <- as.vector(t(cbind(
      cumulative$alpha,
      cumulative$beta,
      cumulative$gamma
    )))

    data.frame(
      group = rep(groups$output[group_index], n_rows),
      step = rep(cumulative$steps, each = length(scales) * n_q),
      scale = rep(rep(scales, each = n_q), times = n_steps),
      index = rep("functional_hill", n_rows),
      q = rep(q, times = n_steps * length(scales)),
      tau = tau,
      tau_value = tau_value,
      value = values,
      n_samples = rep(cumulative$n_samples, each = length(scales) * n_q),
      stringsAsFactors = FALSE,
      check.names = FALSE
    )
  })

  result <- do.call(rbind, blocks)
  rownames(result) <- NULL
  result
}

# `p` holds the weighted cell probabilities c_ki of one group. Gamma and alpha
# follow Eqs. 6 and 7 in Chao et al. (2019) for the samples in every prefix.
.cumulative_group_f_hill <- function(p, d_trunc, steps, q) {
  row_order <- order(steps, seq_along(steps))
  p <- p[row_order, , drop = FALSE]
  steps <- steps[row_order]

  unique_steps <- unique(steps)
  step_id <- match(steps, unique_steps)
  end_position <- cumsum(tabulate(step_id, nbins = length(unique_steps)))

  # Cumulative column sums at the end of every step (steps x species)
  cumulate <- function(x) {
    matrix(apply(x, 2L, cumsum), nrow = nrow(x))[end_position, , drop = FALSE]
  }

  # Abundance of the functionally indistinct set of every species, per sample
  a <- p %*% (1 - d_trunc)
  present <- a > 0

  total <- cumsum(rowSums(p))[end_position]
  pooled_p <- cumulate(p)
  pooled_a <- cumulate(a)

  # Attribute contributions in the pooled assemblage of every step
  v <- pooled_p / pooled_a
  v[pooled_p <= 0] <- 0

  gamma <- .f_hill_numbers(
    p = pooled_p / total, ar = pooled_a / total, v = v, q = q
  )

  alpha <- matrix(NA_real_, nrow = length(unique_steps), ncol = length(q))
  for (j in seq_along(q)) {
    if (q[j] == 1) {
      a_log_a <- matrix(0, nrow = nrow(a), ncol = ncol(a))
      a_log_a[present] <- a[present] * log(a[present])
      # sum(v * a / total * log(a / total)), where sum(v * a / total) is 1
      entropy <- log(total) - rowSums(v * cumulate(a_log_a)) / total
      alpha[, j] <- exp(entropy) / end_position
    } else {
      a_power <- matrix(0, nrow = nrow(a), ncol = ncol(a))
      a_power[present] <- a[present]^q[j]
      alpha[, j] <-
        (rowSums(v * cumulate(a_power)) / total^q[j])^(1 / (1 - q[j])) /
        end_position
    }
  }

  dimnames(alpha) <- list(as.character(unique_steps), paste0("q", q))
  dimnames(gamma) <- dimnames(alpha)

  list(
    steps = unique_steps,
    n_samples = end_position,
    alpha = alpha,
    gamma = gamma,
    beta = gamma / alpha
  )
}
