#' Cumulative multiplicative partition of taxonomic diversity
#'
#' Calculate aggregated alpha, gamma, and beta Hill diversity as communities
#' accumulate along a user-supplied ordering variable. Calculations are
#' performed for the complete data set or independently within groups selected
#' at call time. Samples with the same accumulation value are added together.
#'
#' The sample weights prepared by [data_prepare()] are not recalculated.
#' Instead, their cumulative sum is used to renormalise the included weights to
#' one at every step.
#'
#' @param data A `biodiv_data` object returned by [data_prepare()].
#' @param cumulate_by One metadata column name or an external orderable vector
#'   with one value per sample. Missing values are not allowed.
#' @param q Numeric vector of finite diversity orders greater than or equal to
#'   zero.
#' @param group_by Optional metadata column name, vector of metadata column
#'   names, or external vector with one value per sample. Multiple metadata
#'   columns are combined with `"."`. Existing metadata names take precedence
#'   over interpreting a character vector as external values. When `NULL`, all
#'   samples form one group.
#' @return A tidy long-format data frame with columns:
#'   \describe{
#'     \item{group}{Group label. When `group_by = NULL`, all samples are
#'       returned as group `"all"`.}
#'     \item{step}{Current accumulation value from `cumulate_by`. The column
#'       preserves the type of `cumulate_by`.}
#'     \item{scale}{Diversity scale; one of `"alpha"`, `"beta"`, or
#'       `"gamma"`.}
#'     \item{index}{Diversity index name; currently `"hill"`.}
#'     \item{q}{Diversity order.}
#'     \item{value}{Calculated cumulative Hill-number diversity value. For
#'       `"beta"`, this is `gamma / alpha`.}
#'     \item{n_samples}{Number of samples included up to and including the
#'       current step.}
#'   }
#' @export
div_beta_gamma_cum <- function(data, cumulate_by, q = c(0, 1, 2),
                               group_by = NULL) {
  .validate_biodiv_data(data)
  if (missing(cumulate_by)) {
    .stop_bad("`cumulate_by` is required.")
  }
  q <- .validate_q(q)
  steps <- .resolve_cumulate_by(data, cumulate_by)
  group <- .resolve_group_by(data, group_by)
  groups <- .group_structure(group, nrow(data$relative))
  weights <- .normalise_group_weights(data$weights, groups)
  blocks <- lapply(seq_along(groups$names), function(group_index) {
    rows <- which(groups$id == group_index)
    cumulative <- .cumulative_group_hill(
      p = data$relative[rows, , drop = FALSE],
      weights = weights[rows],
      steps = steps[rows],
      q = q
    )

    n_steps <- length(cumulative$steps)
    n_q <- length(q)
    scales <- c("alpha", "beta", "gamma")
    values <- as.vector(t(cbind(
      cumulative$alpha,
      cumulative$beta,
      cumulative$gamma
    )))

    data.frame(
      group = rep(groups$output[group_index], n_steps * length(scales) * n_q),
      step = rep(cumulative$steps, each = length(scales) * n_q),
      scale = rep(rep(scales, each = n_q), times = n_steps),
      index = rep("hill", n_steps * length(scales) * n_q),
      q = rep(q, times = n_steps * length(scales)),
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

.cumulative_group_hill <- function(p, weights, steps, q) {
  row_order <- order(steps, seq_along(steps))
  p <- p[row_order, , drop = FALSE]
  weights <- weights[row_order]
  steps <- steps[row_order]

  unique_steps <- unique(steps)
  step_id <- match(steps, unique_steps)
  samples_per_step <- tabulate(step_id, nbins = length(unique_steps))
  end_position <- cumsum(samples_per_step)
  start_position <- end_position - samples_per_step + 1L
  cumulative_weight <- cumsum(weights)[end_position]

  n_steps <- length(unique_steps)
  n_q <- length(q)
  alpha <- matrix(NA_real_, nrow = n_steps, ncol = n_q)
  gamma <- matrix(NA_real_, nrow = n_steps, ncol = n_q)

  q0_col <- match(0, q, nomatch = 0L)
  q1_col <- match(1, q, nomatch = 0L)
  other_cols <- which(q != 0 & q != 1)

  if (q0_col > 0L) {
    cumulative_positive_cells <- cumsum(rowSums(p > 0))[end_position]
    alpha[, q0_col] <- cumulative_positive_cells / end_position
  }

  if (q1_col > 0L) {
    positive <- p > 0
    p_log_p <- matrix(0, nrow = nrow(p), ncol = ncol(p))
    p_log_p[positive] <- p[positive] * log(p[positive])
    row_weighted_log <- weights * (rowSums(p_log_p) + log(weights))
    cumulative_weighted_log <- cumsum(row_weighted_log)[end_position]
    alpha[, q1_col] <- exp(
      log(cumulative_weight) -
        cumulative_weighted_log / cumulative_weight
    ) / end_position
  }

  for (j in other_cols) {
    row_power <- weights^q[j] * rowSums(p^q[j])
    cumulative_power <- cumsum(row_power)[end_position]
    alpha[, j] <- exp(
      (log(cumulative_power) - q[j] * log(cumulative_weight)) /
        (1 - q[j])
    ) / end_position
  }

  pooled <- numeric(ncol(p))
  pooled_richness <- 0
  pooled_log <- 0
  pooled_power <- numeric(n_q)

  for (step_index in seq_len(n_steps)) {
    batch <- start_position[step_index]:end_position[step_index]
    increment <- as.vector(crossprod(weights[batch], p[batch, , drop = FALSE]))
    changed <- increment > 0
    old <- pooled[changed]
    new <- old + increment[changed]

    if (q0_col > 0L) {
      pooled_richness <- pooled_richness + sum(old == 0)
      gamma[step_index, q0_col] <- pooled_richness
    }

    if (q1_col > 0L) {
      old_log <- numeric(length(old))
      old_positive <- old > 0
      old_log[old_positive] <- old[old_positive] * log(old[old_positive])
      pooled_log <- pooled_log + sum(new * log(new) - old_log)
      gamma[step_index, q1_col] <- exp(
        log(cumulative_weight[step_index]) -
          pooled_log / cumulative_weight[step_index]
      )
    }

    for (j in other_cols) {
      pooled_power[j] <- pooled_power[j] + sum(new^q[j] - old^q[j])
      gamma[step_index, j] <- exp(
        (log(pooled_power[j]) -
          q[j] * log(cumulative_weight[step_index])) /
          (1 - q[j])
      )
    }

    pooled[changed] <- new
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
