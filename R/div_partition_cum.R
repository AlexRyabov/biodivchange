#' Cumulative multiplicative partition of taxonomic diversity
#'
#' Calculate aggregated alpha, gamma, and beta Hill diversity as communities
#' accumulate through time. Calculations are performed independently within
#' each group. Samples are sorted by date, and all samples with the same date
#' are added together before a result is emitted.
#'
#' The sample weights prepared by [data_prepare()] are not recalculated.
#' Instead, their cumulative sum is used to renormalise the included weights to
#' one at every date.
#'
#' @param data A `biodiv_data` object returned by [data_prepare()] with a
#'   non-missing date for every sample.
#' @param q Numeric vector of finite diversity orders greater than or equal to
#'   zero.
#' @return A tidy long-format data frame containing cumulative `"alpha"`,
#'   `"gamma"`, and `"beta"` values. The `date` column is the current
#'   accumulation date and `n_samples` is the number of included samples.
#' @export
div_partition_cum <- function(data, q = c(0, 1, 2)) {
  .validate_biodiv_data(data)
  q <- .validate_q(q)

  dates <- data$metadata$date
  if (length(dates) != nrow(data$relative) || anyNA(dates)) {
    .stop_bad(
      "`div_partition_cum()` requires a non-missing date for every sample."
    )
  }
  if (is.numeric(dates) && any(!is.finite(dates))) {
    .stop_bad("Numeric dates must contain only finite values.")
  }

  groups <- .group_structure(data$metadata$group, nrow(data$relative))
  blocks <- lapply(seq_along(groups$names), function(group_index) {
    rows <- which(groups$id == group_index)
    cumulative <- .cumulative_group_hill(
      p = data$relative[rows, , drop = FALSE],
      weights = data$weights[rows],
      dates = dates[rows],
      q = q
    )

    n_dates <- length(cumulative$dates)
    n_q <- length(q)
    scales <- c("alpha", "gamma", "beta")
    values <- as.vector(t(cbind(
      cumulative$alpha,
      cumulative$gamma,
      cumulative$beta
    )))

    data.frame(
      sample = rep(groups$names[group_index], n_dates * length(scales) * n_q),
      group = rep(groups$output[group_index], n_dates * length(scales) * n_q),
      date = rep(cumulative$dates, each = length(scales) * n_q),
      x = rep(NA_real_, n_dates * length(scales) * n_q),
      y = rep(NA_real_, n_dates * length(scales) * n_q),
      scale = rep(rep(scales, each = n_q), times = n_dates),
      index = rep("hill", n_dates * length(scales) * n_q),
      q = rep(q, times = n_dates * length(scales)),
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

.cumulative_group_hill <- function(p, weights, dates, q) {
  row_order <- order(dates, seq_along(dates))
  p <- p[row_order, , drop = FALSE]
  weights <- weights[row_order]
  dates <- dates[row_order]

  unique_dates <- unique(dates)
  date_id <- match(dates, unique_dates)
  samples_per_date <- tabulate(date_id, nbins = length(unique_dates))
  end_position <- cumsum(samples_per_date)
  start_position <- end_position - samples_per_date + 1L
  cumulative_weight <- cumsum(weights)[end_position]

  n_dates <- length(unique_dates)
  n_q <- length(q)
  alpha <- matrix(NA_real_, nrow = n_dates, ncol = n_q)
  gamma <- matrix(NA_real_, nrow = n_dates, ncol = n_q)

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

  for (date_index in seq_len(n_dates)) {
    batch <- start_position[date_index]:end_position[date_index]
    increment <- as.vector(crossprod(weights[batch], p[batch, , drop = FALSE]))
    changed <- increment > 0
    old <- pooled[changed]
    new <- old + increment[changed]

    if (q0_col > 0L) {
      pooled_richness <- pooled_richness + sum(old == 0)
      gamma[date_index, q0_col] <- pooled_richness
    }

    if (q1_col > 0L) {
      old_log <- numeric(length(old))
      old_positive <- old > 0
      old_log[old_positive] <- old[old_positive] * log(old[old_positive])
      pooled_log <- pooled_log + sum(new * log(new) - old_log)
      gamma[date_index, q1_col] <- exp(
        log(cumulative_weight[date_index]) -
          pooled_log / cumulative_weight[date_index]
      )
    }

    for (j in other_cols) {
      pooled_power[j] <- pooled_power[j] + sum(new^q[j] - old^q[j])
      gamma[date_index, j] <- exp(
        (log(pooled_power[j]) -
          q[j] * log(cumulative_weight[date_index])) /
          (1 - q[j])
      )
    }

    pooled[changed] <- new
  }

  dimnames(alpha) <- list(as.character(unique_dates), paste0("q", q))
  dimnames(gamma) <- dimnames(alpha)

  list(
    dates = unique_dates,
    n_samples = end_position,
    alpha = alpha,
    gamma = gamma,
    beta = gamma / alpha
  )
}
