.partition_hill <- function(data, q, scales) {
  groups <- .group_structure(data$metadata$group, nrow(data$relative))
  n_groups <- length(groups$names)
  n_q <- length(q)

  weighted_membership <- sweep(
    groups$membership,
    1L,
    data$weights,
    "*"
  )
  gamma_probability <- crossprod(weighted_membership, data$relative)
  gamma <- .hill_numbers(gamma_probability, q)

  if (!any(scales %in% c("alpha", "beta"))) {
    return(list(gamma = gamma, groups = groups))
  }

  alpha <- matrix(
    NA_real_,
    nrow = n_groups,
    ncol = n_q,
    dimnames = list(groups$names, paste0("q", q))
  )

  q0_col <- match(0, q, nomatch = 0L)
  q1_col <- match(1, q, nomatch = 0L)

  if (q0_col > 0L) {
    positive_per_sample <- rowSums(data$relative > 0)
    alpha[, q0_col] <-
      as.vector(crossprod(groups$membership, positive_per_sample)) / groups$sizes
  }

  if (q1_col > 0L) {
    positive <- data$relative > 0
    p_log_p <- matrix(
      0,
      nrow = nrow(data$relative),
      ncol = ncol(data$relative)
    )
    p_log_p[positive] <-
      data$relative[positive] * log(data$relative[positive])
    sample_cell_log_sum <- data$weights * (
      rowSums(p_log_p) + log(data$weights)
    )
    entropy <- -as.vector(crossprod(
      groups$membership,
      sample_cell_log_sum
    ))
    alpha[, q1_col] <- exp(entropy) / groups$sizes
  }

  other_cols <- which(q != 0 & q != 1)
  for (j in other_cols) {
    summed_power <- as.vector(crossprod(
      groups$membership,
      data$weights^q[j] * rowSums(data$relative^q[j])
    ))
    alpha[, j] <- summed_power^(1 / (1 - q[j])) / groups$sizes
  }

  list(
    alpha = alpha,
    gamma = gamma,
    beta = gamma / alpha,
    groups = groups
  )
}

.partition_long <- function(data, q, scales) {
  partition <- .partition_hill(data, q, scales)
  groups <- partition$groups
  n_q <- length(q)
  blocks <- lapply(scales, function(scale) {
    values <- partition[[scale]]
    n_groups <- nrow(values)
    date_na <- if (inherits(data$metadata$date, "Date")) {
      rep(as.Date(NA), n_groups * n_q)
    } else {
      rep(NA_real_, n_groups * n_q)
    }

    data.frame(
      sample = rep(groups$names, each = n_q),
      group = rep(groups$output, each = n_q),
      date = date_na,
      x = rep(NA_real_, n_groups * n_q),
      y = rep(NA_real_, n_groups * n_q),
      scale = rep(scale, n_groups * n_q),
      index = rep("hill", n_groups * n_q),
      q = rep(q, times = n_groups),
      value = as.vector(t(values)),
      stringsAsFactors = FALSE,
      check.names = FALSE
    )
  })

  result <- do.call(rbind, blocks)
  rownames(result) <- NULL
  result
}
