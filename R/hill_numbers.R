.hill_numbers <- function(p, q) {
  values <- matrix(
    NA_real_,
    nrow = nrow(p),
    ncol = length(q),
    dimnames = list(rownames(p), paste0("q", q))
  )

  q0_col <- match(0, q, nomatch = 0L)
  q1_col <- match(1, q, nomatch = 0L)

  if (q0_col > 0L || q1_col > 0L) {
    positive <- p > 0
  }
  if (q0_col > 0L) {
    values[, q0_col] <- rowSums(positive)
  }
  if (q1_col > 0L) {
    plogp <- matrix(0, nrow = nrow(p), ncol = ncol(p))
    plogp[positive] <- p[positive] * log(p[positive])
    values[, q1_col] <- exp(-rowSums(plogp))
  }

  other_cols <- which(q != 0 & q != 1)
  for (j in other_cols) {
    q_value <- q[j]
    values[, j] <- rowSums(p^q_value)^(1 / (1 - q_value))
  }

  values
}
