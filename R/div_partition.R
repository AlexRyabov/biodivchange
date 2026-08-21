#' Multiplicative partition of taxonomic diversity
#'
#' Calculate aggregated alpha, gamma, and beta Hill diversity for every group.
#' The calculation uses cell probabilities `c_ki = w_k * p_ki`, where `p_ki`
#' is the within-sample relative abundance and `w_k` is the sample weight set by
#' [data_prepare()]. Partition beta diversity is `gamma / alpha`.
#'
#' @param data A `biodiv_data` object returned by [data_prepare()].
#' @param q Numeric vector of finite diversity orders greater than or equal to
#'   zero.
#' @return A tidy long-format data frame containing `"alpha"`, `"gamma"`, and
#'   `"beta"` in the `scale` column.
#' @export
div_partition <- function(data, q = c(0, 1, 2)) {
  .validate_biodiv_data(data)
  q <- .validate_q(q)
  .partition_long(data, q, c("alpha", "gamma", "beta"))
}
