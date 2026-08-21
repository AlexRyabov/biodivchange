#' Multiplicative taxonomic beta diversity
#'
#' Calculate effective community differentiation as partition gamma diversity
#' divided by partition alpha diversity for every group and diversity order.
#'
#' @param data A `biodiv_data` object returned by [data_prepare()].
#' @param q Numeric vector of finite diversity orders greater than or equal to
#'   zero.
#' @return A tidy long-format data frame whose `scale` is `"beta"`.
#' @export
div_beta <- function(data, q = c(0, 1, 2)) {
  .validate_biodiv_data(data)
  q <- .validate_q(q)
  .partition_long(data, q, "beta")
}
