#' Taxonomic gamma diversity
#'
#' Calculate Hill-number gamma diversity for each group. Sample contributions
#' follow the weighting selected in [data_prepare()]. Without groups, all
#' samples form one pool.
#'
#' @param data A `biodiv_data` object returned by [data_prepare()].
#' @param q Numeric vector of finite diversity orders greater than or equal to
#'   zero.
#'
#' @return A tidy long-format data frame whose `scale` is `"gamma"`.
#'
#' @export
div_gamma <- function(data, q = c(0, 1, 2)) {
  .validate_biodiv_data(data)
  q <- .validate_q(q)
  .partition_long(data, q, "gamma")
}
