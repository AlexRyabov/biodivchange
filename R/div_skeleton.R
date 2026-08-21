#' Diversity profile
#'
#' Reserved public API for Hill-number diversity profiles over a sequence of
#' diversity orders.
#'
#' @param data A `biodiv_data` object returned by [data_prepare()].
#' @param q Numeric vector defining the diversity profile.
#' @param scale Diversity scale to profile.
#' @return This function currently signals that it is not implemented.
#' @export
div_profile <- function(data, q = seq(0, 3, by = 0.25),
                        scale = c("alpha", "gamma", "beta")) {
  .not_implemented("div_profile")
}
