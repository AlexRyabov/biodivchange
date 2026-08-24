#' Sample-level alpha diversity profile
#'
#' Calculate sample-level Hill-number alpha diversity for a sequence of
#' diversity orders and return the result in wide profile format.
#'
#' This is a convenience wrapper around [div_alpha()] followed by [as_wide()].
#'
#' @param data A `biodiv_data` object returned by [data_prepare()].
#' @param q Numeric vector of finite diversity orders greater than or equal to
#'   zero. Defaults to `seq(0, 2, by = 0.25)`.
#'
#' @return A wide-format data frame with columns:
#'   \describe{
#'     \item{sample}{Sample identifier.}
#'     \item{metadata columns}{All metadata columns supplied to
#'       [data_prepare()].}
#'     \item{scale}{Diversity scale; always `"alpha"` for
#'       `div_alpha_profile()`.}
#'     \item{generated value columns}{Numeric Hill-number diversity columns,
#'       one for each requested diversity order, named `hill_q<q>`.}
#'   }
#' @export
div_alpha_profile <- function(data, q = seq(0, 2, by = 0.25)) {
  as_wide(div_alpha(data, q = q))
}
