#' Sample-level functional alpha diversity profile
#'
#' Calculate sample-level functional Hill-number alpha diversity for a sequence of
#' diversity orders and return the result in wide profile format.
#'
#' This is a convenience wrapper around [f_div_alpha()] followed by [as_wide()].
#'
#' @param data A `biodiv_data` object returned by [data_prepare()].
#' @param d A square distance matrix of pairwise functional distances between species. The row and column names must match the column names of the abundance matrix in `data`.
#' @param q Numeric vector of finite diversity orders greater than or equal to
#'   zero. Defaults to `seq(0, 2, by = 0.25)`.
#'@param tau A positive number or one of "mean", "min", or "max". Default is "mean". If a number, it is the threshold for truncating the distance matrix. If "mean", the threshold is the abundance-weighted mean distance in the pooled samples (see the Details of [f_div_alpha()]). If "min" or "max", it is the smallest or largest off-diagonal distance in `d`, using the species shared by `data` and `d`. With "min", all different species count as fully distinct, so the results equal taxonomic diversity.
#' 
#' @return A wide-format data frame with columns:
#'   \describe{
#'     \item{sample}{Sample identifier.}
#'     \item{scale}{Diversity scale; always `"alpha"` for
#'       `f_div_alpha_profile()`.}
#'     \item{tau}{Inputted argument for tau. If numeric it will match `tau_value`}
#'     \item{tau_value}{The value for tau used in the calculation of functional alpha diversity.}
#'     \item{generated value columns}{Numeric Hill-number diversity columns,
#'       one for each requested diversity order, named `functional_hill_q<q>`.}
#'   }
#' @export
f_div_alpha_profile <- function(data, d, q = seq(0, 2, by = 0.25), tau = "mean") {
  as_wide(f_div_alpha(data,d = d, q = q, tau = tau))
}
