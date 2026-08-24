#' Multiplicative partition of taxonomic diversity
#'
#' Calculate aggregated alpha, gamma, and beta Hill diversity for the complete
#' data set or for groups selected when the function is called.
#' The calculation uses cell probabilities `c_ki = w_k * p_ki`, where `p_ki`
#' is the within-sample relative abundance and `w_k` is the sample weight set by
#' [data_prepare()]. Partition beta diversity is `gamma / alpha`.
#'
#' @param data A `biodiv_data` object returned by [data_prepare()].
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
#'     \item{scale}{Diversity scale; one of `"alpha"`, `"beta"`, or
#'       `"gamma"`.}
#'     \item{index}{Diversity index name; currently `"hill"`.}
#'     \item{q}{Diversity order.}
#'     \item{value}{Calculated Hill-number diversity value. For `"beta"`, this
#'       is `gamma / alpha`.}
#'   }
#' @export
div_beta_gamma <- function(data, q = c(0, 1, 2), group_by = NULL) {
  .validate_biodiv_data(data)
  q <- .validate_q(q)
  group <- .resolve_group_by(data, group_by)
  groups <- .group_structure(group, nrow(data$relative))
  weights <- .normalise_group_weights(data$weights, groups)
  .partition_long(
    data,
    q,
    c("alpha", "beta", "gamma"),
    groups,
    weights
  )
}
