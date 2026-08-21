#' Sample-level taxonomic alpha diversity
#'
#' Calculate observed Hill numbers independently for every sample. For relative
#' species abundances `p`, the Hill number is
#' `(sum(p^q))^(1 / (1 - q))`; the analytic limit at `q = 1` is
#' `exp(-sum(p * log(p)))`. Thus `q = 0`, `q = 1`, and `q = 2` are species
#' richness, exponential Shannon diversity, and inverse Simpson concentration.
#'
#' Calculations use the relative-abundance matrix prepared once by
#' [data_prepare()]. There is no loop over samples or taxa.
#'
#' @param data A `biodiv_data` object returned by [data_prepare()].
#' @param q Numeric vector of finite diversity orders greater than or equal to
#'   zero.
#'
#' @return A long-format data frame with columns `sample`, `group`, `date`, `x`,
#'   `y`, `scale`, `index`, `q`, and `value`. For this function, `scale` is
#'   always `"alpha"`.
#'
#' @references Gotelli, N. J., Chao, A., and Colwell, R. K. (2024).
#'   Measuring and Estimating Species Richness, Taxonomic and Phylogenetic
#'   Diversity, and Related Biotic (Dis)similarity Indices From Sampling Data.
#'   Encyclopedia of Biodiversity, 3rd edition, 5, 314-339.
#'
#' @export
div_alpha <- function(data, q = c(0, 1, 2)) {
  .validate_biodiv_data(data)
  q <- .validate_q(q)

  p <- data$relative
  values <- .hill_numbers(p, q)

  metadata <- data$metadata
  n_q <- length(q)
  q_long <- rep(q, times = nrow(p))

  data.frame(
    sample = rep(metadata$sample, each = n_q),
    group = rep(metadata$group, each = n_q),
    date = rep(metadata$date, each = n_q),
    x = rep(metadata$x, each = n_q),
    y = rep(metadata$y, each = n_q),
    scale = rep("alpha", nrow(p) * n_q),
    index = rep("hill", nrow(p) * n_q),
    q = q_long,
    value = as.vector(t(values)),
    stringsAsFactors = FALSE,
    check.names = FALSE
  )
}
