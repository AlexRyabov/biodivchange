#' Sample-level compositional uniqueness
#'
#' Calculate how unique each sample is relative to the other samples in its
#' group. For a focal sample `j` and another sample `k`, the pairwise index is
#' the asymmetric Ruggiero dissimilarity: the share of `j` that is not shared
#' with `k`. Uniqueness `U` is the mean of this index over the other samples in
#' the same group, so a sample is never compared with itself (Meijer et al.,
#' eq. 5 and 7).
#'
#' Calculations use the abundance matrix stored by [data_prepare()]. Sample
#' weights set by `weighting` are not used, because each pair is compared
#' directly.
#'
#' @details
#' With `a_jk` the amount that samples `j` and `k` share and `b_jk` the amount
#' of `j` that `k` does not hold, the pairwise index is `b_jk / (a_jk + b_jk)`.
#' Shared amounts are calculated with the sum-of-minimums identity
#' `sum_s min(x_js, x_ks) = (N_j + N_k - D_jk) / 2`, where `N` are sample totals
#' and `D` is the Manhattan distance.
#'
#' The supported indices are:
#' \describe{
#'   \item{`"U_pa"`}{Incidence-based uniqueness. Abundances are converted to
#'     presence/absence, so `b_jk / (a_jk + b_jk)` counts species.}
#'   \item{`"U_ab"`}{Abundance-weighted uniqueness, the abundance-based
#'     extension `sum_s (x_js - min(x_js, x_ks)) / N_j` (Baselga and
#'     Gomez-Rodriguez 2026, Eq. 10; Meijer et al., eq. 2).}
#'   \item{`"U_uns"`}{Unshared-species component of `"U_ab"`: the share of the
#'     focal sample's individuals that belong to species the other sample
#'     lacks.}
#'   \item{`"U_sur"`}{Shared-species surplus component of `"U_ab"`: the share
#'     of the focal sample's individuals that exceed the abundance of the same
#'     species in the other sample. `U_ab = U_uns + U_sur` (Meijer et al.,
#'     eq. 3, 4 and 10).}
#' }
#' See [div_uniq_split()] for the pairwise components and
#' [div_uniq_species()] for species contributions.
#'
#' @param data A `biodiv_data` object returned by [data_prepare()].
#' @param index Character vector of uniqueness indices: any of `"U_pa"`,
#'   `"U_ab"` (default), `"U_uns"`, and `"U_sur"`.
#' @param group_by Optional metadata column name, vector of metadata column
#'   names, or external vector with one value per sample. Multiple metadata
#'   columns are combined with `"."`. Existing metadata names take precedence
#'   over interpreting a character vector as external values. When `NULL`, all
#'   samples form one group. Samples are compared only within their group, and
#'   every group must contain at least two samples.
#'
#' @return A tidy long-format data frame with columns:
#'   \describe{
#'     \item{group}{Group label. When `group_by = NULL`, all samples are
#'       returned as group `"all"`.}
#'     \item{sample}{Sample identifier.}
#'     \item{index}{Uniqueness index name, for example `"U_ab"`.}
#'     \item{value}{Mean uniqueness over the other samples in the group,
#'       between 0 and 1.}
#'   }
#'   Uniqueness indices are not Hill numbers, so the result has no `q` column
#'   and is not supported by [as_wide()].
#'
#' @references Baselga, A. and Gomez-Rodriguez, C. (2026). Ecological
#'   uniqueness: New measures to reconcile method with concept. Global Ecology
#'   and Biogeography, 35(9), e70302. \doi{10.1111/geb.70302}
#'
#'   Koleff, P., Gaston, K. J., and Lennon, J. J. (2003). Measuring beta
#'   diversity for presence-absence data. Journal of Animal Ecology, 72(3),
#'   367-382. \doi{10.1046/j.1365-2656.2003.00710.x}
#'
#'   Meijer, K. J., Hillebrand, H., Bijleveld, A. I., Franken, O., Govers,
#'   L. L., van der Heide, T., Olff, H., and Ryabov, A. (in preparation).
#'   Extending ecological uniqueness: Abundance weighting, species
#'   contributions, and management applications.
#'
#'   Ruggiero, A., Lawton, J. H., and Blackburn, T. M. (1998). The geographic
#'   ranges of mammalian species in South America: Spatial patterns in
#'   environmental resistance and anisotropy. Journal of Biogeography, 25(6),
#'   1093-1103. \doi{10.1046/j.1365-2699.1998.00253.x}
#'
#' @export
div_uniq <- function(data, index = "U_ab", group_by = NULL) {
  .validate_biodiv_data(data)
  index <- .resolve_uniq_index(index)
  groups <- .uniq_groups(data, group_by)

  blocks <- lapply(seq_along(groups$names), function(group_id) {
    rows <- which(groups$id == group_id)
    pairs <- .uniq_pairwise(data$abundance[rows, , drop = FALSE])
    values <- vapply(index, function(name) {
      rowSums(pairs[[name]]) / (length(rows) - 1L)
    }, numeric(length(rows)))
    values <- matrix(values, nrow = length(rows))
    n_index <- length(index)
    data.frame(
      group = rep(groups$output[group_id], length(rows) * n_index),
      sample = rep(data$sample_id[rows], each = n_index),
      index = rep(index, times = length(rows)),
      value = as.vector(t(values)),
      stringsAsFactors = FALSE,
      check.names = FALSE
    )
  })

  result <- do.call(rbind, blocks)
  rownames(result) <- NULL
  result
}

.uniq_index_names <- c("U_pa", "U_ab", "U_uns", "U_sur")

.resolve_uniq_index <- function(index) {
  if (!is.character(index) || length(index) == 0L || anyNA(index) ||
      any(index == "")) {
    .stop_bad("`index` must be a non-empty character vector.")
  }
  if (!all(index %in% .uniq_index_names)) {
    .stop_bad(
      "`index` must contain only \"U_pa\", \"U_ab\", \"U_uns\", or \"U_sur\"."
    )
  }
  unique(index)
}

.uniq_groups <- function(data, group_by) {
  group <- .resolve_group_by(data, group_by)
  groups <- .group_structure(group, nrow(data$abundance))
  too_small <- groups$names[groups$sizes < 2]
  if (length(too_small) > 0L) {
    .stop_bad(sprintf(
      "Uniqueness needs at least two samples per group; too few samples in group%s: %s.",
      if (length(too_small) == 1L) "" else "s",
      paste(too_small, collapse = ", ")
    ))
  }
  groups
}

# Pairwise uniqueness matrices for one group. Rows are the focal sample and
# columns the sample it is compared with; the diagonal is zero. data_prepare()
# guarantees that every sample has a positive total.
.uniq_pairwise <- function(x) {
  totals <- rowSums(x)
  presence <- (x > 0) * 1
  richness <- rowSums(presence)

  # Shared individuals via the sum-of-minimums identity
  manhattan <- as.matrix(stats::dist(x, method = "manhattan"))
  shared <- (outer(totals, totals, "+") - manhattan) / 2
  # Individuals of the focal sample that belong to species the other holds
  matched_species <- x %*% t(presence)
  shared_species <- presence %*% t(presence)

  pa <- (richness - shared_species) / richness
  uns <- (totals - matched_species) / totals
  sur <- pmax((matched_species - shared) / totals, 0)
  ab <- uns + sur

  result <- list(U_pa = pa, U_ab = ab, U_uns = uns, U_sur = sur)
  lapply(result, function(m) {
    diag(m) <- 0
    dimnames(m) <- list(rownames(x), rownames(x))
    m
  })
}
