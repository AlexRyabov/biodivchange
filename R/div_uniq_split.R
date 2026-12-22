#' Split abundance-weighted uniqueness into unshared-species and surplus parts
#'
#' Calculate all four uniqueness indices of [div_uniq()] for every sample and,
#' optionally, the pairwise components behind them.
#'
#' For a focal sample `j` and another sample `k`, the abundance-weighted
#' Ruggiero dissimilarity (Baselga and Gomez-Rodriguez 2026, Eq. 10) is the
#' share of `j`'s individuals that `k` does not match. Every unmatched
#' individual is one of two kinds, so the index splits exactly into two
#' non-negative, asymmetric parts.
#'
#' @details
#' \describe{
#'   \item{Unshared species (`uns`)}{The share of `j`'s individuals that belong
#'     to species `k` lacks.}
#'   \item{Shared-species surplus (`sur`)}{The share of `j`'s individuals that
#'     are a surplus over `k` in species that `k` also holds.}
#' }
#' Averaging over the other samples in the group gives
#' `U_ab = U_uns + U_sur` (Meijer et al., eq. 3-6 and 10). The incidence-based uniqueness `U_pa` is returned
#' alongside, because `U_uns` weights each species by its relative abundance in
#' the focal sample, whereas `U_pa` measures species identity on its own.
#'
#' @param pairs Logical. If `TRUE`, also return the pairwise unshared-species
#'   and shared-species surplus values.
#' @inheritParams div_uniq
#'
#' @return If `pairs = FALSE`, a tidy long-format data frame as returned by
#'   [div_uniq()], with indices `"U_pa"`, `"U_ab"`, `"U_uns"`, and `"U_sur"`.
#'   Results have no `q` column and are not supported by [as_wide()].
#'   If `pairs = TRUE`, a list with components:
#'   \describe{
#'     \item{uniqueness}{The data frame described above.}
#'     \item{pairs}{A tidy long-format data frame with columns `group`,
#'       `sample_id1` (focal sample), `sample_id2` (compared sample), `index`
#'       (`"uns"` or `"sur"`), and `value`. Both directions
#'       of every pair are returned, because the components are asymmetric.}
#'   }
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
div_uniq_split <- function(data, group_by = NULL, pairs = FALSE) {
  pairs <- .validate_flag(pairs, "pairs")
  uniqueness <- div_uniq(data, index = .uniq_index_names, group_by = group_by)
  if (!pairs) {
    return(uniqueness)
  }

  groups <- .uniq_groups(data, group_by)
  blocks <- lapply(seq_along(groups$names), function(group_id) {
    rows <- which(groups$id == group_id)
    matrices <- .uniq_pairwise(data$abundance[rows, , drop = FALSE])
    ids <- data$sample_id[rows]
    pair_index <- which(diag(length(rows)) == 0, arr.ind = TRUE)
    pair_index <- pair_index[order(pair_index[, 1L], pair_index[, 2L]), ,
                             drop = FALSE]
    n_pairs <- nrow(pair_index)
    data.frame(
      group = rep(groups$output[group_id], 2L * n_pairs),
      sample_id1 = rep(ids[pair_index[, 1L]], each = 2L),
      sample_id2 = rep(ids[pair_index[, 2L]], each = 2L),
      index = rep(c("uns", "sur"), times = n_pairs),
      value = as.vector(rbind(
        matrices$U_uns[pair_index],
        matrices$U_sur[pair_index]
      )),
      stringsAsFactors = FALSE,
      check.names = FALSE
    )
  })
  pair_result <- do.call(rbind, blocks)
  rownames(pair_result) <- NULL

  list(uniqueness = uniqueness, pairs = pair_result)
}
