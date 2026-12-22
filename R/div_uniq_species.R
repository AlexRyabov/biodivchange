#' Species contributions to compositional uniqueness
#'
#' Split each sample's uniqueness exactly over its species for the four
#' indices of [div_uniq_split()], and summarise how much of the uniqueness of
#' a set of focus samples each species carries (species contribution to
#' uniqueness, SCU).
#'
#' @details
#' For a species `s` present in sample `j`, with `n` samples in the group:
#' \describe{
#'   \item{`r_s`}{Rarity: the share of the other samples in the group where
#'     `s` is absent, `(n - n_s) / (n - 1)`. It is the same in every sample.}
#'   \item{`u_js`}{Mean over the other samples of the share of `s`'s
#'     individuals in `j` that the other sample does not match,
#'     `max(x_js - x_ks, 0) / x_js`, counted as 0 where `s` is absent from the
#'     other sample.}
#'   \item{`p_js`, `S_j`}{Relative abundance of `s` in `j`, and the richness
#'     of `j`.}
#' }
#' The contributions `c_js` are then:
#' \describe{
#'   \item{`"U_pa"`}{`r_s / S_j`; each species counts once.}
#'   \item{`"U_uns"`}{`p_js * r_s`; weighted by the species' share of the
#'     sample's individuals.}
#'   \item{`"U_sur"`}{`p_js * u_js`.}
#'   \item{`"U_ab"`}{`p_js * (r_s + u_js)`, so `U_ab = U_uns + U_sur`. This is
#'     also the share of the sample's individuals of that species that the
#'     other samples do not match, averaged over the other samples.}
#' }
#' Within each sample the contributions sum exactly to the values returned by
#' [div_uniq()] (Meijer et al., eq. 8-10, 12 and 13). SCU follows eq. 11.
#' Results have no `q` column and are not supported by [as_wide()].
#'
#' @param focus Optional samples to summarise over, the set Q of the most
#'   unique samples for example: sample identifiers, row positions, or a
#'   logical vector with one value per sample. Default: all samples. Within
#'   each group, only the focus samples in that group are used.
#' @inheritParams div_uniq
#'
#' @return A list with components:
#'   \describe{
#'     \item{contributions}{A tidy long-format data frame with columns
#'       `group`, `sample`, `species`, `index` (`"U_pa"`, `"U_ab"`, `"U_uns"`,
#'       or `"U_sur"`), and `value`, the contribution
#'       `c_js`. Only species present in the sample are listed, because absent
#'       species contribute 0.}
#'     \item{species}{A tidy long-format data frame with one row per species
#'       present in the group and summary index, with columns `group`,
#'       `species`, `n_samples` (number of samples in the group holding the
#'       species), `rarity` (`r_s`), `index`, and `value`.
#'       Indices `"SCU_pa"`, `"SCU_ab"`, `"SCU_uns"`, and `"SCU_sur"` give the
#'       share of all uniqueness of the focus samples carried by the species;
#'       they sum to 1 within a group, like SCBD, and over all samples they
#'       favour widespread species. Indices `"per_sample_pa"`,
#'       `"per_sample_ab"`, `"per_sample_uns"`, and `"per_sample_sur"` give the
#'       mean contribution at the focus samples where the species occurs, which
#'       favours species that make the samples they occur in unique. Values are
#'       `NA` in groups without focus samples.}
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
div_uniq_species <- function(data, focus = NULL, group_by = NULL) {
  .validate_biodiv_data(data)
  groups <- .uniq_groups(data, group_by)
  in_focus <- .resolve_uniq_focus(data, focus)

  blocks <- lapply(seq_along(groups$names), function(group_id) {
    rows <- which(groups$id == group_id)
    .uniq_species_group(
      x = data$abundance[rows, , drop = FALSE],
      sample_id = data$sample_id[rows],
      in_focus = in_focus[rows],
      group = groups$output[group_id]
    )
  })

  contributions <- do.call(rbind, lapply(blocks, `[[`, "contributions"))
  species <- do.call(rbind, lapply(blocks, `[[`, "species"))
  rownames(contributions) <- NULL
  rownames(species) <- NULL
  list(contributions = contributions, species = species)
}

.resolve_uniq_focus <- function(data, focus) {
  n_samples <- nrow(data$abundance)
  if (is.null(focus)) {
    return(rep(TRUE, n_samples))
  }
  if (is.logical(focus)) {
    if (length(focus) != n_samples || anyNA(focus)) {
      .stop_bad("Logical `focus` must contain one non-missing value per sample.")
    }
    return(focus)
  }
  if (is.character(focus)) {
    unknown <- setdiff(focus, data$sample_id)
    if (length(unknown) > 0L) {
      .stop_bad(sprintf(
        "`focus` contains unknown sample identifiers: %s.",
        paste(unknown, collapse = ", ")
      ))
    }
    return(data$sample_id %in% focus)
  }
  if (is.numeric(focus)) {
    if (anyNA(focus) || any(focus != round(focus)) ||
        any(focus < 1) || any(focus > n_samples)) {
      .stop_bad("Numeric `focus` must contain row positions between 1 and the number of samples.")
    }
    return(seq_len(n_samples) %in% focus)
  }
  .stop_bad("`focus` must be NULL, sample identifiers, row positions, or a logical vector.")
}

.uniq_species_group <- function(x, sample_id, in_focus, group) {
  n <- nrow(x)
  presence <- (x > 0) * 1
  totals <- rowSums(x)
  richness <- rowSums(presence)
  occupancy <- colSums(presence)
  rarity <- (n - occupancy) / (n - 1)
  p <- x / totals

  # u_js: mean relative surplus of sample j over the other samples holding s
  u <- matrix(0, n, ncol(x), dimnames = dimnames(x))
  for (s in which(occupancy > 1)) {
    xs <- x[, s]
    surplus <- pmax(outer(xs, xs, "-"), 0)
    surplus <- sweep(surplus, 2L, xs > 0, "*")
    u[, s] <- ifelse(xs > 0, rowSums(surplus) / (xs * (n - 1)), 0)
  }

  contribution <- list(
    U_pa = sweep(presence / richness, 2L, rarity, "*"),
    U_ab = NULL,
    U_uns = sweep(p, 2L, rarity, "*"),
    U_sur = p * u
  )
  contribution$U_ab <- contribution$U_uns + contribution$U_sur
  contribution <- contribution[.uniq_index_names]

  present <- which(presence > 0, arr.ind = TRUE)
  present <- present[order(present[, 1L], present[, 2L]), , drop = FALSE]
  n_present <- nrow(present)
  n_index <- length(contribution)
  contributions <- data.frame(
    group = rep(group, n_present * n_index),
    sample = rep(sample_id[present[, 1L]], each = n_index),
    species = rep(colnames(x)[present[, 2L]], each = n_index),
    index = rep(names(contribution), times = n_present),
    value = as.vector(do.call(rbind, lapply(contribution, function(m) {
      m[present]
    }))),
    stringsAsFactors = FALSE,
    check.names = FALSE
  )

  held <- which(occupancy > 0)
  focus_rows <- which(in_focus)
  focus_presence <- colSums(presence[focus_rows, held, drop = FALSE])
  summaries <- list()
  suffix <- sub("^U_", "", names(contribution))
  for (i in seq_along(contribution)) {
    focus_values <- colSums(contribution[[i]][focus_rows, held, drop = FALSE])
    total <- sum(focus_values)
    summaries[[paste0("SCU_", suffix[i])]] <-
      if (length(focus_rows) == 0L) NA_real_ else focus_values / total
  }
  for (i in seq_along(contribution)) {
    focus_values <- colSums(contribution[[i]][focus_rows, held, drop = FALSE])
    summaries[[paste0("per_sample_", suffix[i])]] <- if (length(focus_rows) == 0L) {
      NA_real_
    } else {
      ifelse(focus_presence > 0, focus_values / focus_presence, 0)
    }
  }
  summaries <- lapply(summaries, rep_len, length.out = length(held))

  n_held <- length(held)
  n_summary <- length(summaries)
  species <- data.frame(
    group = rep(group, n_held * n_summary),
    species = rep(colnames(x)[held], each = n_summary),
    n_samples = rep(unname(occupancy[held]), each = n_summary),
    rarity = rep(unname(rarity[held]), each = n_summary),
    index = rep(names(summaries), times = n_held),
    value = as.vector(do.call(rbind, summaries)),
    stringsAsFactors = FALSE,
    check.names = FALSE
  )

  list(contributions = contributions, species = species)
}
