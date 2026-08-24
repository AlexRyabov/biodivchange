library(biodivchange)

gamma_only <- function(data, q, group_by = NULL) {
  result <- div_beta_gamma(data, q, group_by = group_by)
  result[result$scale == "gamma", , drop = FALSE]
}

X <- matrix(
  c(1, 1, 1, 1,
    4, 0, 0, 0,
    1, 1, 0, 0),
  nrow = 3,
  byrow = TRUE,
  dimnames = list(c("even", "single", "two"), paste0("sp", 1:4))
)
area <- c("A", "A", "B")
prepared <- data_prepare(X, metadata = data.frame(area = area))

gamma <- gamma_only(prepared, q = c(0, 1, 2), group_by = "area")
stopifnot(
  identical(names(gamma), c("group", "scale", "index", "q", "value")),
  identical(unique(gamma$group), c("A", "B")),
  identical(unique(gamma$scale), "gamma")
)

relative <- X / rowSums(X)
pooled <- rbind(
  A = colMeans(relative[c("even", "single"), , drop = FALSE]),
  B = relative["two", , drop = FALSE]
)
if (requireNamespace("vegan", quietly = TRUE)) {
  expected_gamma <- cbind(
    vegan::specnumber(pooled),
    exp(vegan::diversity(pooled, index = "shannon")),
    vegan::diversity(pooled, index = "invsimpson")
  )
  observed_gamma <- matrix(gamma$value, nrow = nrow(pooled), byrow = TRUE)
  stopifnot(isTRUE(all.equal(
    observed_gamma, expected_gamma,
    tolerance = 1e-12, check.attributes = FALSE
  )))
}

overall_gamma <- gamma_only(data_prepare(X), q = c(0, 1, 2))
stopifnot(
  identical(unique(overall_gamma$group), "all"),
  nrow(overall_gamma) == 3L
)

# Abundance weighting reproduces raw pooling; equal weighting averages sample
# compositions before gamma diversity is calculated.
unequal <- matrix(c(9, 1, 0, 1), nrow = 2, byrow = TRUE)
unequal_gamma <- gamma_only(data_prepare(unequal), q = c(0, 1, 2))
if (requireNamespace("vegan", quietly = TRUE)) {
  unequal_pool <- matrix(colMeans(unequal / rowSums(unequal)), nrow = 1)
  unequal_expected <- c(
    vegan::specnumber(unequal_pool),
    exp(vegan::diversity(unequal_pool, index = "shannon")),
    vegan::diversity(unequal_pool, index = "invsimpson")
  )
  stopifnot(isTRUE(all.equal(
    unequal_gamma$value, unequal_expected,
    tolerance = 1e-12, check.attributes = FALSE
  )))

  abundance_gamma <- gamma_only(
    data_prepare(unequal, weighting = "abundance"),
    q = c(0, 1, 2)
  )
  abundance_pool <- matrix(colSums(unequal), nrow = 1)
  abundance_expected <- c(
    vegan::specnumber(abundance_pool),
    exp(vegan::diversity(abundance_pool, index = "shannon")),
    vegan::diversity(abundance_pool, index = "invsimpson")
  )
  stopifnot(
    isTRUE(all.equal(
      abundance_gamma$value, abundance_expected,
      tolerance = 1e-12, check.attributes = FALSE
    )),
    !isTRUE(all.equal(abundance_gamma$value, unequal_gamma$value))
  )
}

gamma_wide <- as_wide(gamma)
stopifnot(
  nrow(gamma_wide) == 2L,
  identical(unique(gamma_wide$scale), "gamma"),
  all(c("hill_q0", "hill_q1", "hill_q2") %in% names(gamma_wide))
)
