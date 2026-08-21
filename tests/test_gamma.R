library(biodivchange)

X <- matrix(
  c(1, 1, 1, 1,
    4, 0, 0, 0,
    1, 1, 0, 0),
  nrow = 3,
  byrow = TRUE,
  dimnames = list(c("even", "single", "two"), paste0("sp", 1:4))
)

prepared <- data_prepare(
  X,
  dates = as.Date(c("2001-01-01", "2001-01-02", "2001-01-03")),
  coords = cbind(x = 1:3, y = 4:6),
  groupby = c("A", "A", "B")
)

gamma <- div_gamma(prepared, q = c(0, 1, 2))
stopifnot(
  identical(
    names(gamma),
    c("sample", "group", "date", "x", "y", "scale", "index", "q", "value")
  ),
  identical(unique(gamma$sample), c("A", "B")),
  identical(unique(gamma$group), c("A", "B")),
  identical(unique(gamma$scale), "gamma"),
  all(is.na(gamma$date)),
  all(is.na(gamma$x)),
  all(is.na(gamma$y))
)

pooled <- rbind(
  A = colSums(X[c("even", "single"), , drop = FALSE]),
  B = colSums(X["two", , drop = FALSE])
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

overall_gamma <- div_gamma(data_prepare(X), q = c(0, 1, 2))
stopifnot(
  identical(unique(overall_gamma$sample), "pool"),
  all(is.na(overall_gamma$group)),
  nrow(overall_gamma) == 3L
)

# Raw pooling must differ from averaging relative abundances when sample totals
# are unequal.
unequal <- matrix(c(9, 1, 0, 1), nrow = 2, byrow = TRUE)
unequal_gamma <- div_gamma(
  data_prepare(unequal, groupby = c("G", "G")),
  q = c(0, 1, 2)
)
if (requireNamespace("vegan", quietly = TRUE)) {
  unequal_pool <- matrix(colSums(unequal), nrow = 1)
  unequal_expected <- c(
    vegan::specnumber(unequal_pool),
    exp(vegan::diversity(unequal_pool, index = "shannon")),
    vegan::diversity(unequal_pool, index = "invsimpson")
  )
  stopifnot(isTRUE(all.equal(
    unequal_gamma$value, unequal_expected,
    tolerance = 1e-12, check.attributes = FALSE
  )))

  equal_gamma <- div_gamma(
    data_prepare(
      unequal,
      groupby = c("G", "G"),
      weighting = "equal"
    ),
    q = c(0, 1, 2)
  )
  equal_pool <- matrix(colMeans(unequal / rowSums(unequal)), nrow = 1)
  equal_expected <- c(
    vegan::specnumber(equal_pool),
    exp(vegan::diversity(equal_pool, index = "shannon")),
    vegan::diversity(equal_pool, index = "invsimpson")
  )
  stopifnot(
    isTRUE(all.equal(
      equal_gamma$value, equal_expected,
      tolerance = 1e-12, check.attributes = FALSE
    )),
    !isTRUE(all.equal(equal_gamma$value, unequal_gamma$value))
  )
}

gamma_wide <- as_wide(gamma)
stopifnot(
  nrow(gamma_wide) == 2L,
  identical(unique(gamma_wide$scale), "gamma"),
  all(c("hill_q0", "hill_q1", "hill_q2") %in% names(gamma_wide))
)
