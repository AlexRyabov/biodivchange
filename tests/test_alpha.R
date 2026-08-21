library(biodivchange)

X <- matrix(
  c(1, 1, 1, 1,
    4, 0, 0, 0,
    1, 1, 0, 0),
  nrow = 3,
  byrow = TRUE,
  dimnames = list(c("even", "single", "two"), paste0("sp", 1:4))
)

dates <- as.Date(c("2001-01-01", "2001-01-02", "2001-01-03"))
prepared <- data_prepare(
  X,
  dates = dates,
  coords = cbind(x = 1:3, y = 4:6),
  groupby = c("A", "A", "B")
)

stopifnot(
  all.equal(unname(rowSums(prepared$relative)), rep(1, 3)),
  identical(prepared$abundance, X * 1),
  identical(prepared$metadata$date, dates),
  identical(prepared$weighting, "abundance"),
  all.equal(unname(prepared$weights), c(0.5, 0.5, 1))
)

alpha <- div_alpha(prepared, q = c(0, 1, 2))
stopifnot(
  identical(
    names(alpha),
    c("sample", "group", "date", "x", "y", "scale", "index", "q", "value")
  ),
  nrow(alpha) == 9L,
  all.equal(alpha$value[alpha$sample == "even"], c(4, 4, 4)),
  all.equal(alpha$value[alpha$sample == "single"], c(1, 1, 1)),
  all.equal(alpha$value[alpha$sample == "two"], c(2, 2, 2)),
  identical(unique(alpha$scale), "alpha"),
  identical(unique(alpha$index), "hill")
)

empty_error <- try(data_prepare(matrix(0, nrow = 1, ncol = 2)), silent = TRUE)
stopifnot(inherits(empty_error, "try-error"))

equal <- data_prepare(X, groupby = c("A", "A", "B"), weighting = "equal")
stopifnot(
  identical(equal$weighting, "equal"),
  all.equal(unname(equal$weights), c(0.5, 0.5, 1))
)

missing_group_error <- try(
  data_prepare(X, groupby = c("A", NA, "B")),
  silent = TRUE
)
stopifnot(inherits(missing_group_error, "try-error"))

alpha_wide <- as_wide(alpha)
stopifnot(
  identical(
    names(alpha_wide),
    c("sample", "group", "date", "x", "y", "scale",
      "hill_q0", "hill_q1", "hill_q2")
  ),
  nrow(alpha_wide) == nrow(X),
  all.equal(alpha_wide$hill_q0, c(4, 1, 2)),
  all.equal(alpha_wide$hill_q1, c(4, 1, 2)),
  all.equal(alpha_wide$hill_q2, c(4, 1, 2))
)

if (requireNamespace("vegan", quietly = TRUE)) {
  observed <- div_alpha(prepared, q = c(0, 1, 2))
  observed <- matrix(observed$value, nrow = nrow(X), byrow = TRUE)
  expected <- cbind(
    vegan::specnumber(X),
    exp(vegan::diversity(X, index = "shannon")),
    vegan::diversity(X, index = "invsimpson")
  )
  stopifnot(isTRUE(all.equal(observed, expected, tolerance = 1e-12,
                             check.attributes = FALSE)))
}
