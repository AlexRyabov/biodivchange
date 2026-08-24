library(biodivchange)

X <- matrix(
  c(1, 1, 1, 1,
    4, 0, 0, 0,
    1, 1, 0, 0),
  nrow = 3,
  byrow = TRUE,
  dimnames = list(c("even", "single", "two"), paste0("sp", 1:4))
)

metadata <- data.frame(
  date = as.Date(c("2001-01-01", "2001-01-02", "2001-01-03")),
  area = c("A", "A", "B")
)
prepared <- data_prepare(X, metadata = metadata)

profile <- div_alpha_profile(prepared)
expected_default <- as_wide(div_alpha(prepared, q = seq(0, 2, by = 0.25)))

stopifnot(
  identical(profile, expected_default),
  nrow(profile) == nrow(X),
  identical(
    names(profile),
    c("sample", "date", "area", "scale",
      "hill_q0", "hill_q0.25", "hill_q0.5", "hill_q0.75",
      "hill_q1", "hill_q1.25", "hill_q1.5", "hill_q1.75", "hill_q2")
  ),
  all.equal(profile$hill_q0, c(4, 1, 2)),
  all.equal(profile$hill_q1, c(4, 1, 2)),
  all.equal(profile$hill_q2, c(4, 1, 2))
)

custom_q <- c(0, 0.5, 1, 2)
custom_profile <- div_alpha_profile(prepared, q = custom_q)
expected_custom <- as_wide(div_alpha(prepared, q = custom_q))

stopifnot(
  identical(custom_profile, expected_custom),
  identical(
    names(custom_profile),
    c("sample", "date", "area", "scale",
      "hill_q0", "hill_q0.5", "hill_q1", "hill_q2")
  )
)
