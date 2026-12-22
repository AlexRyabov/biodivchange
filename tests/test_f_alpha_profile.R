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

dist <- matrix(
  c(0, 0.2, 0.5, 0.6,
    0.2, 0, 0.4, 0.3,
    0.5, 0.4, 0, 0.25,
    0.6,0.3,0.25,0),
    nrow = 4,
    byrow = TRUE,
    dimnames = list(paste0("sp",1:4), paste0("sp", 1:4))
)

profile <- f_div_alpha_profile(data = prepared, d = dist)
expected_default <- as_wide(f_div_alpha(prepared,d = dist, q = seq(0, 2, by = 0.25)))

stopifnot(
  identical(profile, expected_default),
  nrow(profile) == nrow(X),
  identical(
    names(profile),
    c("sample", "scale", "tau", "tau_value", "functional_hill_q0", "functional_hill_q0.25", "functional_hill_q0.5", "functional_hill_q0.75",
      "functional_hill_q1", "functional_hill_q1.25", "functional_hill_q1.5", "functional_hill_q1.75", "functional_hill_q2")
  ),
  all.equal(profile$functional_hill_q0, c(4, 1, 2)),
  all.equal(profile$functional_hill_q1, c(4, 1, 2)),
  all.equal(profile$functional_hill_q2, c(4, 1, 2))
)

custom_q <- c(0, 0.5, 1, 2)
custom_profile <- f_div_alpha_profile(prepared, q = custom_q, d = dist)
expected_custom <- as_wide(f_div_alpha(prepared, q = custom_q, d = dist))

stopifnot(
  identical(custom_profile, expected_custom),
  identical(
    names(custom_profile),
    c("sample", "scale", "tau", "tau_value", "functional_hill_q0", "functional_hill_q0.5", "functional_hill_q1", "functional_hill_q2")
  )
)

# tau = "min" equals the taxonomic profile, also when two species have distance 0
dist_zero <- dist
dist_zero["sp1", "sp2"] <- dist_zero["sp2", "sp1"] <- 0
zero_profile <- f_div_alpha_profile(prepared, d = dist_zero, tau = "min")
taxonomic_profile <- div_alpha_profile(prepared)
stopifnot(all.equal(
  unname(as.matrix(zero_profile[grep("_q", names(zero_profile))])),
  unname(as.matrix(taxonomic_profile[grep("_q", names(taxonomic_profile))]))
))
