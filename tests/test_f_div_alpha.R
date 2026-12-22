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
metadata <- data.frame(
  date = dates,
  x = 1:3,
  y = 4:6,
  area = c("A", "A", "B")
)
prepared <- data_prepare(X, metadata = metadata)

stopifnot(
  all.equal(unname(rowSums(prepared$relative)), rep(1, 3)),
  identical(prepared$abundance, X * 1),
  identical(names(prepared$metadata), names(metadata)),
  all(vapply(
    names(metadata),
    function(name) identical(prepared$metadata[[name]], metadata[[name]]),
    logical(1)
  )),
  identical(prepared$sample_id, rownames(X)),
  identical(prepared$weighting, "equal"),
  all.equal(unname(prepared$weights), rep(1, 3))
)

D <- matrix(
  c(0, 0.5, 1, 1,
    0.5, 0, 1, 1,
    1, 1, 0, 0.5,
    1, 1, 0.5, 0),
  nrow = 4,
  byrow = TRUE,
  dimnames = list(paste0("sp", 1:4), paste0("sp", 1:4))
)

alpha <- f_div_alpha(data = prepared, q = c(0, 1, 2), tau = "mean", d = D)
stopifnot(
  identical(
    names(alpha),
    c("sample", "scale", "index", "q", "tau", "tau_value", "value")
  ),
  nrow(alpha) == 9L,
  all.equal(alpha$value[alpha$sample == "even"], c(4, 4, 4)),
  all.equal(alpha$value[alpha$sample == "single"], c(1, 1, 1)),
  all.equal(alpha$value[alpha$sample == "two"], c(2, 2, 2)),
  identical(unique(alpha$scale), "alpha"),
  identical(unique(alpha$index), "functional_hill")
)


if (requireNamespace(c("dplyr", "tidyr"), quietly = TRUE)) {
  community_data <- as.data.frame(
    cbind(
      species = c("Sp1", "Sp2", "Sp3", "Sp4"),
      n = c(20, 15, 10, 5)
    )
  ) |>
    dplyr::mutate(n = as.numeric(n)) |>
    tidyr::pivot_wider(names_from = species, values_from = n)

  prepared <- data_prepare(community_data)

  Sf <- as.matrix(
    cbind(
      Sp1 = c(0, 2, 8, 8),
      Sp2 = c(2, 0, 8, 8),
      Sp3 = c(8, 8, 0, 6),
      Sp4 = c(8, 8, 6, 0)
    )
  )
  rownames(Sf) <- colnames(Sf)

  fhill_min <- f_div_alpha(data = prepared, d = Sf, q = c(0, 1, 2), tau = "min")
  fhill_mean <- f_div_alpha(data = prepared, d = Sf, q = c(0, 1, 2), tau = "mean")
  fhill_max <- f_div_alpha(data = prepared, d = Sf, q = c(0, 1, 2), tau = "max")

  stopifnot(
    all.equal(fhill_min$value, c(4, 3.60, 3.33), tolerance = 1e-2),
    all.equal(fhill_mean$value, c(3.32, 2.70, 2.37), tolerance = 1e-2),
    all.equal(fhill_max$value, c(2.70, 2.29, 2.04), tolerance = 1e-2)
  )

  hill_min <- div_alpha(data = prepared, q = c(0, 1, 2))
  stopifnot(
    all.equal(hill_min$value, fhill_min$value)
  )
}

if (requireNamespace(c("mFD"), quietly = TRUE)) {
 ## Calculate hill metrics
  mFD_alpha.hill <-
    mFD::alpha.fd.hill(
      asb_sp_w = prepared$abundance,
      sp_dist = Sf,
      tau = "mean",
      q = c(0, 1, 2)
    )
  
  # mFD calculates tau mean differently (takes the mean of the full matrix including the diagonal.)
  fhill_mean <- f_div_alpha(data = prepared, d = Sf, q = c(0, 1, 2), tau = 5)
  stopifnot(
  all.equal(as.vector(mFD_alpha.hill$asb_FD_Hill), fhill_mean$value)
  )
}

if (requireNamespace(c("mFD"), quietly = TRUE)) {
  data("fruits_traits", package = "mFD")
  data("baskets_fruits_weights", package = "mFD")
  data("fruits_traits_cat", package = "mFD")

  fruits_gower <- mFD::funct.dist(
    sp_tr = fruits_traits,
    tr_cat = fruits_traits_cat,
    metric = "gower"
  )

  baskets_FD2max <- mFD::alpha.fd.hill(
  asb_sp_w = baskets_fruits_weights, 
  sp_dist  = fruits_gower, 
  tau      = "max", 
  q        = 2)

  baskets_FD2mean <- mFD::alpha.fd.hill(
  asb_sp_w = baskets_fruits_weights, 
  sp_dist  = fruits_gower, 
  tau      = "mean", 
  q        = 2)

  baskets_hill_max <- f_div_alpha(data = data_prepare(baskets_fruits_weights), d = as.matrix(fruits_gower), q = 2, tau = "max")
  baskets_hill_mean <- f_div_alpha(data = data_prepare(baskets_fruits_weights), d = as.matrix(fruits_gower), q = 2, tau = baskets_FD2mean$tau_dist) # calculation of mean differs, so we use the tau value calculated by mFD to compare results

  # species richness
  baskets_summary    <- mFD::asb.sp.summary(baskets_fruits_weights)
  baskets_fruits_occ <- baskets_summary$"asb_sp_occ"

  baskets_FD0mean <- mFD::alpha.fd.hill(
  asb_sp_w = baskets_fruits_occ, 
  sp_dist  = fruits_gower, 
  tau      = "mean", 
  q        = 0)

  baskets_hill0_mean <- f_div_alpha(data = data_prepare(baskets_fruits_occ), d = as.matrix(fruits_gower), q = 0, tau = baskets_FD2mean$tau_dist) # calculation of mean differs, so we use the tau value calculated by mFD to compare results

  stopifnot(
    all.equal(as.vector(baskets_FD2max$asb_FD_Hill), baskets_hill_max$value),
    all.equal(as.vector(baskets_FD2mean$asb_FD_Hill), baskets_hill_mean$value),
    all.equal(as.vector(baskets_FD0mean$asb_FD_Hill), baskets_hill0_mean$value)
  )
}




zero_tau_error <- try(f_div_alpha(data = prepared, d = Sf, q = c(0, 1, 2), tau = 0), silent = TRUE)

rownames(Sf) <- c("Sp5", "Sp6", "Sp7", "Sp8")
colnames(Sf) <- c("Sp5", "Sp6", "Sp7", "Sp8")
mismatch_species_error <- try(f_div_alpha(data = prepared, d = Sf, q = c(0, 1, 2), tau = "mean"), silent = TRUE)

alpha_wide <- as_wide(alpha)
stopifnot(
  identical(
    names(alpha_wide),
    c("sample", "scale", "tau", "tau_value", "functional_hill_q0", "functional_hill_q1", "functional_hill_q2")
  ),
  nrow(alpha_wide) == nrow(X),
  all.equal(alpha_wide$functional_hill_q0, c(4, 1, 2)),
  all.equal(alpha_wide$functional_hill_q1, c(4, 1, 2)),
  all.equal(alpha_wide$functional_hill_q2, c(4, 1, 2))
)

# tau = "mean" pools samples with the weights set by data_prepare()
pool_mat <- matrix(
  c(40, 10, 0, 50,
    1, 1, 2, 0),
  nrow = 2, byrow = TRUE,
  dimnames = list(c("large", "small"), paste0("sp", 1:4))
)
pool_equal <- colMeans(pool_mat / rowSums(pool_mat))
pool_abundance <- colSums(pool_mat) / sum(pool_mat)
stopifnot(
  all.equal(
    unique(f_div_alpha(data_prepare(pool_mat), D)$tau_value),
    as.vector(pool_equal %*% D %*% pool_equal)
  ),
  all.equal(
    unique(f_div_alpha(data_prepare(pool_mat, weighting = "abundance"), D)$tau_value),
    as.vector(pool_abundance %*% D %*% pool_abundance)
  )
)

# tau = "min" equals taxonomic diversity, also when two species have distance 0
D_zero <- D
D_zero["sp1", "sp2"] <- D_zero["sp2", "sp1"] <- 0
pool_data <- data_prepare(pool_mat)
stopifnot(
  all.equal(
    f_div_alpha(pool_data, D_zero, q = c(0, 0.5, 1, 2), tau = "min")$value,
    div_alpha(pool_data, q = c(0, 0.5, 1, 2))$value
  ),
  # With any other tau, the two species count as one
  all.equal(
    f_div_alpha(pool_data, D_zero, q = 0, tau = 0.5)$value,
    c(2, 2)
  )
)
