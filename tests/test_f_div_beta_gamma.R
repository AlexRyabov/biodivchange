library(biodivchange)

if (requireNamespace(c("mFD"), quietly = TRUE)) {
data("fruits_traits", package = "mFD")
data("baskets_fruits_weights", package = "mFD")
data("fruits_traits_cat", package = "mFD")

fruits_gower <- as.matrix(mFD::funct.dist(
  sp_tr  = fruits_traits,
  tr_cat = fruits_traits_cat,
  metric = "gower"
))
  
  bio_data <- data_prepare(baskets_fruits_weights)
  n_sites  <- nrow(bio_data$abundance)

  baskets_part_min <- f_div_beta_gamma(data = bio_data, d = fruits_gower, q = c(0,1,2), tau = "min", group_by = NULL)
  baskets_part_tax <- div_beta_gamma(data = bio_data, q = c(0,1,2), group_by = NULL)

  # Functional diversity at tau = min should revert back to taxonomic diversity

stopifnot(
  all.equal(as.vector(baskets_part_min$value), as.vector(baskets_part_tax$value))
)
cat("tau = 'min' reduces to taxonomic diversity\n")


part_mean <- f_div_beta_gamma(bio_data, d = fruits_gower, q = c(0,1,2),
                               tau = "mean", group_by = NULL)

beta_vals <- part_mean$value[part_mean$scale == "beta"]

stopifnot(all(beta_vals >= 1 - 1e-8))
stopifnot(all(beta_vals <= n_sites + 1e-8))
cat("beta bounded in [1, N] with group_by = NULL\n")

  
wide <- reshape(part_mean, idvar = c("group","q"), timevar = "scale",
                 direction = "wide", drop = c("index","tau","tau_value"))

stopifnot(all(wide$value.gamma >= wide$value.alpha - 1e-8))
cat("gamma >= alpha at every q\n")

  
q_probe <- c(0.99, 1, 1.01)
part_probe <- f_div_beta_gamma(bio_data, d = fruits_gower, q = q_probe,
                                tau = "mean", group_by = NULL)

for (sc in c("alpha", "gamma")) {
  v <- part_probe$value[part_probe$scale == sc]
  names(v) <- paste0("q", q_probe)
  stopifnot(v["q1"] <= max(v["q0.99"], v["q1.01"]) + 1e-6)
  stopifnot(v["q1"] >= min(v["q0.99"], v["q1.01"]) - 1e-6)
}
cat("q=1 sits between q=0.99 and q=1.01 (no discontinuity)\n")


part_q <- f_div_beta_gamma(bio_data, d = fruits_gower, q = c(0,1,2),
                            tau = "mean", group_by = NULL)

for (sc in c("alpha", "gamma")) {
  v <- part_q$value[part_q$scale == sc]
  stopifnot(all(diff(v) <= 1e-8))
}
cat("alpha and gamma are non-increasing in q\n")

  
singleton_group <- factor(seq_len(n_sites))  # every site its own group

part_singleton <- f_div_beta_gamma(bio_data, d = fruits_gower, q = c(0,1,2),
                                    tau = "mean", group_by = singleton_group)

wide_s <- reshape(part_singleton, idvar = c("group","q"), timevar = "scale",
                   direction = "wide", drop = c("index","tau","tau_value"))

stopifnot(isTRUE(all.equal(wide_s$value.alpha, wide_s$value.gamma, tolerance = 1e-8)))
stopifnot(all(abs(wide_s$value.beta - 1) < 1e-8))
cat("Singleton groups give alpha == gamma, beta == 1\n")


half <- factor(rep(c("A","B"), length.out = n_sites))

part_grouped <- f_div_beta_gamma(bio_data, d = fruits_gower, q = c(0,1,2),
                                  tau = "mean", group_by = half)

stopifnot(length(unique(part_grouped$group)) == 2)
stopifnot(!isTRUE(all.equal(
  sort(part_grouped$value[part_grouped$scale == "gamma"]),
  sort(rep(part_mean$value[part_mean$scale == "gamma"], 2))
)))
cat("Grouping changes gamma relative to the ungrouped case\n")

tau_by_group <- unique(part_grouped[, c("group","tau_value")])

stopifnot(
  nrow(tau_by_group) == 2L,
  all.equal(tau_by_group$tau_value, rep(part_mean$tau_value[1], 2))
)
cat("Tau_value is the same for all groups and matches the ungrouped case\n")

one_group <- factor(rep("all", n_sites))

part_one <- f_div_beta_gamma(bio_data, d = fruits_gower, q = c(0,1,2),
                              tau = "mean", group_by = one_group)

stopifnot(all.equal(
  sort(part_one$value),
  sort(part_mean$value)
))
cat("Group_by = NULL matches a single explicit group\n")
}


set.seed(369)
sp_names <- paste0("sp", 1:6)

one_site <- c(12, 0, 5, 3, 0, 8)
names(one_site) <- sp_names
identical_mat <- matrix(rep(one_site, 4), nrow = 4, byrow = TRUE,
                         dimnames = list(paste0("site", 1:4), sp_names))

# arbitrary, non-trivial distance matrix (deliberately NOT symmetric-trivial,
# so this isn't accidentally testing the tau="min" taxonomic collapse)
d_arbitrary <- matrix(runif(36, 0.1, 0.9), 6, 6, dimnames = list(sp_names, sp_names))
diag(d_arbitrary) <- 0
d_arbitrary[lower.tri(d_arbitrary)] <- t(d_arbitrary)[lower.tri(d_arbitrary)]  # symmetrise

part_identical <- f_div_beta_gamma(
  data_prepare(identical_mat), d = d_arbitrary,
  q = c(0, 1, 2), tau = "mean", group_by = NULL
)

beta_identical <- part_identical$value[part_identical$scale == "beta"]
stopifnot(all(abs(beta_identical - 1) < 1e-8))
cat("Identical assemblages give beta == 1 exactly, any q\n")


n_groups_disjoint <- 5
sp_per_group <- 3
sp_names_d <- paste0("d_sp", seq_len(n_groups_disjoint * sp_per_group))

disjoint_mat <- matrix(0, nrow = n_groups_disjoint, ncol = length(sp_names_d),
                        dimnames = list(paste0("site", seq_len(n_groups_disjoint)), sp_names_d))
for (k in seq_len(n_groups_disjoint)) {
  cols <- ((k - 1) * sp_per_group + 1):(k * sp_per_group)
  disjoint_mat[k, cols] <- 10   # equal abundance, equal site totals
}

d_disjoint <- matrix(1, length(sp_names_d), length(sp_names_d),
                      dimnames = list(sp_names_d, sp_names_d))
diag(d_disjoint) <- 0

part_disjoint <- f_div_beta_gamma(
  data_prepare(disjoint_mat), d = d_disjoint,
  q = c(0, 1, 2), tau = "mean", group_by = NULL
)

beta_disjoint <- part_disjoint$value[part_disjoint$scale == "beta"]
stopifnot(all(abs(beta_disjoint - n_groups_disjoint) < 1e-6))
cat("Disjoint equal-abundance sites give beta == N exactly\n")



set.seed(369)
sp_names_z <- paste0("z_sp", 1:10)
# deliberately skewed and unequal across sites, to confirm the collapse
# doesn't depend on any nice abundance structure
zero_mat <- matrix(
  rpois(30, lambda = c(50, 1, 1, 1, 1, 1, 1, 1, 1, 1)),  # one dominant species
  nrow = 3, byrow = TRUE,
  dimnames = list(paste0("site", 1:3), sp_names_z)
)

d_zero <- matrix(0, length(sp_names_z), length(sp_names_z),
                  dimnames = list(sp_names_z, sp_names_z))

part_zero <- f_div_beta_gamma(
  data_prepare(zero_mat), d = d_zero,
  q = c(0, 1, 2), tau = "mean", group_by = NULL
)

stopifnot(all(abs(part_zero$value - 1) < 1e-6))
cat("d = 0 collapses alpha, beta, and gamma to 1 at every q\n")



set.seed(369)
sp_names_m <- paste0("m_sp", 1:8)
mono_mat <- matrix(rpois(24, lambda = 5), nrow = 3,
                    dimnames = list(paste0("site", 1:3), sp_names_m))

# graded distances: a clear gradient from near-0 to near-1
d_graded <- as.matrix(dist(seq(0, 1, length.out = 8)))
dimnames(d_graded) <- list(sp_names_m, sp_names_m)
d_graded <- d_graded / max(d_graded)  # rescale to [0, 1]

tau_seq <- c(0.1, 0.3, 0.5, 0.7, 0.9)
gamma_q0_by_tau <- sapply(tau_seq, function(t) {
  res <- f_div_beta_gamma(data_prepare(mono_mat), d = d_graded,
                           q = 0, tau = t, group_by = NULL)
  res$value[res$scale == "gamma"]
})

stopifnot(all(diff(gamma_q0_by_tau) <= 1e-6))
cat("Functional gamma (q=0) is non-increasing as tau grows\n")

# Sample weights: unequal totals so that the two weightings differ
sp_names_w <- paste0("w_sp", 1:5)
weight_mat <- matrix(
  c(40, 10, 0, 50, 0,
    1, 1, 2, 0, 3,
    0, 6, 1, 4, 9,
    2, 0, 3, 1, 0),
  nrow = 4, byrow = TRUE,
  dimnames = list(paste0("site", 1:4), sp_names_w)
)
d_weight <- as.matrix(dist(c(0, 0.1, 0.35, 0.7, 1)))
dimnames(d_weight) <- list(sp_names_w, sp_names_w)
weight_group <- c("A", "A", "B", "B")
weight_q <- c(0, 0.5, 1, 2)

for (w in c("equal", "abundance")) {
  dat_w <- data_prepare(weight_mat, weighting = w)
  for (grp in list(NULL, weight_group)) {
    stopifnot(all.equal(
      f_div_beta_gamma(dat_w, d_weight, q = weight_q, tau = "min", group_by = grp)$value,
      div_beta_gamma(dat_w, q = weight_q, group_by = grp)$value
    ))
  }
}
cat("tau = 'min' matches div_beta_gamma for equal and abundance weights\n")

part_abundance <- f_div_beta_gamma(
  data_prepare(weight_mat, weighting = "abundance"), d_weight, tau = "mean"
)
part_equal <- f_div_beta_gamma(data_prepare(weight_mat), d_weight, tau = "mean")
pooled <- colSums(weight_mat) / sum(weight_mat)
stopifnot(
  !isTRUE(all.equal(part_abundance$value, part_equal$value)),
  # Abundance weights pool the raw counts, for both tau and gamma
  all.equal(
    unique(part_abundance$tau_value),
    as.vector(pooled %*% d_weight %*% pooled)
  ),
  all.equal(
    part_abundance$value[part_abundance$scale == "gamma"],
    f_div_alpha(
      data_prepare(matrix(colSums(weight_mat), nrow = 1,
                          dimnames = list("pool", sp_names_w))),
      d_weight, tau = "mean"
    )$value
  )
)
cat("Abundance weights change the functional partition as expected\n")


# Invalid tau values are rejected
for (bad_tau in list("median", 0, -1, NA, c(0.1, 0.2))) {
  tau_error <- try(
    f_div_beta_gamma(data_prepare(weight_mat), d_weight, tau = bad_tau),
    silent = TRUE
  )
  stopifnot(
    inherits(tau_error, "try-error"),
    grepl("tau must be", tau_error)
  )
}
cat("Invalid tau values give an error\n")

# tau = "mean" is one value for all groups and matches f_div_alpha()
for (w in c("equal", "abundance")) {
  dat_w <- data_prepare(weight_mat, weighting = w)
  grouped <- f_div_beta_gamma(dat_w, d_weight, tau = "mean", group_by = weight_group)
  ungrouped <- f_div_beta_gamma(dat_w, d_weight, tau = "mean")
  alpha_w <- f_div_alpha(dat_w, d_weight, tau = "mean")
  stopifnot(
    length(unique(grouped$tau_value)) == 1L,
    all.equal(unique(grouped$tau_value), unique(ungrouped$tau_value)),
    all.equal(unique(grouped$tau_value), unique(alpha_w$tau_value))
  )
}
cat("tau = 'mean' is shared by all groups and by f_div_alpha\n")


# Alpha and gamma written out from Chao et al. (2019), Eqs. 6 and 7,
# with raw abundances n_ik as the paper defines them
n_ik <- t(weight_mat)
n_total <- sum(n_ik)
tau_chao <- unique(part_abundance$tau_value)
similarity <- 1 - pmin(d_weight, tau_chao) / tau_chao
a_ik <- similarity %*% n_ik
a_i <- rowSums(a_ik)
v_i <- rowSums(n_ik) / a_i
chao_hill <- function(v, a, q) {
  keep <- a > 0
  v <- v[keep]
  a <- a[keep] / n_total
  if (q == 1) exp(-sum(v * a * log(a))) else sum(v * a^q)^(1 / (1 - q))
}
v_ik <- matrix(v_i, nrow(a_ik), ncol(a_ik))
stopifnot(
  all.equal(
    part_abundance$value[part_abundance$scale == "gamma"],
    vapply(c(0, 1, 2), function(q) chao_hill(v_i, a_i, q), numeric(1))
  ),
  all.equal(
    part_abundance$value[part_abundance$scale == "alpha"],
    vapply(c(0, 1, 2), function(q) chao_hill(v_ik, a_ik, q), numeric(1)) / ncol(n_ik)
  )
)
cat("Alpha and gamma match Chao et al. (2019), Eqs. 6 and 7\n")

# tau = "min" equals div_beta_gamma, also when two species have distance 0
d_weight_zero <- d_weight
d_weight_zero[1, 2] <- d_weight_zero[2, 1] <- 0
for (w in c("equal", "abundance")) {
  dat_w <- data_prepare(weight_mat, weighting = w)
  for (grp in list(NULL, weight_group)) {
    stopifnot(all.equal(
      f_div_beta_gamma(dat_w, d_weight_zero, q = weight_q, tau = "min", group_by = grp)$value,
      div_beta_gamma(dat_w, q = weight_q, group_by = grp)$value
    ))
  }
}
cat("tau = 'min' matches div_beta_gamma with a zero distance\n")
