library(biodivchange)

if (requireNamespace(c("mFD"), quietly = TRUE)) {
data("fruits_traits", package = "mFD")
data("baskets_fruits_weights", package = "mFD")
data("fruits_traits_cat", package = "mFD")

  fruits_gower <- mFD::funct.dist(
    sp_tr = fruits_traits,
    tr_cat = fruits_traits_cat,
    metric = "gower"
  )

  baskets_part_min <- f_div_beta_gamma(data = data_prepare(baskets_fruits_weights), d = as.matrix(fruits_gower), q = c(0,1,2), tau = "mean", group_by = NULL)
  baskets_part_tax <- div_beta_gamma(data = data_prepare(baskets_fruits_weights), q = c(0,1,2), group_by = NULL)

  # Functional diversity at tau = min should revert back to taxonomic diversity

stopifnot(
  all.equal(as.vector(baskets_part_min$value), as.vector(baskets_part_tax$value))
)
}
