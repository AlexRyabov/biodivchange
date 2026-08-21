library(biodivchange)

q <- c(0, 0.5, 1, 2)
X <- matrix(
  c(4, 1, 0,
    1, 1, 2,
    0, 2, 3,
    3, 0, 1),
  nrow = 4,
  byrow = TRUE,
  dimnames = list(paste0("S", 1:4), paste0("sp", 1:3))
)
dat <- data_prepare(X, groupby = c("A", "A", "B", "B"))
partition <- div_partition(dat, q)

stopifnot(
  identical(
    names(partition),
    c("sample", "group", "date", "x", "y", "scale", "index", "q", "value")
  ),
  identical(unique(partition$scale), c("alpha", "gamma", "beta")),
  nrow(partition) == 2L * 3L * length(q)
)

alpha <- partition[partition$scale == "alpha", ]
gamma <- partition[partition$scale == "gamma", ]
beta <- partition[partition$scale == "beta", ]
stopifnot(
  isTRUE(all.equal(beta$value, gamma$value / alpha$value, tolerance = 1e-12)),
  isTRUE(all.equal(div_gamma(dat, q)$value, gamma$value, tolerance = 1e-12)),
  isTRUE(all.equal(div_beta(dat, q)$value, beta$value, tolerance = 1e-12))
)

manual_hill <- function(p, order) {
  if (order == 0) {
    return(sum(p > 0))
  }
  if (order == 1) {
    positive <- p > 0
    return(exp(-sum(p[positive] * log(p[positive]))))
  }
  sum(p^order)^(1 / (1 - order))
}

for (group_name in c("A", "B")) {
  group_matrix <- X[dat$metadata$group == group_name, , drop = FALSE]
  cell_probability <- group_matrix / sum(group_matrix)
  gamma_probability <- colSums(cell_probability)
  n_group_samples <- nrow(group_matrix)

  expected_alpha <- vapply(
    q,
    function(order) manual_hill(as.vector(cell_probability), order) /
      n_group_samples,
    numeric(1)
  )
  expected_gamma <- vapply(
    q,
    function(order) manual_hill(gamma_probability, order),
    numeric(1)
  )

  stopifnot(
    all.equal(
      alpha$value[alpha$sample == group_name],
      expected_alpha,
      tolerance = 1e-12
    ),
    all.equal(
      gamma$value[gamma$sample == group_name],
      expected_gamma,
      tolerance = 1e-12
    ),
    all.equal(
      beta$value[beta$sample == group_name],
      expected_gamma / expected_alpha,
      tolerance = 1e-12
    )
  )
}

identical_communities <- matrix(c(1, 1, 1, 1), nrow = 2, byrow = TRUE)
identical_partition <- div_partition(
  data_prepare(
    identical_communities,
    groupby = c("G", "G"),
    weighting = "equal"
  ),
  q = c(0, 1, 2)
)
stopifnot(
  all.equal(
    identical_partition$value[identical_partition$scale == "alpha"],
    c(2, 2, 2)
  ),
  all.equal(
    identical_partition$value[identical_partition$scale == "gamma"],
    c(2, 2, 2)
  ),
  all.equal(
    identical_partition$value[identical_partition$scale == "beta"],
    c(1, 1, 1)
  )
)

disjoint <- diag(2)
disjoint_partition <- div_partition(
  data_prepare(disjoint, groupby = c("G", "G"), weighting = "equal"),
  q = c(0, 1, 2)
)
stopifnot(
  all.equal(
    disjoint_partition$value[disjoint_partition$scale == "alpha"],
    c(1, 1, 1)
  ),
  all.equal(
    disjoint_partition$value[disjoint_partition$scale == "gamma"],
    c(2, 2, 2)
  ),
  all.equal(
    disjoint_partition$value[disjoint_partition$scale == "beta"],
    c(2, 2, 2)
  )
)

partition_wide <- as_wide(partition)
stopifnot(
  nrow(partition_wide) == 2L,
  !"scale" %in% names(partition_wide),
  all(unlist(lapply(
    c("alpha", "beta", "gamma"),
    function(scale_name) paste0(scale_name, "_hill_q", q)
  )) %in% names(partition_wide))
)
