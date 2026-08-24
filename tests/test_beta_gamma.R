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
area <- c("A", "A", "B", "B")
metadata <- data.frame(
  area = area,
  region = c("north", "north", "south", "south"),
  station = c("one", "one", "two", "two")
)
dat <- data_prepare(X, metadata = metadata)
partition <- div_beta_gamma(dat, q, group_by = "area")

stopifnot(
  identical(names(partition), c("group", "scale", "index", "q", "value")),
  identical(unique(partition$scale), c("alpha", "beta", "gamma")),
  identical(unique(partition$group), c("A", "B")),
  nrow(partition) == 2L * 3L * length(q)
)

alpha <- partition[partition$scale == "alpha", ]
gamma <- partition[partition$scale == "gamma", ]
beta <- partition[partition$scale == "beta", ]
stopifnot(
  isTRUE(all.equal(beta$value, gamma$value / alpha$value, tolerance = 1e-12))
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

manual_equal_alpha <- function(p, order) {
  n <- nrow(p)
  if (order == 0) {
    return(mean(rowSums(p > 0)))
  }
  if (order == 1) {
    positive <- p > 0
    p_log_p <- matrix(0, nrow = nrow(p), ncol = ncol(p))
    p_log_p[positive] <- p[positive] * log(p[positive])
    return(exp(-mean(rowSums(p_log_p))))
  }
  (sum((1 / n)^order * rowSums(p^order)))^(1 / (1 - order)) / n
}

for (group_name in c("A", "B")) {
  group_matrix <- X[area == group_name, , drop = FALSE]
  group_relative <- group_matrix / rowSums(group_matrix)
  gamma_probability <- colMeans(group_relative)

  expected_alpha <- vapply(
    q,
    function(order) manual_equal_alpha(group_relative, order),
    numeric(1)
  )
  expected_gamma <- vapply(
    q,
    function(order) manual_hill(gamma_probability, order),
    numeric(1)
  )

  stopifnot(
    all.equal(
      alpha$value[alpha$group == group_name],
      expected_alpha,
      tolerance = 1e-12
    ),
    all.equal(
      gamma$value[gamma$group == group_name],
      expected_gamma,
      tolerance = 1e-12
    ),
    all.equal(
      beta$value[beta$group == group_name],
      expected_gamma / expected_alpha,
      tolerance = 1e-12
    )
  )
}

overall <- div_beta_gamma(dat, q)
external <- div_beta_gamma(dat, q, group_by = area)
multiple <- div_beta_gamma(dat, q, group_by = c("region", "station"))
stopifnot(
  identical(unique(overall$group), "all"),
  nrow(overall) == 3L * length(q),
  isTRUE(all.equal(external$value, partition$value, tolerance = 1e-12)),
  identical(unique(multiple$group), c("north.one", "south.two")),
  isTRUE(all.equal(multiple$value, partition$value, tolerance = 1e-12))
)

identical_communities <- matrix(c(1, 1, 1, 1), nrow = 2, byrow = TRUE)
identical_partition <- div_beta_gamma(
  data_prepare(identical_communities, weighting = "equal"),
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
disjoint_partition <- div_beta_gamma(
  data_prepare(disjoint, weighting = "equal"),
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

unknown_group_error <- try(div_beta_gamma(dat, group_by = "missing"), silent = TRUE)
short_group_error <- try(div_beta_gamma(dat, group_by = c("A", "B")), silent = TRUE)
frame_group_error <- try(div_beta_gamma(dat, group_by = metadata["area"]), silent = TRUE)
stopifnot(
  inherits(unknown_group_error, "try-error"),
  inherits(short_group_error, "try-error"),
  inherits(frame_group_error, "try-error")
)

partition_wide <- as_wide(partition)
stopifnot(
  identical(names(partition_wide)[1L], "group"),
  nrow(partition_wide) == 2L,
  !"scale" %in% names(partition_wide),
  all(unlist(lapply(
    c("alpha", "beta", "gamma"),
    function(scale_name) paste0(scale_name, "_hill_q", q)
  )) %in% names(partition_wide))
)
