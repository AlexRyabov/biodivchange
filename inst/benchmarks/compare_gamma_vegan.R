args <- commandArgs(trailingOnly = TRUE)

read_arg <- function(position, default, mode = c("integer", "numeric")) {
  mode <- match.arg(mode)
  if (length(args) < position) {
    return(default)
  }
  value <- switch(mode,
    integer = as.integer(args[[position]]),
    numeric = as.numeric(args[[position]])
  )
  if (length(value) != 1L || is.na(value) || !is.finite(value)) {
    stop(sprintf("Invalid argument %d.", position), call. = FALSE)
  }
  value
}

n_samples <- read_arg(1L, 5000L, "integer")
n_taxa <- read_arg(2L, 2000L, "integer")
n_groups <- read_arg(3L, 20L, "integer")
density <- read_arg(4L, 0.05, "numeric")
seed <- read_arg(5L, 42L, "integer")

if (n_samples < 1L || n_taxa < 1L) {
  stop("Numbers of samples and taxa must be positive.", call. = FALSE)
}
if (n_groups < 1L || n_groups > n_samples) {
  stop("The number of groups must be between 1 and the number of samples.",
       call. = FALSE)
}
if (density <= 0 || density > 1) {
  stop("Density must be in the interval (0, 1].", call. = FALSE)
}
if (!requireNamespace("biodivchange", quietly = TRUE)) {
  stop("Install biodivchange before running this benchmark.", call. = FALSE)
}
if (!requireNamespace("vegan", quietly = TRUE)) {
  stop("Install vegan before running this benchmark.", call. = FALSE)
}

set.seed(seed)
n_cells <- n_samples * n_taxa
n_nonzero <- max(n_samples, as.integer(round(n_cells * density)))
n_nonzero <- min(n_cells, n_nonzero)

cat(sprintf(
  paste0(
    "Generating %d samples x %d taxa in %d groups ",
    "(target density %.3f; %s cells)\n"
  ),
  n_samples, n_taxa, n_groups, density,
  format(n_cells, big.mark = ",", scientific = FALSE)
))

X <- matrix(0, nrow = n_samples, ncol = n_taxa)
nonzero_index <- sample.int(n_cells, n_nonzero, replace = FALSE)
X[nonzero_index] <- stats::rpois(n_nonzero, lambda = 4) + 1

empty <- which(rowSums(X) == 0)
if (length(empty) > 0L) {
  X[cbind(empty, sample.int(n_taxa, length(empty), replace = TRUE))] <- 1
}
rownames(X) <- paste0("S", seq_len(n_samples))
colnames(X) <- paste0("taxon_", seq_len(n_taxa))

# Unequal group probabilities create groups with different sample counts. The
# first n_groups assignments guarantee that every group is represented.
group_probability <- seq_len(n_groups)
group_id <- sample.int(
  n_groups,
  n_samples,
  replace = TRUE,
  prob = group_probability
)
group_id[seq_len(n_groups)] <- seq_len(n_groups)
group <- paste0("G", group_id)
group_names <- unique(group)
q_values <- seq(0, 2, by = 0.25)

gc()
prepare_time <- system.time({
  prepared <- biodivchange::data_prepare(
    X,
    metadata = data.frame(group = group)
  )
})

gamma_time <- system.time({
  partition_long <- biodivchange::div_beta_gamma(
    prepared,
    q = q_values,
    group_by = "group"
  )
  observed_long <- partition_long[partition_long$scale == "gamma", ]
})

# vegan does not aggregate samples by a grouping variable. Pool each group
# explicitly from raw abundances, preserving first-occurrence group order.
reference_pool_time <- system.time({
  pooled_reference <- do.call(rbind, lapply(group_names, function(group_name) {
    colSums(X[group == group_name, , drop = FALSE])
  }))
  rownames(pooled_reference) <- group_names
})

vegan_time <- system.time({
  expected <- as.matrix(vegan::renyi(
    pooled_reference,
    scales = q_values,
    hill = TRUE
  ))
})

observed <- matrix(
  observed_long$value,
  nrow = length(group_names),
  ncol = length(q_values),
  byrow = TRUE,
  dimnames = dimnames(expected)
)

absolute_error <- apply(abs(observed - expected), 2L, max)
relative_error <- apply(
  abs(observed - expected) / pmax(abs(expected), .Machine$double.eps),
  2L,
  max
)
tolerance <- 1e-10
passed <- isTRUE(all.equal(
  observed,
  expected,
  tolerance = tolerance,
  check.attributes = FALSE
))

group_sizes <- tabulate(group_id, nbins = n_groups)
timings <- data.frame(
  operation = c(
    "data_prepare",
    "div_beta_gamma",
    "prepare_plus_beta_gamma",
    "reference_group_pooling",
    "vegan_renyi",
    "reference_total"
  ),
  elapsed_seconds = c(
    unname(prepare_time[["elapsed"]]),
    unname(gamma_time[["elapsed"]]),
    unname(prepare_time[["elapsed"]] + gamma_time[["elapsed"]]),
    unname(reference_pool_time[["elapsed"]]),
    unname(vegan_time[["elapsed"]]),
    unname(reference_pool_time[["elapsed"]] + vegan_time[["elapsed"]])
  )
)

errors <- data.frame(
  q = q_values,
  max_absolute_error = unname(absolute_error),
  max_relative_error = unname(relative_error)
)

cat(sprintf(
  "Group sizes: min=%d, median=%.1f, max=%d\n",
  min(group_sizes), stats::median(group_sizes), max(group_sizes)
))
cat("\nTimings\n")
print(timings, row.names = FALSE)
cat("\nNumerical agreement\n")
print(errors, row.names = FALSE)
cat(sprintf(
  "\nInput size: %.1f MiB; prepared object: %.1f MiB\n",
  as.numeric(object.size(X)) / 1024^2,
  as.numeric(object.size(prepared)) / 1024^2
))
cat(sprintf("Agreement within tolerance %.1e: %s\n", tolerance, passed))

if (!passed) {
  stop("div_beta_gamma results differ from grouped vegan reference.", call. = FALSE)
}
