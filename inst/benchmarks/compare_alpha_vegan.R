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
density <- read_arg(3L, 0.05, "numeric")
seed <- read_arg(4L, 42L, "integer")

if (n_samples < 1L || n_taxa < 1L) {
  stop("Numbers of samples and taxa must be positive.", call. = FALSE)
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
  "Generating %d samples x %d taxa (target density %.3f; %s cells)\n",
  n_samples, n_taxa, density,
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
q_values <- seq(0, 2, by = 0.25)

gc()
prepare_time <- system.time({
  prepared <- biodivchange::data_prepare(X)
})

alpha_time <- system.time({
  observed_long <- biodivchange::div_alpha(prepared, q = q_values)
})

vegan_time <- system.time({
  expected <- as.matrix(vegan::renyi(X, scales = q_values, hill = TRUE))
})

observed <- matrix(
  observed_long$value,
  nrow = n_samples,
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

timings <- data.frame(
  operation = c("data_prepare", "div_alpha", "prepare_plus_alpha", "vegan"),
  elapsed_seconds = c(
    unname(prepare_time[["elapsed"]]),
    unname(alpha_time[["elapsed"]]),
    unname(prepare_time[["elapsed"]] + alpha_time[["elapsed"]]),
    unname(vegan_time[["elapsed"]])
  )
)

errors <- data.frame(
  q = q_values,
  max_absolute_error = unname(absolute_error),
  max_relative_error = unname(relative_error)
)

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
  stop("div_alpha results differ from vegan.", call. = FALSE)
}
