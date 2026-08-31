.stop_bad <- function(message) {
  stop(message, call. = FALSE)
}

.validate_q <- function(q) {
  if (!is.numeric(q) || length(q) == 0L || anyNA(q) ||
      any(!is.finite(q)) || any(q < 0)) {
    .stop_bad("`q` must be a non-empty numeric vector of finite values >= 0.")
  }
  if (anyDuplicated(q)) {
    .stop_bad("`q` must not contain duplicated values.")
  }
  as.numeric(q)
}

.validate_tau <- function(tau) {
  if (is.character(tau)) {
    if(tau != "mean" && tau != "min" && tau != "max") {
      .stop_bad("tau must be a positive number or one of 'mean', 'min', 'max'")
    }
  }
  if (!is.character(tau) && (!is.numeric(tau) || length(tau) != 1L || is.na(tau) ||
      !is.finite(tau) || tau < 0)) {
    .stop_bad("tau must be a positive number.")
  }
  if(is.numeric(tau)){
  as.numeric(tau)
  }
  if(is.character(tau)){
    tau
  }
}

.validate_d <- function(d) {
  if (!is.matrix(d) || nrow(d) != ncol(d)) {
    .stop_bad("d must be a square distance matrix.")
  }
  as.matrix(d)
}

.validate_biodiv_data <- function(data) {
  if (!inherits(data, "biodiv_data")) {
    .stop_bad("`data` must be an object returned by `data_prepare()`.")
  }

  required <- c(
    "abundance", "relative", "weights", "weighting", "sample_id", "metadata"
  )
  if (!all(required %in% names(data))) {
    .stop_bad("Invalid `biodiv_data` object: required components are missing.")
  }

  n_samples <- nrow(data$relative)
  if (nrow(data$abundance) != n_samples ||
      length(data$weights) != n_samples ||
      length(data$sample_id) != n_samples ||
      !is.data.frame(data$metadata) || nrow(data$metadata) != n_samples) {
    .stop_bad("Invalid `biodiv_data` object: sample dimensions do not match.")
  }
  if (!is.numeric(data$weights) || anyNA(data$weights) ||
      any(!is.finite(data$weights)) || any(data$weights <= 0)) {
    .stop_bad("Invalid `biodiv_data` object: weight basis must be positive and finite.")
  }

  invisible(data)
}

.group_structure <- function(group, n_samples) {
  if (length(group) != n_samples || anyNA(group)) {
    .stop_bad("Resolved groups must contain one non-missing value per sample.")
  }

  group <- as.character(group)
  group_names <- unique(group)
  group_id <- match(group, group_names)

  membership <- matrix(
    0,
    nrow = n_samples,
    ncol = length(group_names),
    dimnames = list(NULL, group_names)
  )
  membership[cbind(seq_len(n_samples), group_id)] <- 1

  list(
    id = group_id,
    names = group_names,
    output = group_names,
    membership = membership,
    sizes = colSums(membership)
  )
}

.resolve_group_by <- function(data, group_by) {
  n_samples <- nrow(data$relative)
  if (is.null(group_by)) {
    return(rep.int("all", n_samples))
  }

  metadata <- data$metadata
  if (is.character(group_by) && length(group_by) > 0L &&
      all(group_by %in% names(metadata))) {
    columns <- metadata[group_by]
    lapply(columns, .validate_by_vector, n_samples = n_samples,
           argument = "group_by", ordered = FALSE)
    if (length(columns) == 1L) {
      return(as.character(columns[[1L]]))
    }
    return(do.call(paste, c(lapply(columns, as.character), sep = ".")))
  }

  if (is.character(group_by) && length(group_by) == 1L && n_samples != 1L) {
    .stop_bad(sprintf(
      "`group_by` column `%s` was not found in `data$metadata`.",
      group_by
    ))
  }
  .validate_by_vector(
    group_by,
    n_samples = n_samples,
    argument = "group_by",
    ordered = FALSE
  )
  as.character(group_by)
}

.resolve_cumulate_by <- function(data, cumulate_by) {
  n_samples <- nrow(data$relative)
  if (is.character(cumulate_by) && length(cumulate_by) == 1L) {
    if (!cumulate_by %in% names(data$metadata)) {
      if (n_samples != 1L) {
        .stop_bad(sprintf(
          "`cumulate_by` column `%s` was not found in `data$metadata`.",
          cumulate_by
        ))
      }
    } else {
      cumulate_by <- data$metadata[[cumulate_by]]
    }
  }

  .validate_by_vector(
    cumulate_by,
    n_samples = n_samples,
    argument = "cumulate_by",
    ordered = TRUE
  )
  cumulate_by
}

.validate_by_vector <- function(x, n_samples, argument, ordered) {
  if (is.data.frame(x) || is.matrix(x) || is.list(x) || length(x) != n_samples) {
    .stop_bad(sprintf(
      "`%s` must resolve to one value per sample.",
      argument
    ))
  }
  if (anyNA(x)) {
    .stop_bad(sprintf("`%s` must not contain missing values.", argument))
  }
  if (is.numeric(x) && any(!is.finite(x))) {
    .stop_bad(sprintf("Numeric `%s` values must be finite.", argument))
  }
  if (is.character(x) && any(x == "")) {
    .stop_bad(sprintf("`%s` values must be non-empty.", argument))
  }
  if (ordered) {
    ordering <- try(order(x, seq_along(x)), silent = TRUE)
    if (inherits(ordering, "try-error")) {
      .stop_bad(sprintf("`%s` values must be orderable.", argument))
    }
  }
  invisible(x)
}

.normalise_group_weights <- function(weights, groups) {
  group_totals <- as.vector(crossprod(groups$membership, weights))
  weights / group_totals[groups$id]
}

.not_implemented <- function(name) {
  .stop_bad(sprintf("`%s()` is part of the package skeleton but is not implemented yet.", name))
}
  