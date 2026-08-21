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

.validate_biodiv_data <- function(data) {
  if (!inherits(data, "biodiv_data")) {
    .stop_bad("`data` must be an object returned by `data_prepare()`.")
  }

  required <- c("abundance", "relative", "weights", "weighting", "metadata")
  if (!all(required %in% names(data))) {
    .stop_bad("Invalid `biodiv_data` object: required components are missing.")
  }

  invisible(data)
}

.group_structure <- function(group, n_samples) {
  if (length(group) != n_samples) {
    .stop_bad("Invalid `biodiv_data` object: group metadata has the wrong length.")
  }

  if (all(is.na(group))) {
    group_names <- "pool"
    output_group <- NA_character_
    group_id <- rep.int(1L, n_samples)
  } else {
    if (anyNA(group)) {
      .stop_bad("A group must be supplied for every sample or for none of them.")
    }
    group_names <- unique(as.character(group))
    output_group <- group_names
    group_id <- match(group, group_names)
  }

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
    output = output_group,
    membership = membership,
    sizes = colSums(membership)
  )
}

.not_implemented <- function(name) {
  .stop_bad(sprintf("`%s()` is part of the package skeleton but is not implemented yet.", name))
}
