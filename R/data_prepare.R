#' Prepare community data and sample metadata
#'
#' Validate a community matrix, calculate row-wise relative abundances, and
#' define sample weights once for reuse by biodiversity functions. With
#' abundance weighting, a sample's weight is its total abundance divided by
#' the total abundance of its group. With equal weighting, every sample in a
#' group receives weight `1 / N`.
#'
#' @param X Numeric matrix or data frame. Rows are samples or communities,
#'   columns are species or taxa, and values are non-negative abundances,
#'   frequencies, or incidences.
#' @param sample_id Optional unique sample identifiers. When omitted, row names
#'   are used if available; otherwise `S1`, `S2`, ... are generated.
#' @param dates Optional vector of `Date` or numeric time values, one per row.
#' @param coords Optional numeric matrix or data frame with exactly two columns,
#'   interpreted as x/y or longitude/latitude.
#' @param groupby Optional vector or data frame defining groups. Multiple
#'   grouping columns are combined into one stable group label.
#' @param na_action How missing values in `X` are handled: `"error"` (default)
#'   or `"zero"`.
#' @param weighting How samples are weighted within each group:
#'   `"abundance"` (default) or `"equal"`.
#'
#' @return An object of class `biodiv_data` containing `abundance`, `relative`,
#'   `weights`, `weighting`, and `metadata`.
#' @export
data_prepare <- function(X, sample_id = NULL, dates = NULL, coords = NULL,
                         groupby = NULL,
                         na_action = c("error", "zero"),
                         weighting = c("abundance", "equal")) {
  na_action <- match.arg(na_action)
  weighting <- match.arg(weighting)

  if (!is.matrix(X) && !is.data.frame(X)) {
    .stop_bad("`X` must be a numeric matrix or data frame.")
  }
  if (is.data.frame(X) && !all(vapply(X, is.numeric, logical(1)))) {
    .stop_bad("Every species column in `X` must be numeric.")
  }

  abundance <- as.matrix(X)
  storage.mode(abundance) <- "double"
  if (length(dim(abundance)) != 2L || nrow(abundance) == 0L ||
      ncol(abundance) == 0L) {
    .stop_bad("`X` must contain at least one sample and one taxon.")
  }

  infinite <- is.infinite(abundance)
  if (any(infinite)) {
    .stop_bad("`X` must not contain infinite values.")
  }
  if (anyNA(abundance)) {
    if (na_action == "error") {
      .stop_bad("`X` contains missing values; use `na_action = \"zero\"` only when absence is intended.")
    }
    abundance[is.na(abundance)] <- 0
  }
  if (any(abundance < 0)) {
    .stop_bad("`X` must contain non-negative values.")
  }

  n_samples <- nrow(abundance)
  n_taxa <- ncol(abundance)
  sample_id <- .prepare_sample_id(sample_id, X, n_samples)
  taxa <- colnames(abundance)
  if (is.null(taxa)) {
    taxa <- paste0("taxon_", seq_len(n_taxa))
  }
  if (anyNA(taxa) || any(taxa == "") || anyDuplicated(taxa)) {
    .stop_bad("Taxon column names must be non-missing and unique.")
  }

  dimnames(abundance) <- list(sample_id, taxa)
  totals <- rowSums(abundance)
  empty <- totals == 0
  if (any(empty)) {
    .stop_bad(sprintf(
      "All-zero samples are not valid communities: %s.",
      paste(sample_id[empty], collapse = ", ")
    ))
  }

  relative <- abundance / totals

  metadata <- data.frame(
    sample = sample_id,
    group = .prepare_group(groupby, n_samples),
    date = .prepare_dates(dates, n_samples),
    x = NA_real_,
    y = NA_real_,
    stringsAsFactors = FALSE
  )
  if (!is.null(coords)) {
    xy <- .prepare_coords(coords, n_samples)
    metadata$x <- xy[, 1L]
    metadata$y <- xy[, 2L]
  }

  groups <- .group_structure(metadata$group, n_samples)
  if (weighting == "abundance") {
    group_totals <- as.vector(crossprod(groups$membership, totals))
    weights <- totals / group_totals[groups$id]
  } else {
    weights <- 1 / groups$sizes[groups$id]
  }
  names(weights) <- sample_id

  structure(
    list(
      abundance = abundance,
      relative = relative,
      weights = weights,
      weighting = weighting,
      metadata = metadata
    ),
    class = "biodiv_data"
  )
}

.prepare_sample_id <- function(sample_id, X, n_samples) {
  if (is.null(sample_id)) {
    candidate <- rownames(X)
    if (is.null(candidate) ||
        (is.data.frame(X) && .row_names_info(X, type = 1L) < 0L)) {
      candidate <- paste0("S", seq_len(n_samples))
    }
    sample_id <- candidate
  }

  if (length(sample_id) != n_samples || anyNA(sample_id)) {
    .stop_bad("`sample_id` must contain one non-missing value per row of `X`.")
  }
  sample_id <- as.character(sample_id)
  if (any(sample_id == "") || anyDuplicated(sample_id)) {
    .stop_bad("`sample_id` values must be non-empty and unique.")
  }
  sample_id
}

.prepare_dates <- function(dates, n_samples) {
  if (is.null(dates)) {
    return(rep(as.Date(NA), n_samples))
  }
  if (length(dates) != n_samples ||
      !(inherits(dates, "Date") || is.numeric(dates))) {
    .stop_bad("`dates` must be a Date or numeric vector with one value per row of `X`.")
  }
  dates
}

.prepare_coords <- function(coords, n_samples) {
  if (!is.matrix(coords) && !is.data.frame(coords)) {
    .stop_bad("`coords` must be a numeric matrix or data frame.")
  }
  if (is.data.frame(coords) && !all(vapply(coords, is.numeric, logical(1)))) {
    .stop_bad("Both columns in `coords` must be numeric.")
  }
  coords <- as.matrix(coords)
  if (nrow(coords) != n_samples || ncol(coords) != 2L ||
      !is.numeric(coords) || any(!is.finite(coords))) {
    .stop_bad("`coords` must contain two finite numeric columns and one row per row of `X`.")
  }
  storage.mode(coords) <- "double"
  coords
}

.prepare_group <- function(groupby, n_samples) {
  if (is.null(groupby)) {
    return(rep(NA_character_, n_samples))
  }
  if (is.data.frame(groupby) || is.matrix(groupby)) {
    groupby <- as.data.frame(groupby, stringsAsFactors = FALSE)
    if (nrow(groupby) != n_samples || ncol(groupby) == 0L) {
      .stop_bad("`groupby` must have one row per row of `X`.")
    }
    if (!all(stats::complete.cases(groupby))) {
      .stop_bad("`groupby` must not contain missing values.")
    }
    if (ncol(groupby) == 1L) {
      out <- as.character(groupby[[1L]])
    } else {
      column_names <- names(groupby)
      if (is.null(column_names) || any(column_names == "")) {
        column_names <- paste0("group", seq_len(ncol(groupby)))
      }
      labels <- Map(
        function(name, value) paste0(name, "=", as.character(value)),
        column_names, groupby
      )
      out <- do.call(paste, c(labels, sep = "|"))
    }
    if (any(out == "")) {
      .stop_bad("`groupby` values must be non-empty.")
    }
    return(out)
  }
  if (length(groupby) != n_samples) {
    .stop_bad("`groupby` must contain one value per row of `X`.")
  }
  if (anyNA(groupby)) {
    .stop_bad("`groupby` must not contain missing values.")
  }
  out <- as.character(groupby)
  if (any(out == "")) {
    .stop_bad("`groupby` values must be non-empty.")
  }
  out
}

#' @export
print.biodiv_data <- function(x, ...) {
  groups <- .group_structure(x$metadata$group, nrow(x$abundance))
  cat(
    "<biodiv_data>\n",
    sprintf("  samples: %d\n", nrow(x$abundance)),
    sprintf("  taxa:    %d\n", ncol(x$abundance)),
    sprintf("  groups:  %d\n", length(groups$names)),
    sprintf("  weights: %s\n", x$weighting),
    sep = ""
  )
  invisible(x)
}
