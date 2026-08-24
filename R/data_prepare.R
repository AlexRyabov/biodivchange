#' Prepare community data and sample metadata
#'
#' Validate a community matrix, calculate row-wise relative abundances, and
#' define a grouping-independent weight basis for reuse by biodiversity
#' functions. With equal weighting, the basis is one for every sample. With
#' abundance weighting, the basis is the sample total.
#'
#' @param X Numeric matrix or data frame. Rows are samples or communities,
#'   columns are species or taxa, and values are non-negative abundances,
#'   frequencies, or incidences.
#' @param sample_id Optional unique sample identifiers. When omitted, row names
#'   are used if available; otherwise `S1`, `S2`, ... are generated.
#' @param metadata Optional data frame or matrix with one row per row of `X`.
#'   Rows are matched by position and all columns are retained without
#'   renaming. Column names must be unique and must not conflict with diversity
#'   result columns.
#' @param na_action How missing values in `X` are handled: `"error"` (default)
#'   or `"zero"`.
#' @param weighting Weight basis used when samples are pooled:
#'   `"equal"` (default) uses ones; `"abundance"` uses row sums of `X`.
#'
#' @return An object of class `biodiv_data` with components:
#'   \describe{
#'     \item{abundance}{Original abundance matrix with validated sample and
#'       taxon names.}
#'     \item{relative}{Row-normalised relative-abundance matrix.}
#'     \item{weights}{Grouping-independent weight basis used by partitioning
#'       functions.}
#'     \item{weighting}{Weighting mode used to create `weights`; either
#'       `"equal"` or `"abundance"`.}
#'     \item{sample_id}{Unique sample identifiers.}
#'     \item{metadata}{Sample metadata with one row per sample.}
#'   }
#' @export
data_prepare <- function(X, sample_id = NULL, metadata = NULL,
                         na_action = c("error", "zero"),
                         weighting = c("equal", "abundance")) {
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

  metadata <- .prepare_metadata(metadata, n_samples, sample_id)
  if (weighting == "abundance") {
    weights <- totals
  } else {
    weights <- rep.int(1, n_samples)
  }
  names(weights) <- sample_id

  structure(
    list(
      abundance = abundance,
      relative = relative,
      weights = weights,
      weighting = weighting,
      sample_id = sample_id,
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

.prepare_metadata <- function(metadata, n_samples, sample_id) {
  if (is.null(metadata)) {
    return(data.frame(row.names = sample_id))
  }
  if (!is.data.frame(metadata) && !is.matrix(metadata)) {
    .stop_bad("`metadata` must be a data frame or matrix.")
  }
  if (nrow(metadata) != n_samples) {
    .stop_bad("`metadata` must have one row per row of `X`, in the same order.")
  }

  metadata <- as.data.frame(
    metadata,
    stringsAsFactors = FALSE,
    optional = TRUE
  )
  metadata_names <- names(metadata)
  if (length(metadata_names) != ncol(metadata) || anyNA(metadata_names) ||
      any(metadata_names == "") ||
      anyDuplicated(metadata_names)) {
    .stop_bad("`metadata` column names must be non-empty and unique.")
  }
  reserved <- intersect(metadata_names, c("sample", "scale", "index", "q", "value"))
  if (length(reserved) > 0L) {
    .stop_bad(sprintf(
      "`metadata` column names conflict with result columns: %s.",
      paste(reserved, collapse = ", ")
    ))
  }
  rownames(metadata) <- sample_id
  metadata
}

#' @export
print.biodiv_data <- function(x, ...) {
  cat(
    "<biodiv_data>\n",
    sprintf("  samples: %d\n", nrow(x$abundance)),
    sprintf("  taxa:    %d\n", ncol(x$abundance)),
    sprintf("  metadata columns: %d\n", ncol(x$metadata)),
    sprintf("  weight basis: %s\n", x$weighting),
    sep = ""
  )
  invisible(x)
}
