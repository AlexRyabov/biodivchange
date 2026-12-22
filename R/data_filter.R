#' Filter samples of prepared community data
#'
#' Keep a subset of samples from a `biodiv_data` object, selected with a
#' logical condition on the sample metadata. The same samples are removed from
#' the abundance matrix, relative abundances, weight basis, sample identifiers
#' and metadata, so all components stay in matching sample order. Taxa that no
#' longer occur in any retained sample can optionally be removed.
#'
#' @param data A `biodiv_data` object returned by [data_prepare()].
#' @param subset Logical expression evaluated in `data$metadata`, for example
#'   `area == "A" & year >= 2010` or `area %in% c("A", "B")`, or a logical
#'   vector with one value per sample. Names not found in the metadata are
#'   looked up in the calling environment, as in [base::subset()]. Samples
#'   where the condition is `NA` are dropped. Comparing a column with several
#'   values through `==` or `!=` is an error, because R would recycle the
#'   values silently; use `%in%` instead.
#' @param drop_empty_taxa Logical. If `TRUE` (default), taxa with a column sum
#'   of zero across the retained samples are removed. If `FALSE`, all taxa are
#'   kept, which preserves a common taxon list across filtered objects.
#'
#' @return A `biodiv_data` object with the same structure and `weighting` as
#'   `data`, containing only the retained samples in their original order.
#'   Relative abundances and the weight basis are recalculated from the
#'   retained abundances, which gives the same values as running
#'   [data_prepare()] on the filtered data.
#' @export
data_filter <- function(data, subset, drop_empty_taxa = TRUE) {
  .validate_biodiv_data(data)
  if (missing(subset)) {
    .stop_bad("`subset` is required.")
  }
  if (!is.logical(drop_empty_taxa) || length(drop_empty_taxa) != 1L ||
      is.na(drop_empty_taxa)) {
    .stop_bad("`drop_empty_taxa` must be TRUE or FALSE.")
  }

  condition <- substitute(subset)
  env <- parent.frame()
  .check_filter_recycling(condition, data$metadata, env)
  keep <- tryCatch(
    eval(condition, data$metadata, env),
    error = function(e) {
      .stop_bad(sprintf(
        "`subset` could not be evaluated in `data$metadata`: %s",
        conditionMessage(e)
      ))
    }
  )
  keep <- .resolve_filter_subset(keep, nrow(data$abundance))
  if (!any(keep)) {
    .stop_bad("`subset` does not retain any samples.")
  }

  abundance <- data$abundance[keep, , drop = FALSE]
  if (drop_empty_taxa) {
    abundance <- abundance[, colSums(abundance) > 0, drop = FALSE]
  }
  metadata <- data$metadata[keep, , drop = FALSE]

  data_prepare(
    abundance,
    sample_id = data$sample_id[keep],
    metadata = metadata,
    weighting = data$weighting
  )
}

.resolve_filter_subset <- function(keep, n_samples) {
  if (!is.logical(keep) || is.matrix(keep) || length(keep) != n_samples) {
    .stop_bad("`subset` must resolve to a logical vector with one value per sample.")
  }
  keep[is.na(keep)] <- FALSE
  unname(keep)
}

# Stop when `==` or `!=` in `condition` compares operands of different
# lengths that are both longer than one, which R would silently recycle.
.check_filter_recycling <- function(condition, metadata, env) {
  if (!is.call(condition)) {
    return(invisible(NULL))
  }
  operator <- condition[[1L]]
  if (is.name(operator) && as.character(operator) %in% c("==", "!=") &&
      length(condition) == 3L) {
    lengths <- vapply(
      list(condition[[2L]], condition[[3L]]),
      function(operand) {
        value <- tryCatch(eval(operand, metadata, env), error = function(e) NULL)
        if (is.null(value)) NA_integer_ else length(value)
      },
      integer(1)
    )
    if (!anyNA(lengths) && all(lengths > 1L) && lengths[1L] != lengths[2L]) {
      .stop_bad(sprintf(
        "`subset` compares values of different lengths in `%s`; use `%%in%%` to match several values.",
        paste(deparse(condition, width.cutoff = 500L), collapse = " ")
      ))
    }
  }
  for (argument in as.list(condition)[-1L]) {
    .check_filter_recycling(argument, metadata, env)
  }
  invisible(NULL)
}
