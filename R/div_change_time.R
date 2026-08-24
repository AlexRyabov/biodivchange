#' Pairwise taxonomic compositional change through time
#'
#' Calculate pairwise taxonomic change with observation times attached to each
#' pair. This is a thin wrapper around [div_change()] that resolves a time
#' vector and adds `time1`, `time2`, and `interval` columns.
#'
#' @param data A `biodiv_data` object returned by [data_prepare()].
#' @param time Metadata column name or external vector with one value per
#'   sample. Values must be non-missing and support subtraction, such as
#'   numeric, `Date`, `POSIXt`, or `difftime` values.
#' @inheritParams div_change
#'
#' @return A long-format data frame with columns `group`, `sample_id1`,
#'   `sample_id2`, `time1`, `time2`, `interval`, `index`, `q`, and `value`.
#'   For `Date` and `POSIXt` times, `interval` is measured in days.
#'
#' @export
div_change_time <- function(data, time, index = "Uq",
                            q = c(0, 1, 2),
                            measure = "dissimilarity",
                            combinations = "i<j",
                            group_by = NULL,
                            incl_species_part = FALSE) {
  if (missing(time)) {
    .stop_bad("`time` is required.")
  }
  .validate_biodiv_data(data)
  time <- .resolve_change_time(data, time)

  change_args <- list(
    data = data,
    index = index,
    measure = measure,
    combinations = combinations,
    group_by = group_by,
    incl_species_part = incl_species_part
  )
  if (!missing(q)) {
    change_args$q <- q
  }
  change <- do.call(div_change, change_args)

  sample_index <- seq_along(data$sample_id)
  names(sample_index) <- data$sample_id
  row_1 <- unname(sample_index[change$sample_id1])
  row_2 <- unname(sample_index[change$sample_id2])
  time1 <- time[row_1]
  time2 <- time[row_2]
  interval <- .change_time_interval(time1, time2)

  result <- data.frame(
    change[c("group", "sample_id1", "sample_id2")],
    time1 = time1,
    time2 = time2,
    interval = interval,
    change[setdiff(names(change), c("group", "sample_id1", "sample_id2"))],
    stringsAsFactors = FALSE,
    check.names = FALSE
  )
  rownames(result) <- NULL
  result
}

.resolve_change_time <- function(data, time) {
  n_samples <- nrow(data$relative)
  if (is.character(time) && length(time) == 1L) {
    if (!time %in% names(data$metadata)) {
      .stop_bad(sprintf(
        "`time` column `%s` was not found in `data$metadata`.",
        time
      ))
    }
    time <- data$metadata[[time]]
  }
  if (inherits(time, "POSIXlt")) {
    time <- as.POSIXct(time)
  }

  if (is.data.frame(time) || is.matrix(time) || is.list(time) ||
      length(time) != n_samples) {
    .stop_bad("`time` must resolve to one value per sample.")
  }
  if (anyNA(time)) {
    .stop_bad("`time` must not contain missing values.")
  }
  if (is.numeric(time) && any(!is.finite(time))) {
    .stop_bad("Numeric `time` values must be finite.")
  }
  if (!is.numeric(time) && !inherits(time, "Date") &&
      !inherits(time, "POSIXt") && !inherits(time, "difftime")) {
    .stop_bad("`time` must be numeric, Date, POSIXt, or difftime.")
  }
  time
}

.change_time_interval <- function(time1, time2) {
  if (inherits(time1, "Date") || inherits(time1, "POSIXt")) {
    return(as.numeric(difftime(time2, time1, units = "days")))
  }
  as.numeric(time2 - time1)
}
