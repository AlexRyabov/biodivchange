#' Convert a biodiversity result to wide format
#'
#' Reshape a long-format biodiversity result so each distinct combination of
#' `index` and `q` becomes a value column. For a single diversity scale, column
#' names have the form `<index>_q<q>`, for example `hill_q0`. When multiple
#' scales are present, scale is also moved to the value columns, producing names
#' such as `alpha_hill_q1`, `beta_hill_q1`, and `gamma_hill_q1`.
#'
#' @param x A long-format biodiversity result containing `index`, `q`, and
#'   `value` columns.
#'
#' @return A wide-format data frame with columns:
#'   \describe{
#'     \item{identifier columns}{Columns that identify rows in the input, such
#'       as sample identifiers, metadata columns, `group`, `step`, or
#'       `n_samples`. With a single diversity scale, `scale` is also retained as
#'       an identifier column.}
#'     \item{generated value columns}{Numeric diversity columns generated from
#'       `index` and `q`, such as `hill_q0` and `hill_q1`. With multiple scales,
#'       `scale` is included in the generated names, such as `alpha_hill_q1`,
#'       `beta_hill_q1`, and `gamma_hill_q1`.}
#'   }
#' @export
as_wide <- function(x) {
  if (!is.data.frame(x)) {
    .stop_bad("`x` must be a data frame.")
  }
  if (nrow(x) == 0L) {
    .stop_bad("`x` must contain at least one row.")
  }

  value_columns <- c("index", "q", "value")
  missing_columns <- setdiff(value_columns, names(x))
  if (length(missing_columns) > 0L) {
    .stop_bad(sprintf(
      "`x` is missing required column%s: %s.",
      if (length(missing_columns) == 1L) "" else "s",
      paste(missing_columns, collapse = ", ")
    ))
  }
  if (anyNA(x$index) || any(as.character(x$index) == "")) {
    .stop_bad("`index` must contain non-missing, non-empty values.")
  }
  if (!is.numeric(x$q)) {
    .stop_bad("`q` must be numeric.")
  }
  if (!is.numeric(x$value)) {
    .stop_bad("`value` must be numeric.")
  }

  multiple_scales <- "scale" %in% names(x) &&
    length(unique(as.character(x$scale))) > 1L
  if (multiple_scales &&
      (anyNA(x$scale) || any(as.character(x$scale) == ""))) {
    .stop_bad("`scale` must contain non-missing, non-empty values.")
  }

  q_label <- vapply(x$q, .format_q_label, character(1))
  if (multiple_scales) {
    wide_name <- paste0(
      as.character(x$scale), "_", as.character(x$index), "_q", q_label
    )
    value_columns <- c("scale", value_columns)
    source_columns <- c("scale", "index", "q")
    observed_scales <- unique(as.character(x$scale))
    standard_scales <- c("alpha", "beta", "gamma")
    scale_order <- c(
      standard_scales[standard_scales %in% observed_scales],
      setdiff(observed_scales, standard_scales)
    )
    generated_names <- unlist(lapply(scale_order, function(scale_name) {
      unique(wide_name[as.character(x$scale) == scale_name])
    }), use.names = FALSE)
  } else {
    wide_name <- paste0(as.character(x$index), "_q", q_label)
    source_columns <- c("index", "q")
    generated_names <- unique(wide_name)
  }
  id_columns <- setdiff(names(x), value_columns)

  source_keys <- unique(x[source_columns])
  if (length(unique(wide_name)) != nrow(source_keys)) {
    .stop_bad(sprintf(
      "Distinct %s combinations produce conflicting column names.",
      paste(sprintf("`%s`", source_columns), collapse = ", ")
    ))
  }

  if (length(id_columns) == 0L) {
    id_group <- rep.int(1L, nrow(x))
    first_id <- 1L
  } else {
    id_codes <- lapply(
      x[id_columns],
      function(column) as.integer(factor(column, exclude = NULL))
    )
    id_group <- as.integer(do.call(
      interaction,
      c(id_codes, drop = TRUE, lex.order = TRUE)
    ))
    first_id <- which(!duplicated(id_group))
    id_group <- match(id_group, id_group[first_id])
  }

  column_id <- match(wide_name, generated_names)
  key <- data.frame(id_group = id_group, column_id = column_id)
  duplicated_key <- duplicated(key)
  if (any(duplicated_key)) {
    .stop_bad(sprintf(
      "Each identifier, `index`, and `q` combination must be unique; duplicated row%s: %s.",
      if (sum(duplicated_key) == 1L) "" else "s",
      paste(which(duplicated_key), collapse = ", ")
    ))
  }

  collisions <- intersect(id_columns, generated_names)
  if (length(collisions) > 0L) {
    .stop_bad(sprintf(
      "Generated value column names conflict with identifier columns: %s.",
      paste(collisions, collapse = ", ")
    ))
  }

  value_matrix <- matrix(
    NA_real_,
    nrow = length(first_id),
    ncol = length(generated_names),
    dimnames = list(NULL, generated_names)
  )
  value_matrix[cbind(id_group, column_id)] <- x$value

  values <- as.data.frame(value_matrix, check.names = FALSE)
  if (length(id_columns) == 0L) {
    wide <- values
  } else {
    identifiers <- x[first_id, id_columns, drop = FALSE]
    rownames(identifiers) <- NULL
    wide <- cbind(identifiers, values)
  }
  rownames(wide) <- NULL
  wide
}

.format_q_label <- function(q) {
  if (is.na(q)) {
    return("NA")
  }
  if (!is.finite(q)) {
    .stop_bad("`q` must contain finite values or NA.")
  }
  format(q, scientific = FALSE, trim = TRUE, digits = 15)
}
