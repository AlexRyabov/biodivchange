#' Pairwise taxonomic compositional change through space
#'
#' Calculate pairwise taxonomic change with spatial coordinates and distances
#' attached to each pair. This is a thin wrapper around [div_change()].
#'
#' @param data A `biodiv_data` object returned by [data_prepare()].
#' @param x_or_long Metadata column name or external numeric vector with one
#'   value per sample. For `coord_system = "planar"` this is the x coordinate;
#'   for `coord_system = "lonlat"` this is longitude in decimal degrees.
#' @param y_or_lat Metadata column name or external numeric vector with one
#'   value per sample. For `coord_system = "planar"` this is the y coordinate;
#'   for `coord_system = "lonlat"` this is latitude in decimal degrees.
#' @param coord_system Coordinate system used for the supplied coordinates.
#'   Must be explicitly set to `"planar"` or `"lonlat"`.
#' @param earth_radius Earth radius used for great-circle distances when
#'   `coord_system = "lonlat"`. The default is the mean Earth radius in
#'   kilometres, so geographic distances are returned in kilometres.
#' @inheritParams div_change
#'
#' @return A tidy long-format data frame with columns:
#'   \describe{
#'     \item{group}{Group label. When `group_by = NULL`, all sample pairs are
#'       returned as group `"all"`.}
#'     \item{sample_id1}{Identifier of the first sample in the pair.}
#'     \item{sample_id2}{Identifier of the second sample in the pair.}
#'     \item{x1, y1}{Coordinates of the first sample. For
#'       `coord_system = "lonlat"`, these are longitude and latitude.}
#'     \item{x2, y2}{Coordinates of the second sample. For
#'       `coord_system = "lonlat"`, these are longitude and latitude.}
#'     \item{distance}{Pairwise spatial distance. Planar distances use the input
#'       coordinate units; longitude-latitude distances use `earth_radius`.}
#'     \item{index}{Change index name, including the selected measure for
#'       overlap indices, for example `"dissim_Uq"` or `"sim_Uq"`.}
#'     \item{q}{Diversity order used by the index.}
#'     \item{value}{Calculated pairwise similarity or dissimilarity value.}
#'     \item{S_total, S_common, S_nonshared, S_ext, S_imm}{Optional species
#'       partitioning columns returned when `incl_species_part = TRUE`.}
#'   }
#' @export
div_change_space <- function(data, x_or_long, y_or_lat, coord_system,
                             index = "Uq",
                             q = c(0, 1, 2),
                             measure = "dissimilarity",
                             combinations = "i<j",
                             group_by = NULL,
                             incl_species_part = FALSE,
                             earth_radius = 6371.0088) {
  if (missing(x_or_long)) {
    .stop_bad("`x_or_long` is required.")
  }
  if (missing(y_or_lat)) {
    .stop_bad("`y_or_lat` is required.")
  }
  if (missing(coord_system)) {
    .stop_bad("`coord_system` must be specified as \"planar\" or \"lonlat\".")
  }
  .validate_biodiv_data(data)
  coord_system <- match.arg(coord_system, c("planar", "lonlat"))
  x <- .resolve_change_coordinate(data, x_or_long, "x_or_long")
  y <- .resolve_change_coordinate(data, y_or_lat, "y_or_lat")

  if (coord_system == "lonlat") {
    if (any(y < -90 | y > 90)) {
      .stop_bad("Latitude values in `y_or_lat` must be between -90 and 90.")
    }
    if (!is.numeric(earth_radius) || length(earth_radius) != 1L ||
        is.na(earth_radius) || !is.finite(earth_radius) || earth_radius <= 0) {
      .stop_bad("`earth_radius` must be a positive finite number.")
    }
  }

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
  x1 <- x[row_1]
  y1 <- y[row_1]
  x2 <- x[row_2]
  y2 <- y[row_2]
  distance <- .change_space_distance(
    x1, y1, x2, y2, coord_system, earth_radius
  )

  result <- data.frame(
    change[c("group", "sample_id1", "sample_id2")],
    x1 = x1,
    y1 = y1,
    x2 = x2,
    y2 = y2,
    distance = distance,
    change[setdiff(names(change), c("group", "sample_id1", "sample_id2"))],
    stringsAsFactors = FALSE,
    check.names = FALSE
  )
  rownames(result) <- NULL
  result
}

.resolve_change_coordinate <- function(data, coordinate, argument) {
  n_samples <- nrow(data$relative)
  if (is.character(coordinate) && length(coordinate) == 1L) {
    if (!coordinate %in% names(data$metadata)) {
      .stop_bad(sprintf(
        "`%s` column `%s` was not found in `data$metadata`.",
        argument,
        coordinate
      ))
    }
    coordinate <- data$metadata[[coordinate]]
  }

  if (is.data.frame(coordinate) || is.matrix(coordinate) ||
      is.list(coordinate) || length(coordinate) != n_samples) {
    .stop_bad(sprintf("`%s` must resolve to one value per sample.", argument))
  }
  if (!is.numeric(coordinate) || anyNA(coordinate) ||
      any(!is.finite(coordinate))) {
    .stop_bad(sprintf("`%s` must contain finite numeric values.", argument))
  }
  as.numeric(coordinate)
}

.change_space_distance <- function(x1, y1, x2, y2, coord_system,
                                   earth_radius) {
  if (coord_system == "planar") {
    return(sqrt((x2 - x1)^2 + (y2 - y1)^2))
  }

  rad <- pi / 180
  lon1 <- x1 * rad
  lat1 <- y1 * rad
  lon2 <- x2 * rad
  lat2 <- y2 * rad
  dlon <- lon2 - lon1
  dlat <- lat2 - lat1
  a <- sin(dlat / 2)^2 + cos(lat1) * cos(lat2) * sin(dlon / 2)^2
  a[a > 1 & a < 1 + sqrt(.Machine$double.eps)] <- 1
  2 * earth_radius * atan2(sqrt(a), sqrt(1 - a))
}
