\name{div_change_space}
\alias{div_change_space}
\title{Pairwise taxonomic compositional change through space}
\usage{
div_change_space(
  data,
  x_or_long,
  y_or_lat,
  coord_system,
  index = "Uq",
  q = c(0, 1, 2),
  measure = "dissimilarity",
  combinations = "i<j",
  group_by = NULL,
  incl_species_part = FALSE,
  earth_radius = 6371.0088
)
}
\arguments{
\item{data}{A \code{biodiv_data} object returned by \code{\link[=data_prepare]{data_prepare()}}.}
\item{x_or_long}{Metadata column name or external numeric vector with one value per sample. For \code{coord_system = "planar"} this is the x coordinate; for \code{coord_system = "lonlat"} this is longitude in decimal degrees.}
\item{y_or_lat}{Metadata column name or external numeric vector with one value per sample. For \code{coord_system = "planar"} this is the y coordinate; for \code{coord_system = "lonlat"} this is latitude in decimal degrees.}
\item{coord_system}{Coordinate system used for the supplied coordinates. Must be explicitly set to \code{"planar"} or \code{"lonlat"}.}
\item{index}{Character vector of change indices. Supported values are \code{"Uq"} for calculating Jaccard-type overlap (similarity) or its complement (dissimilarity) for a diversity order \code{q}; aliases \code{"U0"}, \code{"U1"}, and \code{"U2"} for \code{"Uq"} at \code{q = 0}, \code{q = 1}, and \code{q = 2}; and \code{"SERr"} or \code{"SERa"} following Hillebrand et al. (2018).}
\item{q}{Numeric vector of finite diversity orders greater than or equal to zero. Used only when \code{"Uq"} is requested. Fixed indices ignore \code{q}: \code{"SERr"} and \code{"U0"} use order 0, \code{"U1"} uses order 1, and \code{"SERa"} and \code{"U2"} use order 2.}
\item{measure}{Either \code{"dissimilarity"} (default) or \code{"similarity"}.}
\item{combinations}{Which ordered row pairs to return: \code{"i<j"} for unique unordered pairs, \code{"i!=j"} for both directions without the diagonal, or \code{"i,j"} for all pairs including the diagonal.}
\item{group_by}{Optional metadata column name, vector of metadata column names, or external vector with one value per sample. Multiple metadata columns are combined with \code{"."}. Existing metadata names take precedence over interpreting a character vector as external values. When \code{NULL}, all samples form one group. Pairs are calculated only within groups.}
\item{incl_species_part}{Logical. If \code{TRUE}, include species partitioning in the result: effective total, common, non-shared, extinct, and immigrant species columns when indexes are \code{"SERr"} and \code{"SERa"}.}
\item{earth_radius}{Earth radius used for great-circle distances when \code{coord_system = "lonlat"}. The default is the mean Earth radius in kilometres, so geographic distances are returned in kilometres.}
}
\value{
A long-format data frame with columns \code{group}, \code{sample_id1}, \code{sample_id2}, \code{x1}, \code{y1}, \code{x2}, \code{y2}, \code{distance}, \code{index}, \code{q}, and \code{value}. For \code{coord_system = "lonlat"}, \code{x1} and \code{x2} are longitudes and \code{y1} and \code{y2} are latitudes.
}
\description{
Calculate pairwise taxonomic change with spatial coordinates and distances attached to each pair. This is a thin wrapper around \code{\link[=div_change]{div_change()}}.
}
