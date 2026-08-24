\name{data_prepare}
\alias{data_prepare}
\title{Prepare community data and sample metadata}
\usage{
data_prepare(
  X,
  sample_id = NULL,
  metadata = NULL,
  na_action = c("error", "zero"),
  weighting = c("equal", "abundance")
)
}
\arguments{
\item{X}{Numeric matrix or data frame with samples in rows and taxa in columns.}
\item{sample_id}{Optional unique sample identifiers.}
\item{metadata}{Optional data frame or matrix with one row per row of \code{X}. Rows are matched by position. All columns are retained without renaming.}
\item{na_action}{Either \code{"error"} or \code{"zero"}.}
\item{weighting}{Grouping-independent weight basis: \code{"equal"} uses ones; \code{"abundance"} uses sample totals.}
}
\value{
An object of class \code{biodiv_data} with components:
\describe{
\item{abundance}{Original abundance matrix with validated sample and taxon
names.}
\item{relative}{Row-normalised relative-abundance matrix.}
\item{weights}{Grouping-independent weight basis used by partitioning
functions.}
\item{weighting}{Weighting mode used to create \code{weights}; either
\code{"equal"} or \code{"abundance"}.}
\item{sample_id}{Unique sample identifiers.}
\item{metadata}{Sample metadata with one row per sample.}
}
}
\description{
Validates community data, calculates row-wise relative abundances, and stores a grouping-independent weight basis. Group-specific weights are normalised when partitioning functions are called. All-zero samples are rejected because their relative composition is undefined.
}
