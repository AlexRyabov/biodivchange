\name{data_prepare}
\alias{data_prepare}
\title{Prepare community data and sample metadata}
\usage{
data_prepare(
  X,
  sample_id = NULL,
  dates = NULL,
  coords = NULL,
  groupby = NULL,
  na_action = c("error", "zero"),
  weighting = c("abundance", "equal")
)
}
\arguments{
\item{X}{Numeric matrix or data frame with samples in rows and taxa in columns.}
\item{sample_id}{Optional unique sample identifiers.}
\item{dates}{Optional Date or numeric vector, one value per sample.}
\item{coords}{Optional numeric x/y or longitude/latitude table.}
\item{groupby}{Optional vector or data frame defining groups.}
\item{na_action}{Either \code{"error"} or \code{"zero"}.}
\item{weighting}{How samples are weighted within a group: \code{"abundance"} uses the sample total divided by its group total; \code{"equal"} uses \code{1 / N}.}
}
\value{A \code{biodiv_data} object containing original and relative abundances, sample weights, weighting mode, and metadata.}
\description{
Validates community data and calculates row-wise relative abundances and within-group sample weights once for reuse by biodiversity functions. All-zero samples are rejected because their relative composition and weight are undefined.
}
