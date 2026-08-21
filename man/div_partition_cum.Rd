\name{div_partition_cum}
\alias{div_partition_cum}
\title{Cumulative multiplicative partition of taxonomic diversity}
\usage{
div_partition_cum(data, q = c(0, 1, 2))
}
\arguments{
\item{data}{A \code{biodiv_data} object returned by \code{data_prepare()} with a non-missing date for every sample.}
\item{q}{Finite numeric diversity orders greater than or equal to zero.}
}
\value{A tidy long-format data frame containing cumulative \code{"alpha"}, \code{"gamma"}, and \code{"beta"} values. The \code{date} column is the current accumulation date and \code{n_samples} is the number of included samples.}
\description{Calculates diversity as communities accumulate through time independently within each group. Samples are sorted by date, and samples sharing a date are added as one block. Existing sample weights are renormalised by their cumulative sum rather than recalculated.}
