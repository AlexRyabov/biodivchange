\name{div_partition}
\alias{div_partition}
\title{Multiplicative partition of taxonomic diversity}
\usage{
div_partition(data, q = c(0, 1, 2))
}
\arguments{
\item{data}{A \code{biodiv_data} object returned by \code{data_prepare()}.}
\item{q}{Finite numeric diversity orders greater than or equal to zero.}
}
\value{A tidy long-format data frame containing \code{"alpha"}, \code{"gamma"}, and \code{"beta"} in the \code{scale} column.}
\description{Calculates aggregated alpha, gamma, and beta Hill diversity for each group from cell probabilities defined as within-sample relative abundance multiplied by sample weight. Beta is gamma divided by alpha.}
\references{Gotelli NJ, Chao A, and Colwell RK (2024). Measuring and Estimating Species Richness, Taxonomic and Phylogenetic Diversity, and Related Biotic (Dis)similarity Indices From Sampling Data. Encyclopedia of Biodiversity 5, 314-339.}
