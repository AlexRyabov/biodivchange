\name{div_gamma}
\alias{div_gamma}
\title{Taxonomic gamma diversity}
\usage{
div_gamma(data, q = c(0, 1, 2))
}
\arguments{
\item{data}{A \code{biodiv_data} object returned by \code{data_prepare()}.}
\item{q}{Finite numeric diversity orders greater than or equal to zero.}
}
\value{A tidy long-format data frame with pooled metadata and Hill-number gamma diversity. The \code{scale} column is always \code{"gamma"}.}
\description{Calculates Hill-number gamma diversity within each group using the sample weights selected by \code{data_prepare()}. Without groups, all samples form one pool.}
\references{
Gotelli NJ, Chao A, and Colwell RK (2024). Measuring and Estimating Species Richness, Taxonomic and Phylogenetic Diversity, and Related Biotic (Dis)similarity Indices From Sampling Data. Encyclopedia of Biodiversity 5, 314-339.
}
