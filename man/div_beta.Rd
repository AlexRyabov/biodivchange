\name{div_beta}
\alias{div_beta}
\title{Multiplicative taxonomic beta diversity}
\usage{
div_beta(data, q = c(0, 1, 2))
}
\arguments{
\item{data}{A \code{biodiv_data} object returned by \code{data_prepare()}.}
\item{q}{Finite numeric diversity orders greater than or equal to zero.}
}
\value{A tidy long-format data frame whose \code{scale} is \code{"beta"}.}
\description{Calculates effective community differentiation as partition gamma diversity divided by partition alpha diversity.}
\references{Gotelli NJ, Chao A, and Colwell RK (2024). Measuring and Estimating Species Richness, Taxonomic and Phylogenetic Diversity, and Related Biotic (Dis)similarity Indices From Sampling Data. Encyclopedia of Biodiversity 5, 314-339.}
