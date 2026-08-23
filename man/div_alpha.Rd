\name{div_alpha}
\alias{div_alpha}
\title{Sample-level taxonomic alpha diversity}
\usage{
div_alpha(data, q = c(0, 1, 2))
}
\arguments{
\item{data}{A \code{biodiv_data} object returned by \code{data_prepare()}.}
\item{q}{Finite numeric diversity orders greater than or equal to zero.}
}
\value{A tidy long-format data frame containing sample identifiers, all metadata columns, and Hill-number values. The \code{scale} column is always \code{"alpha"}.}
\description{
Calculates observed Hill numbers independently for every sample using matrix operations.
}
\references{
Gotelli NJ, Chao A, and Colwell RK (2024). Measuring and Estimating Species Richness, Taxonomic and Phylogenetic Diversity, and Related Biotic (Dis)similarity Indices From Sampling Data. Encyclopedia of Biodiversity 5, 314-339.
}
