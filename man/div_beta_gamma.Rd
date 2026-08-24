\name{div_beta_gamma}
\alias{div_beta_gamma}
\title{Multiplicative partition of taxonomic diversity}
\usage{
div_beta_gamma(data, q = c(0, 1, 2), group_by = NULL)
}
\arguments{
\item{data}{A \code{biodiv_data} object returned by \code{data_prepare()}.}
\item{q}{Finite numeric diversity orders greater than or equal to zero.}
\item{group_by}{Optional metadata column name, vector of metadata column names, or external vector with one value per sample. Multiple metadata columns are combined with \code{"."}. Existing metadata names take precedence over external character values. When omitted, all samples form one group.}
}
\value{
A tidy long-format data frame with columns:
\describe{
\item{group}{Group label. When \code{group_by = NULL}, all samples are
returned as group \code{"all"}.}
\item{scale}{Diversity scale; one of \code{"alpha"}, \code{"beta"}, or
\code{"gamma"}.}
\item{index}{Diversity index name; currently \code{"hill"}.}
\item{q}{Diversity order.}
\item{value}{Calculated Hill-number diversity value. For \code{"beta"}, this
is \code{gamma / alpha}.}
}
}
\description{Calculates aggregated alpha, gamma, and beta Hill diversity for the complete data set or groups selected at call time. Weight bases are normalised independently inside each selected group. Beta is gamma divided by alpha.}
\references{Gotelli NJ, Chao A, and Colwell RK (2024). Measuring and Estimating Species Richness, Taxonomic and Phylogenetic Diversity, and Related Biotic (Dis)similarity Indices From Sampling Data. Encyclopedia of Biodiversity 5, 314-339.}
