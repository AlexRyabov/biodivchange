\name{div_beta_gamma_cum}
\alias{div_beta_gamma_cum}
\title{Cumulative multiplicative partition of taxonomic diversity}
\usage{
div_beta_gamma_cum(
  data,
  cumulate_by,
  q = c(0, 1, 2),
  group_by = NULL
)
}
\arguments{
\item{data}{A \code{biodiv_data} object returned by \code{data_prepare()}.}
\item{cumulate_by}{One metadata column name or an external orderable vector with one non-missing value per sample.}
\item{q}{Finite numeric diversity orders greater than or equal to zero.}
\item{group_by}{Optional metadata column name, vector of metadata column names, or external vector with one value per sample. Multiple metadata columns are combined with \code{"."}. Existing metadata names take precedence over external character values. When omitted, all samples form one group.}
}
\value{A tidy long-format data frame with columns \code{group}, \code{step}, \code{scale}, \code{index}, \code{q}, \code{value}, and \code{n_samples}. The \code{scale} column contains \code{"alpha"}, \code{"beta"}, and \code{"gamma"}. The \code{step} column preserves the type of \code{cumulate_by}.}
\description{Calculates diversity as communities accumulate along a selected ordering variable. Calculations run for the complete data set or independently within selected groups. Samples sharing a step are added as one block, and weights are renormalised for every cumulative prefix.}
