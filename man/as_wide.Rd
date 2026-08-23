\name{as_wide}
\alias{as_wide}
\title{Convert a biodiversity result to wide format}
\usage{
as_wide(x)
}
\arguments{
\item{x}{A long-format biodiversity result containing \code{index}, \code{q}, and \code{value} columns.}
}
\value{A wide-format data frame with one value column per distinct diversity measure. With multiple scales, scale is included in the generated column names and removed from the identifier columns. Metadata and identifiers such as \code{group}, \code{step}, and \code{n_samples} are retained.}
\description{
Reshapes a long-format result using names such as \code{hill_q1} for a single scale or \code{alpha_hill_q1}, \code{beta_hill_q1}, and \code{gamma_hill_q1} when multiple scales are present.
}
