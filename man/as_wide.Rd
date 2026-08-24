\name{as_wide}
\alias{as_wide}
\title{Convert a biodiversity result to wide format}
\usage{
as_wide(x)
}
\arguments{
\item{x}{A long-format biodiversity result containing \code{index}, \code{q}, and \code{value} columns.}
}
\value{
A wide-format data frame with columns:
\describe{
\item{identifier columns}{Columns that identify rows in the input, such as
sample identifiers, metadata columns, \code{group}, \code{step}, or
\code{n_samples}. With a single diversity scale, \code{scale} is also retained
as an identifier column.}
\item{generated value columns}{Numeric diversity columns generated from
\code{index} and \code{q}, such as \code{hill_q0} and \code{hill_q1}. With
multiple scales, \code{scale} is included in the generated names, such as
\code{alpha_hill_q1}, \code{beta_hill_q1}, and \code{gamma_hill_q1}.}
}
}
\description{
Reshapes a long-format result using names such as \code{hill_q1} for a single scale or \code{alpha_hill_q1}, \code{beta_hill_q1}, and \code{gamma_hill_q1} when multiple scales are present.
}
