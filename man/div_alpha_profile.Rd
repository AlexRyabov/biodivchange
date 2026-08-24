\name{div_alpha_profile}
\alias{div_alpha_profile}
\title{Sample-level alpha diversity profile}
\usage{
div_alpha_profile(data, q = seq(0, 2, by = 0.25))
}
\arguments{
\item{data}{A \code{biodiv_data} object returned by \code{\link[=data_prepare]{data_prepare()}}.}
\item{q}{Numeric vector of finite diversity orders greater than or equal to
zero. Defaults to \code{seq(0, 2, by = 0.25)}.}
}
\value{
A wide-format data frame with columns:
\describe{
\item{sample}{Sample identifier.}
\item{metadata columns}{All metadata columns supplied to
\code{data_prepare()}.}
\item{scale}{Diversity scale; always \code{"alpha"} for
\code{div_alpha_profile()}.}
\item{generated value columns}{Numeric Hill-number diversity columns, one for
each requested diversity order, named \code{hill_q<q>}.}
}
}
\description{
Calculate sample-level Hill-number alpha diversity for a sequence of
diversity orders and return the result in wide profile format.
}
\details{
This is a convenience wrapper around \code{\link[=div_alpha]{div_alpha()}} followed by \code{\link[=as_wide]{as_wide()}}.
}
