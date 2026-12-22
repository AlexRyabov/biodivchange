\name{data_filter}
\alias{data_filter}
\title{Filter samples of prepared community data}
\usage{
data_filter(data, subset, drop_empty_taxa = TRUE)
}
\arguments{
\item{data}{A \code{biodiv_data} object returned by \code{\link[=data_prepare]{data_prepare()}}.}
\item{subset}{Logical expression evaluated in \code{data$metadata}, for example \code{area == "A" & year >= 2010} or \code{area \%in\% c("A", "B")}, or a logical vector with one value per sample. Names not found in the metadata are looked up in the calling environment, as in \code{\link[base:subset]{base::subset()}}. Samples where the condition is \code{NA} are dropped. Comparing a column with several values through \code{==} or \code{!=} is an error, because R would recycle the values silently; use \code{\%in\%} instead.}
\item{drop_empty_taxa}{Logical. If \code{TRUE} (default), taxa with a column sum of zero across the retained samples are removed. If \code{FALSE}, all taxa are kept, which preserves a common taxon list across filtered objects.}
}
\value{
A \code{biodiv_data} object with the same structure and \code{weighting} as
\code{data}, containing only the retained samples in their original order.
Relative abundances and the weight basis are recalculated from the retained
abundances, which gives the same values as running
\code{\link[=data_prepare]{data_prepare()}} on the filtered data.
}
\description{
Keep a subset of samples from a \code{biodiv_data} object, selected with a logical condition on the sample metadata. The same samples are removed from the abundance matrix, relative abundances, weight basis, sample identifiers and metadata, so all components stay in matching sample order. Taxa that no longer occur in any retained sample can optionally be removed.
}
\examples{
X <- matrix(
  c(1, 1, 0,
    4, 0, 0,
    0, 1, 2),
  nrow = 3,
  byrow = TRUE,
  dimnames = list(c("s1", "s2", "s3"), c("sp1", "sp2", "sp3"))
)
metadata <- data.frame(area = c("A", "A", "B"), year = c(2001, 2002, 2001))
prepared <- data_prepare(X, metadata = metadata)

data_filter(prepared, area == "A")
data_filter(prepared, area \%in\% c("A", "B") & year == 2001)
data_filter(prepared, area == "A", drop_empty_taxa = FALSE)
}
