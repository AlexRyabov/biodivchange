\name{div_change}
\alias{div_change}
\title{Pairwise taxonomic compositional change}
\usage{
div_change(
  data,
  index = "Uq",
  q = c(0, 1, 2),
  measure = "dissimilarity",
  combinations = "i<j",
  group_by = NULL,
  incl_species_part = FALSE
)
}
\arguments{
\item{data}{A \code{biodiv_data} object returned by \code{data_prepare()}.}
\item{index}{Character vector of change indices. Supported values are \code{"Uq"} for calculating Jaccard-type overlap (similarity) or its complement (dissimilarity) for a diversity order \code{q}; aliases \code{"U0"}, \code{"U1"}, and \code{"U2"} for \code{"Uq"} at \code{q = 0}, \code{q = 1}, and \code{q = 2}; and \code{"SERr"} or \code{"SERa"} following Hillebrand et al. (2018).}
\item{q}{Finite numeric diversity orders greater than or equal to zero. Used only when \code{"Uq"} is requested. Fixed indices ignore \code{q}: \code{"SERr"} and \code{"U0"} use order 0, \code{"U1"} uses order 1, and \code{"SERa"} and \code{"U2"} use order 2.}
\item{measure}{Either \code{"dissimilarity"} (default) or \code{"similarity"}.}
\item{combinations}{Which ordered row pairs to return: \code{"i<j"} for unique unordered pairs, \code{"i!=j"} for both directions without the diagonal, or \code{"i,j"} for all pairs including the diagonal.}
\item{group_by}{Optional metadata column name, vector of metadata column names, or external vector with one value per sample. Multiple metadata columns are combined with \code{"."}. Existing metadata names take precedence over interpreting a character vector as external values. When \code{NULL}, all samples form one group. Pairs are calculated only within groups.}
\item{incl_species_part}{Logical. If \code{TRUE}, include species partitioning in the result: effective total, common, non-shared, extinct, and immigrant species columns when indexes are \code{"SERr"} and \code{"SERa"}.}
}
\value{
A tidy long-format data frame with columns:
\describe{
\item{group}{Group label. When \code{group_by = NULL}, all sample pairs are
returned as group \code{"all"}.}
\item{sample_id1}{Identifier of the first sample in the pair.}
\item{sample_id2}{Identifier of the second sample in the pair.}
\item{index}{Change index name, including the selected measure for overlap
indices, for example \code{"dissim_Uq"} or \code{"sim_Uq"}.}
\item{q}{Diversity order used by the index.}
\item{value}{Calculated pairwise similarity or dissimilarity value.}
\item{S_total, S_common, S_nonshared, S_ext, S_imm}{Optional species
partitioning columns returned when \code{incl_species_part = TRUE}.}
}
}
\description{Calculates pairwise taxonomic change between samples from a prepared community matrix. Rows are compared as equally weighted assemblages after the row-wise normalisation performed by \code{data_prepare()}.}
\references{Gotelli NJ, Chao A, and Colwell RK (2024). Measuring and Estimating Species Richness, Taxonomic and Phylogenetic Diversity, and Related Biotic (Dis)similarity Indices From Sampling Data. Encyclopedia of Biodiversity 5, 314-339.

Hillebrand H, Blasius B, Borer ET, Chase JM, Downing JA, Eriksson BK, Filstrup CT, Harpole WS, Hodapp D, Larsen S, Lewandowska AM, Seabloom EW, Van de Waal DB, and Ryabov AB (2018). Biodiversity change is uncoupled from species richness trends: Consequences for conservation and monitoring. Journal of Applied Ecology 55, 169-184.}
