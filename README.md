# biodivchange

`biodivchange` is an R package for matrix-based calculations of biodiversity
and biodiversity change. Samples or communities are rows, taxa are columns,
and entries are non-negative abundance, frequency, or incidence values.

The package implements data preparation, sample-level taxonomic Hill diversity,
and multiplicative partitioning into aggregated alpha, gamma, and beta
diversity. Results use a stable tidy long format and can be converted to wide
format with `as_wide()`.

```r
X <- matrix(
  c(4, 1, 0,
    1, 1, 2),
  nrow = 2,
  byrow = TRUE
)

dat <- data_prepare(
  X,
  sample_id = c("S1", "S2"),
  groupby = c("A", "A"),
  weighting = "abundance"
)

div_alpha(dat, q = c(0, 1, 2))

div_gamma(dat, q = c(0, 1, 2))

div_partition(dat, q = c(0, 1, 2))

div_partition_cum(dat, q = c(0, 1, 2))

as_wide(div_alpha(dat, q = c(0, 0.5, 1, 2)))
```

`data_prepare()` retains both the original abundance matrix and row-normalised
relative abundances. It also calculates sample weights within each group.
`weighting = "abundance"` assigns weights proportional to sample totals and is
equivalent to pooling raw abundances for gamma diversity. `weighting = "equal"`
assigns every sample weight `1 / N` and gives each sample equal influence.

`div_alpha()` returns diversity for every sample. `div_partition()` returns
aggregated alpha, gamma, and beta diversity for every group, with beta defined
as gamma divided by alpha, following Gotelli, Chao, and Colwell (2024).

