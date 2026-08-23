# biodivchange

`biodivchange` is an R package for matrix-based calculations of biodiversity
and biodiversity change. Samples or communities are rows, taxa are columns,
and entries are non-negative abundance, frequency, or incidence values.

The package implements data preparation, sample-level taxonomic Hill diversity,
and multiplicative partitioning into aggregated alpha, gamma, and beta
diversity. Results use a stable tidy long format and can be converted to wide
format with `as_wide()`.

## Installation

Install the development version from GitHub:

```r
install.packages("remotes")
remotes::install_github("AlexRyabov/biodivchange")
```

Then load the package:

```r
library(biodivchange)
```

## Example

Create a community matrix with four samples and five species. Rows are samples,
columns are species, and values are abundances.

```r
X <- matrix(
  c(4, 1, 0, 2, 0,
    1, 1, 2, 0, 3,
    0, 3, 1, 4, 1,
    2, 0, 3, 1, 0),
  nrow = 4,
  byrow = TRUE,
  dimnames = list(
    c("S1", "S2", "S3", "S4"),
    c("sp_a", "sp_b", "sp_c", "sp_d", "sp_e")
  )
)

X
```

```text
   sp_a sp_b sp_c sp_d sp_e
S1    4    1    0    2    0
S2    1    1    2    0    3
S3    0    3    1    4    1
S4    2    0    3    1    0
```

Prepare the data with sample metadata. `weighting = "abundance"` uses sample
totals as the weight basis; `weighting = "equal"` gives each sample equal
influence after weights are normalised inside the selected group.

```r
dat <- data_prepare(
  X,
  sample_id = rownames(X),
  metadata = data.frame(
    station = c("A", "A", "B", "B"),
    year = c(2001, 2002, 2001, 2002)
  ),
  weighting = "abundance"
)
```

`div_alpha()` returns one Hill diversity value for every sample and diversity
order. `q = 0`, `q = 1`, and `q = 2` correspond to richness, exponential
Shannon diversity, and inverse Simpson diversity.

```r
div_alpha(dat, q = c(0, 1, 2))
```

```text
   sample station year scale index q    value
1      S1       A 2001 alpha  hill 0 3.000000
2      S1       A 2001 alpha  hill 1 2.600490
3      S1       A 2001 alpha  hill 2 2.333333
4      S2       A 2002 alpha  hill 0 4.000000
5      S2       A 2002 alpha  hill 1 3.585989
6      S2       A 2002 alpha  hill 2 3.266667
7      S3       B 2001 alpha  hill 0 4.000000
8      S3       B 2001 alpha  hill 1 3.369922
9      S3       B 2001 alpha  hill 2 3.000000
10     S4       B 2002 alpha  hill 0 3.000000
11     S4       B 2002 alpha  hill 1 2.749459
12     S4       B 2002 alpha  hill 2 2.571429
```

Without `group_by`, `div_beta_gamma()` treats all samples as one pool. It
returns aggregated alpha, pooled gamma, and beta diversity, where beta is
defined as `gamma / alpha`.

```r
div_beta_gamma(dat, q = c(0, 1, 2))
```

```text
  group scale index q    value
1   all alpha  hill 0 3.500000
2   all alpha  hill 1 3.047181
3   all alpha  hill 2 2.730519
4   all gamma  hill 0 5.000000
5   all gamma  hill 1 4.896300
6   all gamma  hill 2 4.805714
7   all  beta  hill 0 1.428571
8   all  beta  hill 1 1.606829
9   all  beta  hill 2 1.760000
```

With `group_by`, the same partition is calculated independently for each group.
`group_by` can name a metadata column or be an external vector with one value
per sample.

```r
div_beta_gamma(dat, q = c(0, 1, 2), group_by = "station")
```

```text
   group scale index q    value
1      A alpha  hill 0 3.500000
2      A alpha  hill 1 3.053740
3      A alpha  hill 2 2.722222
4      B alpha  hill 0 3.500000
5      B alpha  hill 1 3.044571
6      B alpha  hill 2 2.743902
7      A gamma  hill 0 5.000000
8      A gamma  hill 1 4.626396
9      A gamma  hill 2 4.260870
10     B gamma  hill 0 5.000000
11     B gamma  hill 1 4.435988
12     B gamma  hill 2 4.090909
13     A  beta  hill 0 1.428571
14     A  beta  hill 1 1.514993
15     A  beta  hill 2 1.565217
16     B  beta  hill 0 1.428571
17     B  beta  hill 1 1.457016
18     B  beta  hill 2 1.490909
```

`div_beta_gamma_cum()` calculates cumulative partitions through an orderable
metadata column, such as year or sampling round. Equal values are added as one
block.

```r
div_beta_gamma_cum(
  dat,
  cumulate_by = "year",
  q = c(0, 1, 2),
  group_by = "station"
)
```

```text
   group step scale index q    value n_samples
1      A 2001 alpha  hill 0 3.000000         1
2      A 2001 alpha  hill 1 2.600490         1
3      A 2001 alpha  hill 2 2.333333         1
4      A 2001 gamma  hill 0 3.000000         1
5      A 2001 gamma  hill 1 2.600490         1
6      A 2001 gamma  hill 2 2.333333         1
7      A 2001  beta  hill 0 1.000000         1
8      A 2001  beta  hill 1 1.000000         1
9      A 2001  beta  hill 2 1.000000         1
10     A 2002 alpha  hill 0 3.500000         2
11     A 2002 alpha  hill 1 3.053740         2
12     A 2002 alpha  hill 2 2.722222         2
13     A 2002 gamma  hill 0 5.000000         2
14     A 2002 gamma  hill 1 4.626396         2
15     A 2002 gamma  hill 2 4.260870         2
16     A 2002  beta  hill 0 1.428571         2
17     A 2002  beta  hill 1 1.514993         2
18     A 2002  beta  hill 2 1.565217         2
19     B 2001 alpha  hill 0 4.000000         1
20     B 2001 alpha  hill 1 3.369922         1
21     B 2001 alpha  hill 2 3.000000         1
22     B 2001 gamma  hill 0 4.000000         1
23     B 2001 gamma  hill 1 3.369922         1
24     B 2001 gamma  hill 2 3.000000         1
25     B 2001  beta  hill 0 1.000000         1
26     B 2001  beta  hill 1 1.000000         1
27     B 2001  beta  hill 2 1.000000         1
28     B 2002 alpha  hill 0 3.500000         2
29     B 2002 alpha  hill 1 3.044571         2
30     B 2002 alpha  hill 2 2.743902         2
31     B 2002 gamma  hill 0 5.000000         2
32     B 2002 gamma  hill 1 4.435988         2
33     B 2002 gamma  hill 2 4.090909         2
34     B 2002  beta  hill 0 1.428571         2
35     B 2002  beta  hill 1 1.457016         2
36     B 2002  beta  hill 2 1.490909         2
```

Use `as_wide()` when one row per sample or group is easier to work with.

```r
as_wide(div_alpha(dat, q = c(0, 0.5, 1, 2)))
```

```text
  sample station year scale hill_q0 hill_q0.5  hill_q1  hill_q2
1     S1       A 2001 alpha       3  2.783612 2.600490 2.333333
2     S2       A 2002 alpha       4  3.783434 3.585989 3.266667
3     S3       B 2001 alpha       4  3.650712 3.369922 3.000000
4     S4       B 2002 alpha       3  2.865251 2.749459 2.571429
```
