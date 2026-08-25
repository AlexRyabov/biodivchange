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
## Short description

The package provides matrix-based functions for calculating alpha, beta, and gamma diversity, as well as biodiversity change through time and across space.

The basic workflow is standardized. First, the community matrix and metadata are passed to `data_prepare()`. This function validates the data, normalizes the abundance matrix by sample, stores sample metadata, and defines the weighting scheme. All subsequent functions then work with this prepared `biodiv_data` object. This makes the workflow convenient because data preparation and option selection are handled once, and the same object can be reused by all other functions.

Most functions return a data frame in long format. This format is convenient for saving, filtering, joining, and combining results across different analyses. If a wide table is more convenient, `as_wide()` converts the output so that different diversity indices and `q` values become separate columns.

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

Prepare the data with sample metadata. `weighting = "equal"` gives each sample
equal influence after weights are normalised inside the selected group;
`weighting = "abundance"` uses sample totals as the weight basis.

```r
dat <- data_prepare(
  X,
  sample_id = rownames(X),
  metadata = data.frame(
    station = c("A", "A", "B", "B"),
    year = c(2001, 2002, 2001, 2002)
  ),
  weighting = "equal"
)
```

`div_alpha()` returns one Hill diversity value for every sample and diversity
order. `q = 0`, `q = 1`, and `q = 2` correspond to richness, exponential
Shannon diversity, and inverse Simpson diversity.

```r
div_alpha(dat, q = c(0, 1, 2))
```

```text
   sample scale index q    value
1      S1 alpha  hill 0 3.000000
2      S1 alpha  hill 1 2.600490
3      S1 alpha  hill 2 2.333333
4      S2 alpha  hill 0 4.000000
5      S2 alpha  hill 1 3.585989
6      S2 alpha  hill 2 3.266667
7      S3 alpha  hill 0 4.000000
8      S3 alpha  hill 1 3.369922
9      S3 alpha  hill 2 3.000000
10     S4 alpha  hill 0 3.000000
11     S4 alpha  hill 1 2.749459
12     S4 alpha  hill 2 2.571429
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
2   all alpha  hill 1 3.048827
3   all alpha  hill 2 2.745525
4   all  beta  hill 0 1.428571
5   all  beta  hill 1 1.592999
6   all  beta  hill 2 1.723868
7   all gamma  hill 0 5.000000
8   all gamma  hill 1 4.856778
9   all gamma  hill 2 4.732923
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
5      B alpha  hill 1 3.043922
6      B alpha  hill 2 2.769231
7      A  beta  hill 0 1.428571
8      A  beta  hill 1 1.514993
9      A  beta  hill 2 1.565217
10     B  beta  hill 0 1.428571
11     B  beta  hill 1 1.446621
12     B  beta  hill 2 1.471698
13     A gamma  hill 0 5.000000
14     A gamma  hill 1 4.626396
15     A gamma  hill 2 4.260870
16     B gamma  hill 0 5.000000
17     B gamma  hill 1 4.403401
18     B gamma  hill 2 4.075472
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
4      A 2001  beta  hill 0 1.000000         1
5      A 2001  beta  hill 1 1.000000         1
6      A 2001  beta  hill 2 1.000000         1
7      A 2001 gamma  hill 0 3.000000         1
8      A 2001 gamma  hill 1 2.600490         1
9      A 2001 gamma  hill 2 2.333333         1
10     A 2002 alpha  hill 0 3.500000         2
11     A 2002 alpha  hill 1 3.053740         2
12     A 2002 alpha  hill 2 2.722222         2
13     A 2002  beta  hill 0 1.428571         2
14     A 2002  beta  hill 1 1.514993         2
15     A 2002  beta  hill 2 1.565217         2
16     A 2002 gamma  hill 0 5.000000         2
17     A 2002 gamma  hill 1 4.626396         2
18     A 2002 gamma  hill 2 4.260870         2
19     B 2001 alpha  hill 0 4.000000         1
20     B 2001 alpha  hill 1 3.369922         1
21     B 2001 alpha  hill 2 3.000000         1
22     B 2001  beta  hill 0 1.000000         1
23     B 2001  beta  hill 1 1.000000         1
24     B 2001  beta  hill 2 1.000000         1
25     B 2001 gamma  hill 0 4.000000         1
26     B 2001 gamma  hill 1 3.369922         1
27     B 2001 gamma  hill 2 3.000000         1
28     B 2002 alpha  hill 0 3.500000         2
29     B 2002 alpha  hill 1 3.043922         2
30     B 2002 alpha  hill 2 2.769231         2
31     B 2002  beta  hill 0 1.428571         2
32     B 2002  beta  hill 1 1.446621         2
33     B 2002  beta  hill 2 1.471698         2
34     B 2002 gamma  hill 0 5.000000         2
35     B 2002 gamma  hill 1 4.403401         2
36     B 2002 gamma  hill 2 4.075472         2
```

Use `as_wide()` when one row per sample or group is easier to work with.

```r
as_wide(div_alpha(dat, q = c(0, 0.5, 1, 2)))
```

```text
  sample scale hill_q0 hill_q0.5  hill_q1  hill_q2
1     S1 alpha       3  2.783612 2.600490 2.333333
2     S2 alpha       4  3.783434 3.585989 3.266667
3     S3 alpha       4  3.650712 3.369922 3.000000
4     S4 alpha       3  2.865251 2.749459 2.571429
```

## Short package overview

For a short description of the package, its main workflow, function signatures,
and example output tables, see
[biodivchange_package_brief.md](biodivchange_package_brief.md).
