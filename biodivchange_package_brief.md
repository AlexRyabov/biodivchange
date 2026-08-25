# Biodiversity Change R Package


## Core Workflow

```r
dat <- data_prepare(
  X,
  sample_id = rownames(X),
  metadata = metadata,
  weighting = "equal"
)

alpha_long <- div_alpha(dat, q = c(0, 1, 2))
alpha_wide <- as_wide(alpha_long)

partition <- div_beta_gamma(
  dat,
  q = c(0, 1, 2),
  group_by = "station"
)

cumulative <- div_beta_gamma_cum(
  dat,
  cumulate_by = "year",
  q = c(0, 1, 2),
  group_by = "station"
)
```

## Function Signatures

| Function | Purpose |
|---|---|
| `data_prepare(X, sample_id = NULL, metadata = NULL, na_action = c("error", "zero"), weighting = c("equal", "abundance"))` | Prepare and validate community data for all downstream functions. |
| `div_alpha(data, q = c(0, 1, 2))` | Sample-level Hill diversity. `q` can include any finite non-negative value, including fractional `q`. |
| `div_alpha_profile(data, q = seq(0, 2, by = 0.25))` | Convenience wrapper for alpha diversity profiles across many `q` values. |
| `div_beta_gamma(data, q = c(0, 1, 2), group_by = NULL)` | Multiplicative alpha, beta, and gamma diversity for all data or within groups. |
| `div_beta_gamma_cum(data, cumulate_by, q = c(0, 1, 2), group_by = NULL)` | Cumulative alpha, beta, and gamma diversity along an ordered variable, such as year or date. |
| `div_change(data, index = "Uq", q = c(0, 1, 2), measure = "dissimilarity", combinations = "i<j", group_by = NULL, incl_species_part = FALSE)` | Pairwise taxonomic compositional change between samples. |
| `div_change_time(data, time, index = "Uq", q = c(0, 1, 2), measure = "dissimilarity", combinations = "i<j", group_by = NULL, incl_species_part = FALSE)` | Pairwise compositional change with `time1`, `time2`, and `interval` columns. |
| `div_change_space(data, x_or_long, y_or_lat, coord_system, index = "Uq", q = c(0, 1, 2), measure = "dissimilarity", combinations = "i<j", group_by = NULL, incl_species_part = FALSE)` | Pairwise compositional change with coordinates and spatial distance. |
| `as_wide(x)` | Convert long-format output into a wide table. |

## Main Output Formats

### Sample-level alpha diversity

`div_alpha()` returns one row per sample and `q` value. The scale is always `alpha`, and the current index is the Hill number.

```r
div_alpha(dat, q = c(0, 1, 2))
```

| sample | scale | index | q | value |
|---|---|---|---:|---:|
| S1 | alpha | hill | 0 | 3.000000 |
| S1 | alpha | hill | 1 | 2.600490 |
| S1 | alpha | hill | 2 | 2.333333 |
| S2 | alpha | hill | 0 | 4.000000 |
| S2 | alpha | hill | 1 | 3.585989 |
| S2 | alpha | hill | 2 | 3.266667 |

### Wide alpha diversity

`as_wide()` moves the `q`-specific values into columns, which is often easier for exploratory tables or export.

```r
as_wide(div_alpha(dat, q = c(0, 0.5, 1, 2)))
```

| sample | scale | hill_q0 | hill_q0.5 | hill_q1 | hill_q2 |
|---|---|---:|---:|---:|---:|
| S1 | alpha | 3 | 2.783612 | 2.600490 | 2.333333 |
| S2 | alpha | 4 | 3.783434 | 3.585989 | 3.266667 |
| S3 | alpha | 4 | 3.650712 | 3.369922 | 3.000000 |
| S4 | alpha | 3 | 2.865251 | 2.749459 | 2.571429 |

### Grouped alpha, beta, and gamma diversity

`div_beta_gamma()` calculates aggregated alpha, pooled gamma, and beta diversity, where beta is gamma divided by alpha. If `group_by` is `NULL`, all samples form one group. If `group_by` is set, the same partition is calculated independently within each group.

```r
div_beta_gamma(dat, q = c(0, 1, 2), group_by = "station")
```

| group | scale | index | q | value |
|---|---|---|---:|---:|
| A | alpha | hill | 0 | 3.500000 |
| A | beta | hill | 0 | 1.428571 |
| A | gamma | hill | 0 | 5.000000 |
| B | alpha | hill | 1 | 3.043922 |
| B | beta | hill | 1 | 1.446621 |
| B | gamma | hill | 1 | 4.403401 |

### Cumulative diversity through time

`div_beta_gamma_cum()` uses an ordered variable, such as year or date, and accumulates samples step by step. The returned table contains the current step, diversity scale, `q` value, diversity value, and number of samples included up to that step.

```r
div_beta_gamma_cum(
  dat,
  cumulate_by = "year",
  q = c(0, 1, 2),
  group_by = "station"
)
```

| group | step | scale | index | q | value | n_samples |
|---|---|---|---|---:|---:|---:|
| A | 2001 | alpha | hill | 0 | 3.000000 | 1 |
| A | 2001 | beta | hill | 0 | 1.000000 | 1 |
| A | 2001 | gamma | hill | 0 | 3.000000 | 1 |
| A | 2002 | alpha | hill | 0 | 3.500000 | 2 |
| A | 2002 | beta | hill | 0 | 1.428571 | 2 |
| A | 2002 | gamma | hill | 0 | 5.000000 | 2 |

## Biodiversity Change Through Time and Space

The change functions compare pairs of samples. `div_change()` returns pairwise similarity or dissimilarity values. `div_change_time()` adds observation times and time intervals. `div_change_space()` adds coordinates and pairwise spatial distances.

| group | sample_id1 | sample_id2 | index | q | value |
|---|---|---|---|---:|---:|
| all | S1 | S2 | dissim_Uq | 0 | 0.666667 |
| all | S1 | S2 | dissim_Uq | 1 | 0.500000 |
| all | S1 | S2 | dissim_Uq | 2 | 0.333333 |
| all | S1 | S3 | SERr | 0 | 0.800000 |

## Notes for Use

- Rows of `X` are samples or communities; columns are taxa or species.
- Values in `X` must be non-negative abundances, frequencies, or incidences.
- `q = 0` corresponds to richness, `q = 1` to exponential Shannon diversity, and `q = 2` to inverse Simpson diversity.
- `group_by` can refer to a metadata column or to an external vector with one value per sample.
- The long format is the default output because it is robust for storage, filtering, joining, and plotting; `as_wide()` is available whenever a wide table is preferable.
