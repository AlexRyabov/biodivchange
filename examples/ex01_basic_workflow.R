# A minimal workflow for taxonomic Hill diversity with biodivchange.

install.packages(setdiff("codyn", rownames(installed.packages())))
library(biodivchange)

# The codyn data contain plant abundances observed repeatedly at Konza Prairie.
# Keep five subplots from one treatment and define one sample per subplot-year.
data("knz_001d", package = "codyn", envir = environment())
knz <- knz_001d[grepl("^D", as.character(knz_001d$subplot)), , drop = FALSE]
knz$sample <- paste(knz$subplot, knz$year, sep = "_")

# Build the community matrix expected by data_prepare(): samples in rows,
# species in columns, and non-negative abundances in cells. Metadata must have
# exactly one row per matrix row and must be arranged in the same order.
X <- xtabs(abundance ~ sample + species, data = knz)
meta <- unique(knz[c("sample", "subplot", "year")])
meta <- meta[match(rownames(X), meta$sample), , drop = FALSE]

# data_prepare() validates the input, calculates within-sample relative
# abundances, metadata, and a grouping-independent weight basis. With
# "equal", every sample has the same basis; use "abundance" when sample totals
# should weight pooled diversity.
# Diversity functions normalise these weights within groups selected at call
# time. The weights do not affect sample-level alpha diversity.
prepared <- data_prepare(
  as.matrix(X),
  sample_id = meta$sample,
  metadata = meta[c("subplot", "year")],
  weighting = "equal"
)

# The returned biodiv_data object retains abundance, relative abundance,
# weights, the weighting method, and metadata for subsequent calculations.
print(prepared)
print(names(prepared))

# div_alpha() returns one local Hill number per sample and diversity order.
# q = 0, 1, and 2 correspond to richness, exponential Shannon diversity, and
# inverse Simpson diversity. Any finite q >= 0 is accepted.
alpha_result <- div_alpha(prepared, q = c(0, 1, 2))
print(head(alpha_result))

# Public diversity functions return tidy long data. as_wide() creates one
# column per index and order, such as hill_q0, hill_q1, and hill_q2 here.
alpha_wide <- as_wide(alpha_result)
print(head(alpha_wide))

# Without group_by, div_beta_gamma() treats all samples as one pool. It returns
# aggregated alpha, pooled gamma, and beta = gamma / alpha for the full data set.
global_partition <- div_beta_gamma(
  prepared,
  q = c(0, 1, 2)
)
print(global_partition)

# The long result can be converted to one row per group, with separate columns
# for alpha, beta, and gamma at each q.
global_wide <- as_wide(global_partition)
print(global_wide)

# In many analyses, samples belong to regions, stations, or treatments. Pass a
# metadata column name to calculate the partition independently within each
# group. Here gamma is total subplot diversity and beta is the effective number
# of distinct sampled communities within that subplot.
grouped_partition <- div_beta_gamma(
  prepared,
  q = c(0, 1, 2),
  group_by = "subplot"
)
print(grouped_partition[grouped_partition$group == meta$subplot[1], ])

# group_by can also be an external vector with one value per matrix row:
# div_beta_gamma(prepared, q = c(0, 1, 2), group_by = meta$subplot)
grouped_wide <- as_wide(grouped_partition)
print(head(grouped_wide))

# To examine accumulation through time or sampling effort, use
# div_beta_gamma_cum(). cumulate_by is required and can name any orderable
# metadata column, such as date, year, or sampling round. Equal values are added
# as one block. group_by remains optional; here accumulation runs separately for
# each subplot. Omitting group_by would produce one trajectory for all samples.
cumulative_result <- div_beta_gamma_cum(
  prepared,
  cumulate_by = "year",
  q = 1,
  group_by = "subplot"
)
cumulative_wide <- as_wide(cumulative_result)
print(head(cumulative_wide))

# Convert the cumulative result once and draw the three diversity components.
groups <- unique(cumulative_wide$group)
colours <- grDevices::hcl.colors(length(groups), "Dark 3")
columns <- c("alpha_hill_q1", "beta_hill_q1", "gamma_hill_q1")
titles <- c("alpha", "beta", "gamma")
y_labels <- c(
  "Effective number of species",
  "Effective number of communities",
  "Effective number of species"
)

old_par <- par(mfrow = c(1, 3))
for (j in seq_along(columns)) {
  plot(
    range(cumulative_wide$step),
    range(cumulative_wide[[columns[j]]]),
    type = "n",
    xlab = "Year",
    ylab = y_labels[j],
    main = titles[j]
  )
  for (i in seq_along(groups)) {
    rows <- cumulative_wide$group == groups[i]
    lines(
      cumulative_wide$step[rows],
      cumulative_wide[[columns[j]]][rows],
      col = colours[i],
      lwd = 2
    )
  }
}
legend("bottom", legend = groups, col = colours, lty = 1, horiz = TRUE, bty = "n")
par(old_par)
