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
# abundances, and stores metadata and sample weights. With "abundance",
# weights are proportional to sample totals within each group; use "equal"
# to give every sample in a group weight 1 / N. The weights affect aggregated
# alpha and gamma, and therefore beta, but not sample-level alpha diversity.
prepared <- data_prepare(
  as.matrix(X),
  sample_id = meta$sample,
  dates = meta$year,
  groupby = meta$subplot,
  weighting = "abundance"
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

# div_partition() performs multiplicative partitioning independently for each
# group defined in data_prepare(). It returns aggregated alpha, gamma, and
# beta = gamma / alpha in a single long table.
partition_result <- div_partition(prepared, q = c(0, 1, 2))
print(partition_result[partition_result$group == meta$subplot[1], ])

partition_wide <- as_wide(partition_result)
print(head(partition_wide))

# div_partition_cum() sorts samples by date within each group and repeats the
# partition after adding all samples from each successive date. The output
# includes the current date and the cumulative number of samples.
cumulative_result <- div_partition_cum(prepared, q = 1)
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
    range(cumulative_wide$date),
    range(cumulative_wide[[columns[j]]]),
    type = "n",
    xlab = "Year",
    ylab = y_labels[j],
    main = titles[j]
  )
  for (i in seq_along(groups)) {
    rows <- cumulative_wide$group == groups[i]
    lines(
      cumulative_wide$date[rows],
      cumulative_wide[[columns[j]]][rows],
      col = colours[i],
      lwd = 2
    )
  }
}
legend("bottom", legend = groups, col = colours, lty = 1, horiz = TRUE, bty = "n")
par(old_par)
