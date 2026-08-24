install.packages(setdiff(
  c("codyn", "ggplot2", "patchwork", "vegan"),
  rownames(installed.packages())
))
library(biodivchange)
library(patchwork)
library(vegan)

data("knz_001d", package = "codyn", envir = environment())
knz <- knz_001d[grepl("^D", as.character(knz_001d$subplot)), , drop = FALSE]
knz$sample <- paste(knz$subplot, knz$year, sep = "_")

X <- xtabs(abundance ~ sample + species, data = knz)
meta <- unique(knz[c("sample", "subplot", "year")])
meta <- meta[match(rownames(X), meta$sample), , drop = FALSE]

prepared <- data_prepare(
  as.matrix(X),
  sample_id = meta$sample,
  metadata = meta[c("subplot", "year")],
  weighting = "equal"
)

# q = 1 gives one cumulative trajectory per subplot in each diversity panel.
biodivchange_start <- Sys.time()
result <- div_beta_gamma_cum(
  prepared,
  cumulate_by = "year",
  q = 1,
  group_by = "subplot"
)
biodivchange_time <- as.numeric(difftime(
  Sys.time(), biodivchange_start, units = "secs"
))
result_wide <- as_wide(result)

subplot_levels <- unique(as.character(result_wide$group))
subplot_colours <- setNames(
  grDevices::hcl.colors(length(subplot_levels), palette = "Dark 3"),
  subplot_levels
)

make_diversity_plot <- function(wide_result, title, colours) {
  make_panel <- function(value_column, panel_title, y_title) {
    ggplot2::ggplot(
      wide_result,
      ggplot2::aes(
        x = step,
        y = .data[[value_column]],
        colour = group,
        group = group
      )
    ) +
      ggplot2::geom_line(linewidth = 0.7, alpha = 0.9) +
      ggplot2::geom_point(size = 1.2, alpha = 0.9) +
      ggplot2::scale_colour_manual(values = colours, name = "Subplot") +
      ggplot2::labs(x = "Year", y = y_title, title = panel_title) +
      ggplot2::theme_bw(base_size = 11) +
      ggplot2::theme(panel.grid.minor = ggplot2::element_blank())
  }

  alpha_plot <- make_panel(
    "alpha_hill_q1", "alpha", "Effective number of species"
  )
  beta_plot <- make_panel(
    "beta_hill_q1", "beta", "Effective number of communities"
  )
  gamma_plot <- make_panel(
    "gamma_hill_q1", "gamma", "Effective number of species"
  )

  (alpha_plot | beta_plot | gamma_plot) +
    patchwork::plot_layout(guides = "collect") +
    patchwork::plot_annotation(title = title) &
    ggplot2::theme(legend.position = "bottom")
}

diversity_plot <- make_diversity_plot(
  result_wide,
  title = "Cumulative diversity partitioning in Konza Prairie",
  colours = subplot_colours
)

print(diversity_plot)

# Independent cumulative calculation with vegan for comparison.
vegan_start <- Sys.time()
vegan_results <- list()

for (subplot in unique(as.character(meta$subplot))) {
  subplot_rows <- which(as.character(meta$subplot) == subplot)
  subplot_years <- sort(unique(meta$year[subplot_rows]))

  for (current_year in subplot_years) {
    interval_rows <- subplot_rows[meta$year[subplot_rows] <= current_year]
    interval_X <- as.matrix(X[interval_rows, , drop = FALSE])
    interval_p <- sweep(interval_X, 1L, rowSums(interval_X), "/")
    n_interval_samples <- nrow(interval_X)

    alpha_vegan <- exp(mean(as.numeric(renyi(
      interval_X,
      scales = 1,
      hill = FALSE
    ))))
    gamma_vegan <- as.numeric(renyi(
      matrix(colMeans(interval_p), nrow = 1L),
      scales = 1,
      hill = TRUE
    ))

    vegan_results[[length(vegan_results) + 1L]] <- data.frame(
      group = subplot,
      step = current_year,
      scale = c("alpha", "beta", "gamma"),
      index = "hill",
      q = 1,
      value = c(alpha_vegan, gamma_vegan / alpha_vegan, gamma_vegan),
      n_samples = n_interval_samples,
      stringsAsFactors = FALSE
    )
  }
}

vegan_result <- do.call(rbind, vegan_results)
vegan_time <- as.numeric(difftime(Sys.time(), vegan_start, units = "secs"))
vegan_result_wide <- as_wide(vegan_result)

cat(sprintf(
  "Calculation time\n  biodivchange: %.3f ms\n  vegan:         %.3f ms\n",
  biodivchange_time * 1000,
  vegan_time * 1000
))

vegan_plot <- make_diversity_plot(
  vegan_result_wide,
  title = "Cumulative diversity partitioning in Konza Prairie: vegan",
  colours = subplot_colours
)
print(vegan_plot)
