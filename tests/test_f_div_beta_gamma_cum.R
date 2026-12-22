library(biodivchange)

X <- matrix(
  c(30, 0, 10, 5,
    1, 0, 0, 2,
    0, 2, 0, 0,
    1, 1, 2, 6),
  nrow = 4,
  byrow = TRUE,
  dimnames = list(paste0("S", 1:4), paste0("sp", 1:4))
)
D <- as.matrix(dist(c(0, 0.2, 0.55, 1)))
dimnames(D) <- list(colnames(X), colnames(X))
D_zero <- D
D_zero["sp1", "sp2"] <- D_zero["sp2", "sp1"] <- 0

dates <- as.Date(c("2001-03-01", "2001-01-01", "2001-01-01", "2001-02-01"))
accumulation_dates <- sort(unique(dates))
q <- c(0, 0.5, 1, 2)

for (weighting in c("abundance", "equal")) {
  data <- data_prepare(
    X,
    metadata = data.frame(date = dates),
    weighting = weighting
  )

  for (tau in list("mean", "max", 0.4)) {
    cumulative <- f_div_beta_gamma_cum(
      data, D, cumulate_by = "date", q = q, tau = tau
    )
    stopifnot(
      identical(
        names(cumulative),
        c("group", "step", "scale", "index", "q", "tau", "tau_value", "value",
          "n_samples")
      ),
      identical(unique(cumulative$group), "all"),
      identical(unique(cumulative$index), "functional_hill"),
      inherits(cumulative$step, "Date"),
      identical(unique(cumulative$step), accumulation_dates),
      identical(unique(cumulative$scale), c("alpha", "beta", "gamma")),
      nrow(cumulative) == length(accumulation_dates) * 3L * length(q),
      all(cumulative$n_samples[cumulative$step == accumulation_dates[1L]] == 2L),
      length(unique(cumulative$tau_value)) == 1L
    )

    # Every step equals the partition of the included samples at the same tau
    for (current_date in accumulation_dates) {
      included <- dates <= current_date
      reference <- f_div_beta_gamma(
        data_prepare(X[included, , drop = FALSE], weighting = weighting),
        D,
        q = q,
        tau = cumulative$tau_value[1L]
      )
      observed <- cumulative[cumulative$step == current_date, ]
      stopifnot(isTRUE(all.equal(
        observed$value, reference$value, tolerance = 1e-12
      )))
    }

    # The last step equals the partition of all samples, including its tau
    last <- cumulative[cumulative$step == max(dates), ]
    complete <- f_div_beta_gamma(data, D, q = q, tau = tau)
    stopifnot(
      isTRUE(all.equal(last$value, complete$value, tolerance = 1e-12)),
      isTRUE(all.equal(last$tau_value, complete$tau_value))
    )
  }

  # tau = "min" equals taxonomic diversity, also with a zero distance
  taxonomic <- div_beta_gamma_cum(data, cumulate_by = "date", q = q)
  for (distances in list(D, D_zero)) {
    functional <- f_div_beta_gamma_cum(
      data, distances, cumulate_by = "date", q = q, tau = "min"
    )
    stopifnot(
      isTRUE(all.equal(functional$value, taxonomic$value, tolerance = 1e-12)),
      identical(functional$n_samples, taxonomic$n_samples)
    )
  }
}

group <- rep(c("A", "B"), each = nrow(X))
group_dates <- rep(dates, 2)
grouped <- data_prepare(
  rbind(X, X[, 4:1]),
  sample_id = paste0("GS", seq_len(2L * nrow(X))),
  metadata = data.frame(area = group, date = group_dates),
  weighting = "abundance"
)
grouped_cumulative <- f_div_beta_gamma_cum(
  grouped, D, cumulate_by = "date", group_by = "area"
)
external_cumulative <- f_div_beta_gamma_cum(
  grouped, D, cumulate_by = group_dates, group_by = group
)
grouped_last <- grouped_cumulative[grouped_cumulative$step == max(dates), ]
grouped_complete <- f_div_beta_gamma(grouped, D, group_by = "area")
for (area in c("A", "B")) {
  stopifnot(isTRUE(all.equal(
    grouped_last$value[grouped_last$group == area],
    grouped_complete$value[grouped_complete$group == area],
    tolerance = 1e-12
  )))
}
stopifnot(
  identical(unique(grouped_cumulative$group), c("A", "B")),
  nrow(grouped_cumulative) == 2L * 3L * 3L * 3L,
  identical(grouped_cumulative, external_cumulative),
  length(unique(grouped_cumulative$tau_value)) == 1L
)

numeric_time <- data_prepare(X, metadata = data.frame(year = c(3, 1, 1, 2)))
numeric_cumulative <- f_div_beta_gamma_cum(numeric_time, D, "year", q = 1)
character_cumulative <- f_div_beta_gamma_cum(
  data_prepare(X), D, cumulate_by = c("c", "a", "a", "b"), q = 1
)
single_sample <- f_div_beta_gamma_cum(
  data_prepare(X[1, , drop = FALSE]), D, cumulate_by = 1
)
stopifnot(
  is.numeric(numeric_cumulative$step),
  identical(unique(numeric_cumulative$step), c(1, 2, 3)),
  identical(unique(numeric_cumulative$n_samples), c(2L, 3L, 4L)),
  is.character(character_cumulative$step),
  identical(unique(character_cumulative$step), c("a", "b", "c")),
  all.equal(single_sample$value[single_sample$scale == "beta"], c(1, 1, 1))
)

expect_error <- function(expr, pattern) {
  result <- try(expr, silent = TRUE)
  stopifnot(inherits(result, "try-error"), grepl(pattern, result))
}
expect_error(f_div_beta_gamma_cum(data_prepare(X), D), "cumulate_by")
expect_error(f_div_beta_gamma_cum(numeric_time, D, "missing"), "cumulate_by")
expect_error(f_div_beta_gamma_cum(numeric_time, D, c(1, 2)), "cumulate_by")
expect_error(f_div_beta_gamma_cum(numeric_time, D, c(1, 2, NA, 3)), "cumulate_by")
expect_error(f_div_beta_gamma_cum(numeric_time, D, "year", tau = "median"), "tau must be")
expect_error(f_div_beta_gamma_cum(numeric_time, D, "year", tau = 0), "tau must be")

numeric_cumulative_wide <- as_wide(numeric_cumulative)
stopifnot(
  identical(
    names(numeric_cumulative_wide),
    c("group", "step", "tau", "tau_value", "n_samples",
      "alpha_functional_hill_q1", "beta_functional_hill_q1",
      "gamma_functional_hill_q1")
  ),
  nrow(numeric_cumulative_wide) == 3L
)
