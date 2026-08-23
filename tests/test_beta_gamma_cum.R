library(biodivchange)

X <- matrix(
  c(3, 0, 1,
    1, 0, 0,
    0, 2, 0,
    1, 1, 2),
  nrow = 4,
  byrow = TRUE,
  dimnames = list(paste0("S", 1:4), paste0("sp", 1:3))
)
dates <- as.Date(c("2001-03-01", "2001-01-01", "2001-01-01", "2001-02-01"))
q <- c(0, 0.5, 1, 2)

for (weighting in c("abundance", "equal")) {
  data <- data_prepare(
    X,
    metadata = data.frame(date = dates),
    weighting = weighting
  )
  cumulative <- div_beta_gamma_cum(data, cumulate_by = "date", q = q)
  accumulation_dates <- sort(unique(dates))

  stopifnot(
    identical(
      names(cumulative),
      c("group", "step", "scale", "index", "q", "value", "n_samples")
    ),
    identical(unique(cumulative$group), "all"),
    inherits(cumulative$step, "Date"),
    identical(unique(cumulative$step), accumulation_dates),
    identical(unique(cumulative$scale), c("alpha", "gamma", "beta")),
    nrow(cumulative) == length(accumulation_dates) * 3L * length(q),
    all(cumulative$n_samples[cumulative$step == accumulation_dates[1L]] == 2L)
  )

  for (current_date in accumulation_dates) {
    included <- dates <= current_date
    reference <- div_beta_gamma(
      data_prepare(X[included, , drop = FALSE], weighting = weighting),
      q
    )
    observed <- cumulative[cumulative$step == current_date, ]

    for (scale_name in c("alpha", "gamma", "beta")) {
      stopifnot(isTRUE(all.equal(
        observed$value[observed$scale == scale_name],
        reference$value[reference$scale == scale_name],
        tolerance = 1e-12,
        check.attributes = FALSE
      )))
    }
  }
}

group <- rep(c("A", "B"), each = nrow(X))
group_dates <- rep(dates, 2)
grouped <- data_prepare(
  rbind(X, X),
  sample_id = paste0("GS", seq_len(2L * nrow(X))),
  metadata = data.frame(area = group, date = group_dates),
  weighting = "abundance"
)
grouped_cumulative <- div_beta_gamma_cum(
  grouped,
  cumulate_by = "date",
  q = c(0, 1, 2),
  group_by = "area"
)
external_cumulative <- div_beta_gamma_cum(
  grouped,
  cumulate_by = group_dates,
  q = c(0, 1, 2),
  group_by = group
)
stopifnot(
  identical(unique(grouped_cumulative$group), c("A", "B")),
  nrow(grouped_cumulative) == 2L * 3L * 3L * 3L,
  identical(grouped_cumulative, external_cumulative)
)

numeric_time <- data_prepare(X, metadata = data.frame(year = c(3, 1, 1, 2)))
numeric_cumulative <- div_beta_gamma_cum(numeric_time, "year", q = 1)
character_cumulative <- div_beta_gamma_cum(
  data_prepare(X),
  cumulate_by = c("c", "a", "a", "b"),
  q = 1
)
stopifnot(
  is.numeric(numeric_cumulative$step),
  identical(unique(numeric_cumulative$step), c(1, 2, 3)),
  identical(unique(numeric_cumulative$n_samples), c(2L, 3L, 4L)),
  is.character(character_cumulative$step),
  identical(unique(character_cumulative$step), c("a", "b", "c"))
)

missing_step_error <- try(div_beta_gamma_cum(data_prepare(X)), silent = TRUE)
unknown_step_error <- try(
  div_beta_gamma_cum(numeric_time, "missing"),
  silent = TRUE
)
short_step_error <- try(
  div_beta_gamma_cum(numeric_time, c(1, 2)),
  silent = TRUE
)
missing_value_error <- try(
  div_beta_gamma_cum(numeric_time, c(1, 2, NA, 3)),
  silent = TRUE
)
stopifnot(
  inherits(missing_step_error, "try-error"),
  inherits(unknown_step_error, "try-error"),
  inherits(short_step_error, "try-error"),
  inherits(missing_value_error, "try-error")
)

numeric_cumulative_wide <- as_wide(numeric_cumulative)
stopifnot(
  identical(
    names(numeric_cumulative_wide),
    c("group", "step", "n_samples", "alpha_hill_q1", "beta_hill_q1",
      "gamma_hill_q1")
  ),
  nrow(numeric_cumulative_wide) == 3L
)
