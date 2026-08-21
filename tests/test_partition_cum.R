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
    dates = dates,
    groupby = rep("G", nrow(X)),
    weighting = weighting
  )
  cumulative <- div_partition_cum(data, q)
  accumulation_dates <- sort(unique(dates))

  stopifnot(
    identical(
      names(cumulative),
      c("sample", "group", "date", "x", "y", "scale", "index", "q",
        "value", "n_samples")
    ),
    identical(unique(cumulative$date), accumulation_dates),
    identical(unique(cumulative$scale), c("alpha", "gamma", "beta")),
    nrow(cumulative) == length(accumulation_dates) * 3L * length(q),
    all(cumulative$n_samples[cumulative$date == accumulation_dates[1L]] == 2L)
  )

  for (current_date in accumulation_dates) {
    included <- dates <= current_date
    reference <- div_partition(
      data_prepare(
        X[included, , drop = FALSE],
        groupby = rep("G", sum(included)),
        weighting = weighting
      ),
      q
    )
    observed <- cumulative[cumulative$date == current_date, ]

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

grouped <- data_prepare(
  rbind(X, X),
  sample_id = paste0("GS", seq_len(2L * nrow(X))),
  dates = rep(dates, 2),
  groupby = rep(c("A", "B"), each = nrow(X)),
  weighting = "abundance"
)
grouped_cumulative <- div_partition_cum(grouped, q = c(0, 1, 2))
stopifnot(
  identical(unique(grouped_cumulative$sample), c("A", "B")),
  identical(unique(grouped_cumulative$group), c("A", "B")),
  nrow(grouped_cumulative) == 2L * 3L * 3L * 3L
)

missing_date_error <- try(
  div_partition_cum(data_prepare(X), q = c(0, 1, 2)),
  silent = TRUE
)
stopifnot(inherits(missing_date_error, "try-error"))

numeric_time <- data_prepare(
  X,
  dates = c(3, 1, 1, 2),
  groupby = rep("G", nrow(X))
)
numeric_cumulative <- div_partition_cum(numeric_time, q = 1)
stopifnot(
  identical(unique(numeric_cumulative$date), c(1, 2, 3)),
  identical(unique(numeric_cumulative$n_samples), c(2L, 3L, 4L))
)

numeric_cumulative_wide <- as_wide(numeric_cumulative)
stopifnot(
  nrow(numeric_cumulative_wide) == 3L,
  identical(
    tail(names(numeric_cumulative_wide), 3L),
    c("alpha_hill_q1", "beta_hill_q1", "gamma_hill_q1")
  )
)
