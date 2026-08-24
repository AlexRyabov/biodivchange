library(biodivchange)

X <- matrix(
  c(1, 1, 0,
    1, 0, 1,
    0, 0, 5),
  nrow = 3,
  byrow = TRUE,
  dimnames = list(c("A", "B", "C"), paste0("sp", 1:3))
)
metadata <- data.frame(
  area = c("north", "north", "south"),
  station = c("one", "one", "two")
)
dat <- data_prepare(X, metadata = metadata)

default_change <- div_change(dat)
stopifnot(
  nrow(default_change) == choose(nrow(X), 2) * 3L,
  identical(unique(default_change$index), "dissim_Uq"),
  identical(unique(default_change$q), c(0, 1, 2))
)

change <- suppressWarnings(
  div_change(dat, index = c("SERr", "SERa", "Uq"), q = c(0, 1, 2))
)
stopifnot(
  identical(names(change),
            c("group", "sample_id1", "sample_id2", "index", "q", "value")),
  nrow(change) == choose(nrow(X), 2) * 5L,
  identical(unique(change$group), "all"),
  identical(unique(change$sample_id1), c("A", "B")),
  identical(unique(change$index), c("SERr", "SERa", "dissim_Uq"))
)

ab <- change[change$sample_id1 == "A" & change$sample_id2 == "B", ]
stopifnot(
  all.equal(ab$value[ab$index == "SERr"], 2 / 3, tolerance = 1e-12),
  all.equal(ab$value[ab$index == "SERa"], 2 / 3, tolerance = 1e-12),
  all.equal(ab$value[ab$index == "dissim_Uq" & ab$q == 0],
            2 / 3, tolerance = 1e-12),
  all.equal(ab$value[ab$index == "dissim_Uq" & ab$q == 1],
            0.5, tolerance = 1e-12),
  all.equal(ab$value[ab$index == "dissim_Uq" & ab$q == 2],
            1 / 3, tolerance = 1e-12)
)

manual_pair_beta <- function(p1, p2, order) {
  if (order == 0) {
    gamma <- sum((p1 + p2) > 0)
    alpha <- (sum(p1 > 0) + sum(p2 > 0)) / 2
    return(gamma / alpha)
  }
  if (order == 1) {
    entropy <- function(p) {
      positive <- p > 0
      -sum(p[positive] * log(p[positive]))
    }
    gamma <- exp(entropy((p1 + p2) / 2))
    alpha <- exp((entropy(p1) + entropy(p2)) / 2)
    return(gamma / alpha)
  }
  gamma <- sum(((p1 + p2) / 2)^order)^(1 / (1 - order))
  alpha <- ((sum(p1^order) + sum(p2^order)) * 0.5^order)^
    (1 / (1 - order)) / 2
  gamma / alpha
}

uq_formula <- div_change(dat, index = "Uq", q = c(0, 0.5, 1, 2))
uq_ab <- uq_formula[
  uq_formula$sample_id1 == "A" & uq_formula$sample_id2 == "B",
]
p1 <- dat$relative["A", ]
p2 <- dat$relative["B", ]
expected_uq <- vapply(uq_ab$q, function(order) {
  beta <- manual_pair_beta(p1, p2, order)
  if (order == 1) {
    return(log(beta) / log(2))
  }
  (beta^(order - 1) - 1) / (2^(order - 1) - 1)
}, numeric(1))
stopifnot(all.equal(uq_ab$value, expected_uq, tolerance = 1e-12))

sim <- suppressWarnings(
  div_change(dat, index = c("SERr", "SERa", "Uq"),
             q = c(0, 1, 2), measure = "similarity")
)
sim_ab <- sim[sim$sample_id1 == "A" & sim$sample_id2 == "B", ]
stopifnot(
  identical(unique(sim$index), c("sim_SERr", "sim_SERa", "sim_Uq")),
  all.equal(sim_ab$value[sim_ab$index == "sim_SERr"],
            1 / 3, tolerance = 1e-12),
  all.equal(sim_ab$value[sim_ab$index == "sim_SERa"],
            1 / 3, tolerance = 1e-12),
  all.equal(sim_ab$value[sim_ab$index == "sim_Uq" & sim_ab$q == 2],
            2 / 3, tolerance = 1e-12)
)

aliases <- div_change(dat, index = c("U0", "U2"), measure = "similarity")
stopifnot(
  identical(unique(aliases$index), c("sim_U0", "sim_U2")),
  identical(sort(unique(aliases$q)), c(0, 2))
)

all_pairs <- div_change(dat, index = "U1", combinations = "i,j")
stopifnot(
  nrow(all_pairs) == nrow(X)^2,
  all(all_pairs$value[all_pairs$sample_id1 == all_pairs$sample_id2] < 1e-12)
)

components <- suppressWarnings(
  div_change(dat, index = c("SERr", "U0"), q = 0, incl_species_part = TRUE)
)
stopifnot(
  identical(
    names(components),
    c("group", "sample_id1", "sample_id2", "index", "q", "value",
      "S_total", "S_common", "S_nonshared", "S_ext", "S_imm")
  ),
  all.equal(
    components$S_total[components$sample_id1 == "A" &
                         components$sample_id2 == "B" &
                         components$index == "SERr"],
    3,
    tolerance = 1e-12
  ),
  is.na(components$S_total[components$index == "dissim_U0"][1])
)

fixed_q_warning <- FALSE
fixed_q <- withCallingHandlers(
  div_change(dat, index = "SERr", q = 1),
  warning = function(w) {
    fixed_q_warning <<- TRUE
    invokeRestart("muffleWarning")
  }
)
bad_index_error <- try(div_change(dat, index = "bad"), silent = TRUE)
stopifnot(
  fixed_q_warning,
  identical(unique(fixed_q$index), "SERr"),
  identical(unique(fixed_q$q), 0),
  inherits(bad_index_error, "try-error")
)

wide <- as_wide(change)
stopifnot(
  identical(names(wide)[1:3], c("group", "sample_id1", "sample_id2")),
  "SERr_q0" %in% names(wide),
  "SERa_q2" %in% names(wide),
  "dissim_Uq_q1" %in% names(wide)
)

grouped <- div_change(dat, index = "SERr", group_by = "area")
stopifnot(
  identical(names(grouped),
            c("group", "sample_id1", "sample_id2", "index", "q", "value")),
  nrow(grouped) == 1L,
  identical(grouped$group, "north"),
  identical(grouped$sample_id1, "A"),
  identical(grouped$sample_id2, "B")
)

external_group <- div_change(dat, index = "SERr",
                             group_by = c("G1", "G1", "G2"))
multi_group <- div_change(dat, index = "SERr",
                          group_by = c("area", "station"))
stopifnot(
  isTRUE(all.equal(external_group$value, grouped$value, tolerance = 1e-12)),
  identical(multi_group$group, "north.one"),
  isTRUE(all.equal(multi_group$value, grouped$value, tolerance = 1e-12))
)

unknown_group_error <- try(div_change(dat, group_by = "missing"), silent = TRUE)
short_group_error <- try(div_change(dat, group_by = c("A", "B")), silent = TRUE)
frame_group_error <- try(div_change(dat, group_by = metadata["area"]), silent = TRUE)
stopifnot(
  inherits(unknown_group_error, "try-error"),
  inherits(short_group_error, "try-error"),
  inherits(frame_group_error, "try-error")
)

metadata$date <- as.Date(c("2001-01-01", "2001-01-03", "2001-01-10"))
timed <- data_prepare(X, metadata = metadata)
default_change_time <- div_change_time(timed, time = "date")
stopifnot(
  nrow(default_change_time) == choose(nrow(X), 2) * 3L,
  identical(unique(default_change_time$index), "dissim_Uq"),
  identical(unique(default_change_time$q), c(0, 1, 2))
)

change_time <- div_change_time(timed, time = "date", index = "U0")
stopifnot(
  identical(
    names(change_time),
    c("group", "sample_id1", "sample_id2", "time1", "time2", "interval",
      "index", "q", "value")
  ),
  inherits(change_time$time1, "Date"),
  inherits(change_time$time2, "Date"),
  all.equal(change_time$interval, c(2, 9, 7), tolerance = 1e-12),
  identical(unique(change_time$index), "dissim_U0")
)

timed_group <- div_change_time(
  timed,
  time = c(10, 13, 30),
  index = "SERr",
  group_by = "area"
)
stopifnot(
  nrow(timed_group) == 1L,
  identical(timed_group$sample_id1, "A"),
  identical(timed_group$sample_id2, "B"),
  all.equal(timed_group$time1, 10, tolerance = 1e-12),
  all.equal(timed_group$time2, 13, tolerance = 1e-12),
  all.equal(timed_group$interval, 3, tolerance = 1e-12)
)

time_warning <- FALSE
fixed_time <- withCallingHandlers(
  div_change_time(timed, time = "date", index = "SERr"),
  warning = function(w) {
    time_warning <<- TRUE
    invokeRestart("muffleWarning")
  }
)
missing_time_error <- try(div_change_time(timed, index = "SERr"), silent = TRUE)
unknown_time_error <- try(
  div_change_time(timed, time = "missing", index = "SERr"),
  silent = TRUE
)
bad_time_error <- try(
  div_change_time(timed, time = c("a", "b", "c"), index = "SERr"),
  silent = TRUE
)
stopifnot(
  !time_warning,
  nrow(fixed_time) == choose(nrow(X), 2),
  inherits(missing_time_error, "try-error"),
  inherits(unknown_time_error, "try-error"),
  inherits(bad_time_error, "try-error")
)

metadata$x <- c(0, 3, 6)
metadata$y <- c(0, 4, 8)
spatial <- data_prepare(X, metadata = metadata)
default_change_space <- div_change_space(
  spatial,
  x_or_long = "x",
  y_or_lat = "y",
  coord_system = "planar"
)
stopifnot(
  nrow(default_change_space) == choose(nrow(X), 2) * 3L,
  identical(unique(default_change_space$index), "dissim_Uq"),
  identical(unique(default_change_space$q), c(0, 1, 2))
)

space_u0 <- div_change_space(
  spatial,
  x_or_long = "x",
  y_or_lat = "y",
  coord_system = "planar",
  index = "U0"
)
stopifnot(
  identical(
    names(space_u0),
    c("group", "sample_id1", "sample_id2", "x1", "y1", "x2", "y2",
      "distance", "index", "q", "value")
  ),
  all.equal(space_u0$x1, c(0, 0, 3), tolerance = 1e-12),
  all.equal(space_u0$y1, c(0, 0, 4), tolerance = 1e-12),
  all.equal(space_u0$x2, c(3, 6, 6), tolerance = 1e-12),
  all.equal(space_u0$y2, c(4, 8, 8), tolerance = 1e-12),
  all.equal(space_u0$distance, c(5, 10, 5), tolerance = 1e-12)
)

lonlat <- div_change_space(
  spatial,
  x_or_long = c(0, 90, 0),
  y_or_lat = c(0, 0, 90),
  coord_system = "lonlat",
  index = "SERr",
  earth_radius = 1
)
stopifnot(
  all.equal(lonlat$distance, c(pi / 2, pi / 2, pi / 2), tolerance = 1e-12)
)

space_group <- div_change_space(
  spatial,
  x_or_long = "x",
  y_or_lat = "y",
  coord_system = "planar",
  index = "SERr",
  group_by = "area"
)
stopifnot(
  nrow(space_group) == 1L,
  identical(space_group$sample_id1, "A"),
  identical(space_group$sample_id2, "B"),
  all.equal(space_group$distance, 5, tolerance = 1e-12)
)

missing_coord_system_error <- try(
  div_change_space(spatial, "x", "y", index = "SERr"),
  silent = TRUE
)
unknown_x_error <- try(
  div_change_space(spatial, "missing", "y", "planar", index = "SERr"),
  silent = TRUE
)
bad_lat_error <- try(
  div_change_space(
    spatial,
    x_or_long = c(0, 1, 2),
    y_or_lat = c(0, 91, 2),
    coord_system = "lonlat",
    index = "SERr"
  ),
  silent = TRUE
)
stopifnot(
  inherits(missing_coord_system_error, "try-error"),
  inherits(unknown_x_error, "try-error"),
  inherits(bad_lat_error, "try-error")
)
