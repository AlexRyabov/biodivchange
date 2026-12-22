library(biodivchange)

X <- matrix(
  c(1, 1, 0, 0,
    4, 0, 0, 0,
    0, 1, 2, 0,
    1, 0, 0, 3),
  nrow = 4,
  byrow = TRUE,
  dimnames = list(c("s1", "s2", "s3", "s4"), paste0("sp", 1:4))
)
metadata <- data.frame(
  area = c("A", "A", "B", "B"),
  year = c(2001, 2002, 2001, NA),
  stringsAsFactors = FALSE
)
prepared <- data_prepare(X, metadata = metadata, weighting = "abundance")

# Filter on a metadata expression; empty taxa dropped by default.
area_a <- data_filter(prepared, area == "A")
stopifnot(
  inherits(area_a, "biodiv_data"),
  identical(area_a$sample_id, c("s1", "s2")),
  identical(rownames(area_a$abundance), c("s1", "s2")),
  identical(rownames(area_a$relative), c("s1", "s2")),
  identical(names(area_a$weights), c("s1", "s2")),
  identical(rownames(area_a$metadata), c("s1", "s2")),
  identical(area_a$metadata$area, c("A", "A")),
  identical(colnames(area_a$abundance), c("sp1", "sp2")),
  identical(area_a$weighting, "abundance"),
  all.equal(unname(area_a$weights), c(2, 4))
)

# Keep empty taxa when requested.
area_a_all <- data_filter(prepared, area == "A", drop_empty_taxa = FALSE)
stopifnot(
  identical(colnames(area_a_all$abundance), paste0("sp", 1:4)),
  all(colSums(area_a_all$abundance[, c("sp3", "sp4")]) == 0)
)

# Result equals data_prepare() on the manually filtered data.
expected <- data_prepare(
  X[c("s1", "s2"), c("sp1", "sp2")],
  metadata = metadata[1:2, ],
  weighting = "abundance"
)
stopifnot(
  identical(area_a$abundance, expected$abundance),
  identical(area_a$relative, expected$relative),
  identical(area_a$weights, expected$weights),
  identical(area_a$metadata$year, expected$metadata$year)
)

# Sample order is preserved and NA conditions drop the sample.
late <- data_filter(prepared, year >= 2001 & area == "B")
stopifnot(identical(late$sample_id, "s3"))
order_kept <- data_filter(prepared, c(FALSE, TRUE, TRUE, TRUE))
stopifnot(
  identical(order_kept$sample_id, c("s2", "s3", "s4")),
  identical(rownames(order_kept$metadata), order_kept$sample_id)
)

# External variables are found in the calling environment.
keep_area <- "B"
area_b <- data_filter(prepared, area == keep_area)
stopifnot(identical(area_b$sample_id, c("s3", "s4")))

# Filtered objects work with diversity functions.
alpha <- div_alpha(area_a, q = 0)
stopifnot(all.equal(alpha$value, c(2, 1)))

# Data without metadata can be filtered with a logical vector.
plain <- data_prepare(X)
plain_filtered <- data_filter(plain, rowSums(X) > 2)
stopifnot(
  identical(plain_filtered$sample_id, c("s2", "s3", "s4")),
  ncol(plain_filtered$metadata) == 0L,
  nrow(plain_filtered$metadata) == 3L
)

# Errors.
missing_error <- try(data_filter(prepared), silent = TRUE)
none_error <- try(data_filter(prepared, area == "C"), silent = TRUE)
length_error <- try(data_filter(prepared, c(TRUE, FALSE)), silent = TRUE)
type_error <- try(data_filter(prepared, "A"), silent = TRUE)
column_error <- try(data_filter(prepared, depth > 5), silent = TRUE)
drop_error <- try(data_filter(prepared, area == "A", drop_empty_taxa = NA),
                  silent = TRUE)
data_error <- try(data_filter(X, area == "A"), silent = TRUE)
stopifnot(
  inherits(missing_error, "try-error"),
  inherits(none_error, "try-error"),
  inherits(length_error, "try-error"),
  inherits(type_error, "try-error"),
  inherits(column_error, "try-error"),
  inherits(drop_error, "try-error"),
  inherits(data_error, "try-error")
)

# Several values: %in% works, == and != with several values are rejected
# instead of being silently recycled.
X6 <- matrix(
  1, nrow = 6, ncol = 2,
  dimnames = list(paste0("s", 1:6), c("sp1", "sp2"))
)
prepared6 <- data_prepare(
  X6,
  metadata = data.frame(
    area = c("A", "B", "C", "D", "A", "B"),
    zone = c("A", "A", "C", "C", "B", "B"),
    year = c(2001, 2002, 2001, 2002, 2001, 2002)
  )
)
areas <- c("A", "B", "C")
stopifnot(
  identical(data_filter(prepared6, area %in% c("A", "B", "C"))$sample_id,
            c("s1", "s2", "s3", "s5", "s6")),
  identical(data_filter(prepared6, area %in% areas)$sample_id,
            c("s1", "s2", "s3", "s5", "s6")),
  identical(data_filter(prepared6, area == zone)$sample_id,
            c("s1", "s3", "s6")),
  identical(data_filter(prepared6, area != "A" & year == 2001)$sample_id,
            "s3")
)
in_function <- function(d) {
  sites <- c("A", "C")
  data_filter(d, area %in% sites)
}
stopifnot(identical(in_function(prepared6)$sample_id, c("s1", "s3", "s5")))

recycle_literal <- try(data_filter(prepared6, area == c("A", "B", "C")),
                       silent = TRUE)
recycle_object <- try(data_filter(prepared6, area == areas), silent = TRUE)
recycle_negated <- try(data_filter(prepared6, area != c("A", "B")),
                       silent = TRUE)
recycle_nested <- try(
  data_filter(prepared6, year == 2001 & (area == areas | zone == "B")),
  silent = TRUE
)
recycle_reversed <- try(data_filter(prepared6, c("A", "B", "C") == area),
                        silent = TRUE)
stopifnot(
  inherits(recycle_literal, "try-error"),
  inherits(recycle_object, "try-error"),
  inherits(recycle_negated, "try-error"),
  inherits(recycle_nested, "try-error"),
  inherits(recycle_reversed, "try-error"),
  grepl("%in%", recycle_literal, fixed = TRUE)
)
