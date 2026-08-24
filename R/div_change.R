#' Pairwise taxonomic compositional change
#'
#' Calculate pairwise taxonomic change between samples from a prepared community
#' matrix. Rows are compared as equally weighted assemblages after the
#' row-wise normalisation performed by [data_prepare()].
#'
#' @param data A `biodiv_data` object returned by [data_prepare()].
#' @param index Character vector of change indices. Supported values are `"Uq"`
#'   for calculating Jaccard-type overlap (similarity) or its complement
#'   (dissimilarity) for a diversity order `q`; aliases `"U0"`, `"U1"`, and
#'   `"U2"` for `"Uq"` at `q = 0`, `q = 1`, and `q = 2`; and `"SERr"` or
#'   `"SERa"` following Hillebrand et al. (2018).
#' @param q Numeric vector of finite diversity orders greater than or equal to
#'   zero. Used only when `"Uq"` is requested. Fixed indices ignore `q`:
#'   `"SERr"` and `"U0"` use order 0, `"U1"` uses order 1, and `"SERa"` and
#'   `"U2"` use order 2.
#' @param measure Either `"dissimilarity"` (default) or `"similarity"`.
#' @param combinations Which ordered row pairs to return: `"i<j"` for unique
#'   unordered pairs, `"i!=j"` for both directions without the diagonal, or
#'   `"i,j"` for all pairs including the diagonal.
#' @param group_by Optional metadata column name, vector of metadata column
#'   names, or external vector with one value per sample. Multiple metadata
#'   columns are combined with `"."`. Existing metadata names take precedence
#'   over interpreting a character vector as external values. When `NULL`, all
#'   samples form one group. Pairs are calculated only within groups.
#' @param incl_species_part Logical. If `TRUE`, include species partitioning
#'   in the result: effective total, common, non-shared, extinct, and immigrant
#'   species columns when indexes are `"SERr"` and `"SERa"`.
#'
#' @return A long-format data frame with columns `group`, `sample_id1`,
#'   `sample_id2`, `index`, `q`, and `value`. `sample_id1` and `sample_id2`
#'   are taken from `data$sample_id`.
#'
#' @references Gotelli, N. J., Chao, A., and Colwell, R. K. (2024).
#'   Measuring and Estimating Species Richness, Taxonomic and Phylogenetic
#'   Diversity, and Related Biotic (Dis)similarity Indices From Sampling Data.
#'   Encyclopedia of Biodiversity, 3rd edition, 5, 314-339.
#'
#'   Hillebrand, H., Blasius, B., Borer, E. T., Chase, J. M., Downing, J. A.,
#'   Eriksson, B. K., Filstrup, C. T., Harpole, W. S., Hodapp, D., Larsen, S.,
#'   Lewandowska, A. M., Seabloom, E. W., Van de Waal, D. B., and Ryabov, A.
#'   B. (2018). Biodiversity change is uncoupled from species richness trends:
#'   Consequences for conservation and monitoring. Journal of Applied Ecology,
#'   55, 169-184.
#'
#' @export
div_change <- function(data, index = "Uq",
                       q = c(0, 1, 2),
                       measure = "dissimilarity",
                       combinations = "i<j",
                       group_by = NULL,
                       incl_species_part = FALSE) {
  q_missing <- missing(q)
  .validate_biodiv_data(data)
  measure <- match.arg(measure, c("dissimilarity", "similarity"))
  combinations <- match.arg(combinations, c("i<j", "i!=j", "i,j"))
  incl_species_part <- .validate_flag(
    incl_species_part, "incl_species_part"
  )

  requested <- .resolve_change_index(index)
  if (requested$needs_q) {
    q <- .validate_q(q)
    if (!q_missing && length(requested$fixed) > 0L) {
      warning(sprintf(
        "`q` is ignored for fixed indices: %s.",
        paste(unique(requested$fixed), collapse = ", ")
      ), call. = FALSE)
    }
  } else {
    if (!q_missing) {
      warning(sprintf(
        "`q` is ignored for fixed indices: %s.",
        paste(unique(requested$fixed), collapse = ", ")
      ), call. = FALSE)
    }
    q <- numeric(0)
  }

  tasks <- .change_index_tasks(requested$canonical, q)
  group <- .resolve_group_by(data, group_by)
  groups <- .group_structure(group, nrow(data$relative))

  group_blocks <- lapply(seq_along(groups$names), function(group_id) {
    rows <- which(groups$id == group_id)
    if (length(rows) < 2L && combinations != "i,j") {
      return(NULL)
    }
    result <- .div_change_group(
      p = data$relative[rows, , drop = FALSE],
      sample_id = data$sample_id[rows],
      tasks = tasks,
      measure = measure,
      combinations = combinations,
      incl_species_part = incl_species_part
    )
    result$group <- groups$output[group_id]
    result
  })
  group_blocks <- group_blocks[!vapply(group_blocks, is.null, logical(1))]
  if (length(group_blocks) == 0L) {
    .stop_bad("No sample pairs are available for the requested groups and combinations.")
  }

  result <- do.call(rbind, group_blocks)
  result$group_order <- match(result$group, groups$output)
  result <- result[
    order(result$group_order, result$.pair_order, result$.index_order),
    ,
    drop = FALSE
  ]
  result$.pair_order <- NULL
  result$.index_order <- NULL
  result$group_order <- NULL
  result <- result[c("group", setdiff(names(result), "group"))]
  rownames(result) <- NULL
  result
}

.div_change_group <- function(p, sample_id, tasks, measure, combinations,
                              incl_species_part) {
  pair_index <- .change_pair_index(length(sample_id), combinations)
  blocks <- list()

  for (task_id in seq_along(tasks)) {
    task <- tasks[[task_id]]
    blocks[[length(blocks) + 1L]] <- switch(
      task$index,
      SERr = .change_serr_block(
        p, sample_id, pair_index, measure, incl_species_part, task_id
      ),
      SERa = .change_sera_block(
        p, sample_id, pair_index, measure, incl_species_part, task_id
      ),
      U0 = .change_u_fixed_block(
        p, sample_id, pair_index, measure, incl_species_part, task_id, 0
      ),
      U1 = .change_u_fixed_block(
        p, sample_id, pair_index, measure, incl_species_part, task_id, 1
      ),
      U2 = .change_u_fixed_block(
        p, sample_id, pair_index, measure, incl_species_part, task_id, 2
      ),
      Uq = .change_uq_block(
        p, sample_id, pair_index, measure, incl_species_part, task_id, task$q
      )
    )
  }

  do.call(rbind, blocks)
}

.resolve_change_index <- function(index) {
  if (!is.character(index) || length(index) == 0L || anyNA(index) ||
      any(index == "")) {
    .stop_bad("`index` must be a non-empty character vector.")
  }

  canonical <- vapply(index, function(value) {
    if (value %in% c("SERr", "SERa", "U0", "U1", "U2", "Uq", "UQ")) {
      return(value)
    }
    .stop_bad(
      "`index` must contain only \"SERr\", \"SERa\", \"Uq\", \"U0\", \"U1\", or \"U2\"."
    )
  }, character(1))

  canonical[canonical == "UQ"] <- "Uq"
  canonical <- unique(canonical)
  fixed <- canonical[canonical %in% c("SERr", "SERa", "U0", "U1", "U2")]

  list(
    canonical = canonical,
    fixed = fixed,
    needs_q = any(canonical == "Uq")
  )
}

.change_index_tasks <- function(index, q) {
  tasks <- list()
  for (value in index) {
    if (value == "Uq") {
      for (q_value in q) {
        tasks[[length(tasks) + 1L]] <- list(index = "Uq", q = q_value)
      }
    } else {
      tasks[[length(tasks) + 1L]] <- list(index = value)
    }
  }
  tasks
}

.change_serr_block <- function(p, sample_id, pair_index, measure,
                               incl_species_part, index_order) {
  richness <- if (incl_species_part) {
    .change_richness_components(p)
  } else {
    .change_richness_core(p)
  }

  values <- richness$similarity[pair_index$matrix_index]
  index_name <- "SERr"
  if (measure == "dissimilarity") {
    values <- 1 - values
  } else {
    index_name <- "sim_SERr"
  }

  if (incl_species_part) {
    return(.change_result_block(
      sample_id,
      pair_index,
      index_name,
      0,
      .bound_unit_interval(values),
      index_order,
      incl_species_part,
      richness$total,
      richness$common,
      richness$extinct,
      richness$immigrant
    ))
  }

  .change_result_block(
    sample_id, pair_index, index_name, 0, .bound_unit_interval(values),
    index_order
  )
}

.change_richness_core <- function(p) {
  presence <- p > 0
  richness <- rowSums(presence)
  common <- presence %*% t(presence)
  total <- outer(richness, richness, "+") - common

  list(
    richness = richness,
    total = total,
    common = common,
    similarity = common / total
  )
}

.change_richness_components <- function(p) {
  core <- .change_richness_core(p)
  richness_1 <- matrix(
    rep(core$richness, nrow(p)), nrow(p), nrow(p), byrow = FALSE
  )
  richness_2 <- matrix(
    rep(core$richness, nrow(p)), nrow(p), nrow(p), byrow = TRUE
  )

  list(
    total = core$total,
    common = core$common,
    extinct = richness_1 - core$common,
    immigrant = richness_2 - core$common,
    similarity = core$similarity
  )
}

.change_sera_block <- function(p, sample_id, pair_index, measure,
                               incl_species_part, index_order) {
  sera <- if (incl_species_part) {
    .change_sera_components(p)
  } else {
    .change_sera_core(p)
  }

  values <- sera$similarity[pair_index$matrix_index]
  index_name <- "SERa"
  if (measure == "dissimilarity") {
    values <- 1 - values
  } else {
    index_name <- "sim_SERa"
  }

  if (incl_species_part) {
    return(.change_result_block(
      sample_id,
      pair_index,
      index_name,
      2,
      .bound_unit_interval(values),
      index_order,
      incl_species_part,
      sera$total,
      sera$common,
      sera$extinct,
      sera$immigrant
    ))
  }

  .change_result_block(
    sample_id, pair_index, index_name, 2, .bound_unit_interval(values),
    index_order
  )
}

.change_simpson_core <- function(p) {
  simpson <- rowSums(p^2)
  list(
    row_1 = matrix(rep(simpson, nrow(p)), nrow(p), nrow(p), byrow = FALSE),
    row_2 = matrix(rep(simpson, nrow(p)), nrow(p), nrow(p), byrow = TRUE),
    overlap = p %*% t(p)
  )
}

.change_sera_core <- function(p) {
  simpson <- .change_simpson_core(p)
  s1 <- 1 / simpson$row_1
  s2 <- 1 / simpson$row_2
  common <- simpson$overlap / (simpson$row_1 * simpson$row_2)
  total <- s1 + s2 - common

  list(
    total = total,
    common = common,
    s1 = s1,
    s2 = s2,
    similarity = common / total
  )
}

.change_sera_components <- function(p) {
  core <- .change_sera_core(p)

  list(
    total = core$total,
    common = core$common,
    extinct = core$s1 - core$common,
    immigrant = core$s2 - core$common,
    similarity = core$similarity
  )
}

.change_u_fixed_block <- function(p, sample_id, pair_index, measure,
                                  incl_species_part, index_order, q) {
  similarity <- .change_u_alias_similarity(p, q)
  values <- similarity[pair_index$matrix_index]
  if (measure == "dissimilarity") {
    values <- 1 - values
    index_name <- paste0("dissim_U", q)
  } else {
    index_name <- paste0("sim_U", q)
  }

  .change_result_block(
    sample_id,
    pair_index,
    index_name,
    q,
    .bound_unit_interval(values),
    index_order,
    incl_species_part
  )
}

.change_uq_block <- function(p, sample_id, pair_index, measure,
                             incl_species_part, index_order, q) {
  similarity <- .change_uq_similarity(p, q)
  values <- similarity[pair_index$matrix_index]
  if (measure == "dissimilarity") {
    values <- 1 - values
    index_name <- "dissim_Uq"
  } else {
    index_name <- "sim_Uq"
  }

  .change_result_block(
    sample_id,
    pair_index,
    index_name,
    q,
    .bound_unit_interval(values),
    index_order,
    incl_species_part
  )
}

.change_u_alias_similarity <- function(p, q) {
  if (q == 0) {
    return(.change_richness_core(p)$similarity)
  }
  if (q == 1) {
    return(.change_uq_similarity(p, q))
  }
  .change_u2_similarity(p)
}

.change_uq_similarity <- function(p, q) {
  beta <- .change_pair_beta(p, q)
  if (q == 1) {
    return(.bound_unit_interval(1 - log(beta) / log(2)))
  }
  non_overlap <- (beta^(q - 1) - 1) / (2^(q - 1) - 1)
  .bound_unit_interval(1 - non_overlap)
}

.change_u2_similarity <- function(p) {
  simpson <- .change_simpson_core(p)
  similarity <- 4 * simpson$overlap /
    (simpson$row_1 + simpson$row_2 + 2 * simpson$overlap)
  .bound_unit_interval(similarity)
}

.change_pair_beta <- function(p, q) {
  n_samples <- nrow(p)

  if (q == 0) {
    richness <- .change_richness_core(p)
    gamma <- richness$total
    alpha <- outer(richness$richness, richness$richness, "+") / 2
    return(gamma / alpha)
  }

  if (q == 1) {
    entropy <- .change_row_entropy(p)
    alpha <- exp(outer(entropy, entropy, "+") / 2)
    gamma_entropy <- matrix(0, n_samples, n_samples)
    for (taxon in seq_len(ncol(p))) {
      mean_p <- outer(p[, taxon], p[, taxon], "+") / 2
      positive <- mean_p > 0
      gamma_entropy[positive] <- gamma_entropy[positive] -
        mean_p[positive] * log(mean_p[positive])
    }
    gamma <- exp(gamma_entropy)
    return(gamma / alpha)
  }

  row_power <- rowSums(p^q)
  alpha_power <- outer(row_power, row_power, "+") * 0.5^q
  alpha <- alpha_power^(1 / (1 - q)) / 2

  gamma_power <- matrix(0, n_samples, n_samples)
  for (taxon in seq_len(ncol(p))) {
    gamma_power <- gamma_power +
      (outer(p[, taxon], p[, taxon], "+") / 2)^q
  }
  gamma <- gamma_power^(1 / (1 - q))
  gamma / alpha
}

.change_row_entropy <- function(p) {
  p_log_p <- matrix(0, nrow = nrow(p), ncol = ncol(p))
  positive <- p > 0
  p_log_p[positive] <- p[positive] * log(p[positive])
  -rowSums(p_log_p)
}

.change_pair_index <- function(n_samples, combinations) {
  sample_index <- seq_len(n_samples)
  i_matrix <- matrix(rep(sample_index, n_samples), n_samples, n_samples,
                     byrow = FALSE)
  j_matrix <- matrix(rep(sample_index, n_samples), n_samples, n_samples,
                     byrow = TRUE)

  if (combinations == "i<j") {
    selected <- upper.tri(i_matrix, diag = FALSE)
  } else if (combinations == "i!=j") {
    selected <- !diag(n_samples)
  } else {
    selected <- matrix(TRUE, n_samples, n_samples)
  }

  list(
    from = i_matrix[selected],
    to = j_matrix[selected],
    matrix_index = selected,
    pair_order = seq_along(i_matrix[selected])
  )
}

.change_result_block <- function(sample_id, pair_index, index, q, value,
                                 index_order, incl_species_part = FALSE,
                                 total = NULL, common = NULL,
                                 extinct = NULL, immigrant = NULL) {
  result <- data.frame(
    sample_id1 = sample_id[pair_index$from],
    sample_id2 = sample_id[pair_index$to],
    index = rep(index, length(value)),
    q = rep(q, length(value)),
    value = value,
    .pair_order = pair_index$pair_order,
    .index_order = rep(index_order, length(value)),
    stringsAsFactors = FALSE,
    check.names = FALSE
  )

  if (incl_species_part) {
    if (is.null(total)) {
      result$S_total <- NA_real_
      result$S_common <- NA_real_
      result$S_nonshared <- NA_real_
      result$S_ext <- NA_real_
      result$S_imm <- NA_real_
    } else {
      result$S_total <- as.numeric(total[pair_index$matrix_index])
      result$S_common <- as.numeric(common[pair_index$matrix_index])
      result$S_nonshared <- result$S_total - result$S_common
      result$S_ext <- as.numeric(extinct[pair_index$matrix_index])
      result$S_imm <- as.numeric(immigrant[pair_index$matrix_index])
    }
  }

  result
}

.validate_flag <- function(x, argument) {
  if (!is.logical(x) || length(x) != 1L || is.na(x)) {
    .stop_bad(sprintf("`%s` must be TRUE or FALSE.", argument))
  }
  x
}

.bound_unit_interval <- function(x) {
  tolerance <- sqrt(.Machine$double.eps)
  x[x < 0 & x > -tolerance] <- 0
  x[x > 1 & x < 1 + tolerance] <- 1
  x
}
