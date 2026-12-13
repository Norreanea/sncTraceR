target_sets <- function(cache) {
  if (inherits(cache, "snc_target_cache")) return(cache$targets)
  if (is.list(cache)) return(cache)
  stop("target_cache must be an snc_target_cache object or a named list of target tables.")
}

target_key_metadata <- function(cache, key) {
  if (inherits(cache, "snc_target_cache")) {
    hit <- cache$key_table[cache$key_table$key == key, , drop = FALSE]
    if (nrow(hit)) return(hit[1, , drop = FALSE])
  }
  bits <- strsplit(key, "__", fixed = TRUE)[[1L]]
  model <- if (length(bits) > 1L) bits[length(bits)] else "custom"
  sid <- if (length(bits) > 1L) paste(bits[-length(bits)], collapse = "__") else key
  data.frame(key = key, sRNA = sid, model = model,
             stringsAsFactors = FALSE)
}

#' Run flexible population-by-group activity summaries.
#' @param expr_mat Gene-by-cell/sample expression matrix.
#' @param metadata Metadata with row names matching expression columns.
#' @param target_cache Target cache or named target-set list.
#' @param population_col Population metadata column.
#' @param group_col Contrast metadata column.
#' @param group1 Group of interest.
#' @param group0 Reference group.
#' @param time_col Optional time-point column.
#' @param timepoints Optional time-point filter.
#' @param sample_col Optional biological replicate/library column.
#' @param min_cells Minimum cells per group and stratum.
#' @param n_bins Expression-matching bins.
#' @param ctrl_per_target Matched controls per target.
#' @param min_targets Minimum target-set size.
#' @param direction Repression or activation scoring direction.
#' @param nperm Permutations per result row.
#' @param seed Reproducibility seed.
#' @param expected_activity_sign Optional named expected-sign vector by sRNA.
#' @return A data frame of activity effects and optional permutation p-values.
#' @export
run_activity_analysis <- function(expr_mat, metadata, target_cache,
                                  population_col, group_col, group1, group0,
                                  time_col = NULL, timepoints = NULL,
                                  sample_col = NULL, min_cells = 20L,
                                  n_bins = 24L, ctrl_per_target = 20L,
                                  min_targets = 15L, direction = "repression",
                                  nperm = 0L, seed = 1L,
                                  expected_activity_sign = NULL) {
  if (is.null(colnames(expr_mat)) || anyDuplicated(colnames(expr_mat))) {
    stop("Expression columns must have unique cell or sample identifiers.")
  }
  if (identical(as.character(group1), as.character(group0))) stop("Select two distinct groups.")
  if (!is.data.frame(metadata)) stop("metadata must be a data.frame.")
  if (is.null(rownames(metadata))) stop("metadata row names must identify cells/samples.")
  if (!all(colnames(expr_mat) %in% rownames(metadata))) stop("metadata is missing expression columns.")
  metadata <- metadata[colnames(expr_mat), , drop = FALSE]
  required <- c(population_col, group_col)
  if (!all(required %in% names(metadata))) stop("Missing metadata column(s): ", paste(setdiff(required, names(metadata)), collapse = ", "))
  if (!is.null(time_col) && !time_col %in% names(metadata)) stop("Missing time column: ", time_col)
  if (!is.null(sample_col) && !sample_col %in% names(metadata)) stop("Missing sample column: ", sample_col)

  keep <- !is.na(metadata[[population_col]]) & metadata[[group_col]] %in% c(group1, group0)
  if (!is.null(time_col)) {
    keep <- keep & !is.na(metadata[[time_col]])
    if (!is.null(timepoints)) keep <- keep & metadata[[time_col]] %in% timepoints
  }
  if (!any(keep)) stop("No cells remain after group/time filtering.")
  selected <- metadata[keep, , drop = FALSE]
  expr <- expr_mat[, rownames(selected), drop = FALSE]
  md <- data.frame(
    population = as.character(selected[[population_col]]),
    group = as.character(selected[[group_col]]),
    timepoint = if (is.null(time_col)) "all" else as.character(selected[[time_col]]),
    row.names = rownames(selected)
  )
  if (!is.null(sample_col)) {
    md$sample_id <- as.character(selected[[sample_col]])
    if (anyNA(md$sample_id) || any(!nzchar(trimws(md$sample_id)))) {
      stop("Missing biological sample identifiers in the selected metadata.")
    }
  }
  md$stratum <- as.integer(interaction(md$population, md$timepoint, drop = TRUE))
  sets <- target_sets(target_cache)
  if (!length(sets) || is.null(names(sets)) || any(!nzchar(names(sets))) || anyDuplicated(names(sets))) {
    stop("target_cache must contain uniquely named target sets.")
  }

  out <- list(); out_i <- 0L
  for (set_index in seq_along(sets)) {
    key <- names(sets)[[set_index]]
    meta_key <- target_key_metadata(target_cache, key)
    activity <- score_srna_activity(expr, sets[[key]], ctrl_per_target, min_targets,
                                    n_bins, seed = seed + set_index - 1L, direction = direction)
    md$activity <- as.numeric(activity[rownames(md)])
    for (stratum in unique(md$stratum)) {
      cell_rows <- md[md$stratum == stratum & is.finite(md$activity), , drop = FALSE]
      if (!nrow(cell_rows)) next
      n_cell_group1 <- sum(cell_rows$group == as.character(group1))
      n_cell_group0 <- sum(cell_rows$group == as.character(group0))
      if (n_cell_group1 < min_cells || n_cell_group0 < min_cells) next

      analysis_rows <- cell_rows
      analysis_unit <- "cell"
      if (!is.null(sample_col)) {
        # Use sample means for inference when replicate/library identifiers are supplied.
        sample_ids <- cell_rows$sample_id
        analysis_rows <- aggregate(
          activity ~ stratum + group + sample_id,
          data = data.frame(stratum = cell_rows$stratum, group = cell_rows$group,
                            sample_id = sample_ids, activity = cell_rows$activity),
          FUN = mean
        )
        analysis_unit <- "sample_mean"
      }
      g1 <- analysis_rows$activity[analysis_rows$group == group1]
      g0 <- analysis_rows$activity[analysis_rows$group == group0]
      if (!length(g1) || !length(g0)) next
      delta <- mean(g1) - mean(g0)
      pooled <- if (length(g1) > 1L && length(g0) > 1L) {
        sqrt(((length(g1) - 1) * stats::var(g1) + (length(g0) - 1) * stats::var(g0)) /
          max(length(g1) + length(g0) - 2, 1))
      } else NA_real_
      sign <- if (is.null(expected_activity_sign)) NA_real_ else
        as.numeric(expected_activity_sign[as.character(meta_key$sRNA)])
      independent <- is.null(sample_col) ||
        !anyDuplicated(analysis_rows$sample_id)
      perm <- if (nperm > 0L && independent && min(length(g1), length(g0)) >= 2L) {
        perm_test_delta_mean(analysis_rows$activity, analysis_rows$group,
                             group1, group0, nperm = nperm,
                             seed = seed + out_i + nchar(stratum))
      } else list(p = NA_real_, obs = delta, n_group1 = length(g1), n_group0 = length(g0))
      out_i <- out_i + 1L
      out[[length(out) + 1L]] <- data.frame(
        key = key, sRNA = meta_key$sRNA, model = meta_key$model,
        population = unname(cell_rows$population[1]), timepoint = unname(cell_rows$timepoint[1]),
        group1 = as.character(group1), group0 = as.character(group0),
        n_group1 = length(g1), n_group0 = length(g0),
        n_cells_group1 = sum(cell_rows$group == group1),
        n_cells_group0 = sum(cell_rows$group == group0),
        delta_group1_minus_group0 = delta,
        cohen_d = if (is.finite(pooled) && pooled > 0) delta / pooled else NA_real_,
        expected_activity_sign = sign,
        delta_expected = delta * sign,
        ok_dir = is.finite(sign) && delta * sign > 0,
        perm_p = perm$p, analysis_unit = analysis_unit,
        stringsAsFactors = FALSE
      )
    }
  }
  if (!length(out)) stop("No activity results passed min_cells/min_targets filters.")
  result <- do.call(rbind, out)
  result$perm_p_bh <- NA_real_
  for (key in unique(result$key)) {
    idx <- result$key == key & is.finite(result$perm_p)
    result$perm_p_bh[idx] <- stats::p.adjust(result$perm_p[idx], method = "BH")
  }
  result
}
