# A ranking is a reference. Its fitting cohort need not equal the matrix or
# pseudotime cohort, and a normalized target may have another matrix ID.
.trajectory_ranked_features <- function(selection, matrix_features) {
  .trajectory_kind(selection, "feature_table")
  .trajectory_cp_assert(identical(selection$table_type, "feature_selection_table"),
    "selection must have table_type feature_selection_table.")
  x <- selection$table
  .trajectory_cp_assert(is.data.frame(x) && !anyDuplicated(names(x)) &&
    all(c("feature_id", "rank", "selected") %in% names(x)),
    "selection requires feature_id, rank and selected columns.")
  .trajectory_cp_assert(is.character(x$feature_id) && !anyNA(x$feature_id) &&
    all(nzchar(trimws(x$feature_id))) && !anyDuplicated(x$feature_id),
    "selection requires unique, nonempty feature IDs.")
  .trajectory_cp_assert(is.numeric(x$rank) && !anyNA(x$rank) &&
    identical(sort(as.numeric(x$rank)), as.numeric(seq_len(nrow(x)))),
    "selection ranks must be a permutation of 1 through the row count.")
  .trajectory_cp_assert(is.logical(x$selected) && !anyNA(x$selected) &&
    any(x$selected), "selection requires complete logical flags and at least one selected row.")
  rows <- which(x$selected)
  ids <- x$feature_id[rows[order(x$rank[rows])]]
  absent <- setdiff(ids, matrix_features)
  .trajectory_cp_assert(!length(absent), paste0(
    "selected features absent from matrix: ", paste(utils::head(absent, 5L), collapse = ", ")))
  ids
}

.trajectory_cp_select <- function(readers, params, all_features) {
  typed <- is.function(readers[["selection"]])
  .trajectory_cp_assert(!typed || (is.null(params$features) && is.null(params$feature_set)),
    "selection cannot be combined with features or feature_set.")
  if (!typed) return(.trajectory_feature_sets(readers, params, all_features,
    required = TRUE, prefix = .trajectory_cp_prefix))
  # Consume the declared registry read as on the legacy route.
  readers$feature_sets()
  .trajectory_ranked_features(readers$selection(), all_features)
}

.trajectory_family_member <- function(family, key) {
  .trajectory_kind(family, "cell_vector_family")
  .trajectory_assert(identical(family$value_type, "continuous"),
    "family must contain continuous values.")
  .trajectory_assert(is.character(key) && length(key) == 1L &&
    !is.na(key) && nzchar(trimws(key)), "Supply exactly one nonempty family key.")
  rows <- which(family$key == key)
  .trajectory_assert(length(rows) > 0L, paste0("Unknown family key '", key, "'."))
  cells <- as.character(family$cell_id[rows])
  .trajectory_assert(!anyNA(cells) && all(nzchar(cells)) && !anyDuplicated(cells),
    "Family member must contain one value per unique cell ID.")
  values <- family$value[rows]
  .trajectory_assert(is.numeric(values) && !any(is.infinite(values)) && !any(is.nan(values)),
    "Expected continuous family values with finite numbers or NA.")
  out <- scworkbench::wb_prim_cell_vector(stats::setNames(values, cells),
    value_type = "continuous", meta = list(family_key = key))
  .trajectory_assert(identical(as.numeric(out$value), as.numeric(values)),
    "Continuous vector precision was lost. Install core with round-trip cell-vector support.")
  out
}

.run_cell_vector_family_member <- function(readers, writers, params, context) {
  writers$write_terminal_primitive("vector",
    .trajectory_family_member(readers$family(), params$key))
  invisible(list(status = "ok"))
}
