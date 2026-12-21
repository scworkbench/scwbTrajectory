# The selected session axis is authoritative. A sparse lineage omits cells
# without time, whereas a scored path supplies a value for every target.
.trajectory_order_values <- function(x, key, cells) {
  .trajectory_kind(x, "cell_vector_family")
  take <- which(x$key == key)
  .trajectory_assert(length(take) > 0L, paste0("Unknown trajectory key '", key, "'."))
  ids <- x$cell_id[take]
  values <- x$value[take]
  .trajectory_assert(!anyNA(ids) && all(nzchar(ids)) && !anyDuplicated(ids) &&
    is.numeric(values) && !any(is.nan(values) | is.infinite(values)),
    "Expected unique cells with finite values or NA.")
  unname(values[match(cells, ids)])
}

.trajectory_order_rows <- function(cells, time, weight) {
  .trajectory_assert(length(cells) > 0L && length(time) == length(cells) &&
    length(weight) == length(cells) && !anyDuplicated(cells) &&
    !anyNA(cells) && all(nzchar(cells)), "Invalid trajectory cell axis.")
  .trajectory_assert(all(is.na(weight) | (is.finite(weight) & weight >= 0 & weight <= 1)),
    "Lineage weights must be in [0,1] or missing.")
  assigned <- is.finite(time) & is.finite(weight) & weight > 0
  idx <- which(assigned)
  .trajectory_assert(length(idx) > 0L, "No selected cells have finite time and positive weight.")
  idx <- idx[order(time[idx], enc2utf8(cells[idx]), method = "radix")]
  n <- length(idx)
  runs <- rle(time[idx])$lengths
  rank <- ties <- rep(NA_integer_, length(cells))
  rank[idx] <- seq_len(n)
  ties[idx] <- rep(runs, runs)
  relative <- (rank - 1L) / max(1L, n - 1L)
  time[!assigned] <- NA_real_
  rows <- data.frame(cell_id = cells, status = ifelse(assigned, "assigned", "unassigned"),
    pseudotime = time, weight = weight, rank = rank, rank0 = rank - 1L,
    relative_rank = relative, tie_size = ties, stringsAsFactors = FALSE)
  summary <- data.frame(n_cells = length(cells), n_assigned = n,
    n_unassigned = length(cells) - n, n_tied_cells = sum(runs[runs > 1L]),
    n_tie_groups = sum(runs > 1L), min_time = time[idx[1L]], max_time = time[idx[n]],
    n_at_min = runs[1L], n_at_max = runs[length(runs)])
  list(rows = rows, summary = summary)
}

.run_trajectory_order <- function(readers, writers, params, context) {
  cells <- as.character(readers$session_cells()$cell_id)
  x <- readers$pseudotime()
  .trajectory_assert(!identical(x$meta$family_kind, "trajectory_membership_weight"),
    "Supply a time or progress family as pseudotime.")
  time <- .trajectory_order_values(x, params$key, cells)
  weighted <- is.function(readers[["weights"]])
  if (weighted) {
    w <- readers$weights()
    .trajectory_assert(!identical(w$meta$family_kind, "trajectory_pseudotime"),
      "Supply a membership weight family as weights.")
    if (!is.null(x$meta$trajectory_fit_id) || !is.null(w$meta$trajectory_fit_id))
      .trajectory_assert(identical(x$meta$trajectory_fit_id, w$meta$trajectory_fit_id),
        "Pseudotime and weights come from different fits.")
    weight <- .trajectory_order_values(w, params$key, cells)
    .trajectory_assert(!any(is.finite(time) & is.na(weight)),
      "A cell with finite pseudotime has no matching weight.")
  } else {
    .trajectory_assert(!identical(x$meta$engine, "slingshot"),
      "Supply the matching Slingshot lineage weights.")
    weight <- rep(1, length(cells))
  }
  z <- .trajectory_order_rows(cells, time, weight)
  meta <- list(key = params$key, weighted = weighted, ties = "ascending_bytewise_cell_id")
  write <- writers$write_terminal_primitive
  write("order", scworkbench::wb_prim_obs_table(z$rows, "trajectory_order", "cell", meta))
  write("summary", scworkbench::wb_prim_obs_table(z$summary, "trajectory_order_summary", "generic", meta))
  for (field in c("pseudotime", "relative_rank", "membership")) {
    categorical <- field == "membership"
    v <- if (categorical) z$rows$status else z$rows[[field]]
    write(field, scworkbench::wb_prim_cell_vector(stats::setNames(v, cells),
      value_type = if (categorical) "categorical" else "continuous", meta = meta))
  }
  invisible(list(status = "ok"))
}
