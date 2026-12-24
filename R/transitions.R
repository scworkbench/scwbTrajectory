.transition_axis <- function(order_table) {
  x <- order_table$table
  .trajectory_assert(identical(order_table$table_type, "trajectory_order") &&
    all(c("cell_id", "status", "rank", "rank0", "pseudotime") %in% names(x)) &&
    !anyNA(x$cell_id) && all(nzchar(x$cell_id)) && !anyDuplicated(x$cell_id) &&
    all(x$status %in% c("assigned", "excluded", "unassigned")),
    "Expected trajectory_order with unique cell IDs and known status.")
  x <- x[x$status == "assigned", , drop = FALSE]
  x <- x[order(x$rank), , drop = FALSE]
  .trajectory_assert(nrow(x) > 0L && all(is.finite(x$pseudotime)) &&
    all(x$rank == seq_len(nrow(x))) && all(x$rank0 == x$rank - 1L),
    "Assigned cells require finite pseudotime and consecutive ranks.")
  x
}

.transition_digest <- function(ids, times) {
  digest::digest(list(unname(enc2utf8(as.character(ids))), unname(as.numeric(times))), algo = "sha256")
}

.transition_runs <- function(values, direction, axis, threshold) {
  blocks <- rle(values >= threshold)
  ends <- cumsum(blocks$lengths)
  starts <- (ends - blocks$lengths)[blocks$values]
  ends <- ends[blocks$values]
  peaks <- vapply(seq_along(starts), function(i) {
    slots <- seq.int(starts[i] + 1L, ends[i])
    slots[which.max(values[slots])]
  }, integer(1))
  data.frame(interval_id = if (length(starts)) paste(direction, starts, sep = "_")
    else character(), direction = rep(direction, length(starts)),
    start0 = starts, end0_exclusive = ends, n_cells = rep(nrow(axis), length(starts)),
    first_cell_id = axis$cell_id[starts + 1L], last_cell_id = axis$cell_id[ends],
    first_pseudotime = axis$pseudotime[starts + 1L], last_pseudotime = axis$pseudotime[ends],
    maximum_density = values[peaks], peak_rank0 = peaks - 1L,
    peak_pseudotime = axis$pseudotime[peaks], row.names = NULL)
}

# Core authenticates each completed producer reference. Compare occurrences
# within a sibling group only, never across comparison sides or against order.
.transition_siblings <- function(context, ports, producer) {
  occurrences <- lapply(ports, function(port)
    context$inputs[[port]]$reference$producer_occurrence)
  first <- occurrences[[1L]]
  .trajectory_assert(isTRUE(nzchar(first$source_run_id, keepNA = TRUE)) &&
    all(vapply(occurrences, identical, logical(1), first)),
    paste0("Supply ", paste(ports, collapse = ", "), " from the same ",
      producer, " run. Reopen the sibling outputs together."))
}

.run_trajectory_density_intervals <- function(readers, writers, params, context) {
  axis <- .transition_axis(readers$order())
  n <- nrow(axis)
  cp <- readers$feature_single_changepoints()
  family <- readers$trend_density()
  # Core exposes retained family ancestry. Staged families have no artifact
  # yet, so use deterministic scan evidence that also survives replay.
  ref <- context$inputs$feature_single_changepoints$reference
  source <- if (is.function(readers$density_ancestry)) readers$density_ancestry()
  same <- if (!is.null(source)) {
    identical(ref$status, "verified") &&
      identical(source$source_snapshot_id, ref$producer_occurrence$source_snapshot_id) &&
      identical(source$source_run_id, ref$producer_occurrence$source_run_id)
  } else {
    identical(ref$status, "verified_staged") && !is.null(cp$meta$scan_digest) &&
      identical(cp$meta$scan_digest, family$meta$scan_digest)
  }
  .trajectory_assert(same, paste0("Supply trend_density and feature_single_changepoints ",
    "from the same trajectory_single_changepoint_regions run. Reopen the sibling outputs together."))
  threshold <- params$threshold
  scale <- cp$meta$density_scale
  signature <- .transition_digest(axis$cell_id, axis$pseudotime)
  .trajectory_assert(length(threshold) == 1L && is.finite(threshold) &&
    length(scale) == 1L && is.finite(scale) && scale > 0 &&
    (family$meta$density_scale %||% scale) == scale,
    "Supply a finite threshold in stored density units and matching positive scales.")
  .trajectory_assert(identical(cp$table_type, "trajectory_single_changepoints") &&
    cp$meta$n_cells == n && identical(cp$meta$matrix_id, family$meta$matrix_id) &&
    identical(family$meta$axis_digest %||% signature, signature) &&
    identical(cp$meta$axis_digest %||% signature, signature),
    "Changepoints, density and order must use the same fitted axis.")
  f <- cp$table
  .trajectory_assert(all(c("feature_id", "analysed", "reason", "direction",
    "boundary_rank", "boundary_before_cell_id", "boundary_after_cell_id",
    "change_point_pseudotime") %in% names(f)) && is.logical(f$analysed),
    "Expected complete changepoint feature columns.")
  ok <- f$analysed
  .trajectory_assert(!anyNA(ok) && all(f$direction[ok] %in% c("up", "down")) &&
    all(is.na(f$boundary_rank[!ok])), "Invalid changepoint status or direction.")
  b <- f$boundary_rank[ok]
  .trajectory_assert(all(is.finite(b) & b == floor(b) & b > 0 & b < n) &&
    all(f$boundary_before_cell_id[ok] == axis$cell_id[b]) &&
    all(f$boundary_after_cell_id[ok] == axis$cell_id[b + 1L]) &&
    all(f$change_point_pseudotime[ok] == axis$pseudotime[b + 1L]),
    "Changepoint boundary cells or times disagree with order.")
  f$interval_id <- rep(NA_character_, nrow(f))
  f$boundary_density <- rep(NA_real_, nrow(f))
  runs <- list()
  for (d in c("up", "down")) {
    rows <- which(family$key == d)
    cells <- family$cell_id[rows]
    density <- family$value[rows]
    .trajectory_assert(identical(family$value_type, "continuous") &&
      !anyDuplicated(cells) && !any(is.infinite(density) | is.nan(density)) &&
      setequal(cells[is.finite(density)], axis$cell_id),
      "Finite directional density cells must match assigned cells.")
    values <- as.numeric(density[match(axis$cell_id, cells)])
    runs[[d]] <- .transition_runs(values, d, axis, threshold)
    rows <- which(ok & f$direction == d)
    slots <- f$boundary_rank[rows] + 1L
    f$boundary_density[rows] <- values[slots]
    labels <- rep(NA_character_, n)
    labels[values >= threshold] <- rep(runs[[d]]$interval_id,
      runs[[d]]$end0_exclusive - runs[[d]]$start0)
    f$interval_id[rows] <- labels[slots]
  }
  intervals <- do.call(rbind, unname(runs))
  f$qualified <- !is.na(f$interval_id)
  f$qualification_reason <- ifelse(!ok, "not_analysed",
    ifelse(f$qualified, "qualified", "below_threshold"))
  membership <- f[f$qualified, c("interval_id", "feature_id", "direction",
    "boundary_rank", "boundary_density"), drop = FALSE]
  intervals$member_count <- tabulate(match(membership$interval_id, intervals$interval_id),
    nbins = nrow(intervals))
  summary <- data.frame(n_cells = n, threshold = threshold, density_scale = scale,
    n_intervals = nrow(intervals), n_selected = nrow(f), n_analysed = sum(ok),
    n_qualified = nrow(membership))
  meta <- list(axis_digest = signature, threshold = threshold, density_scale = scale,
    result_digest = digest::digest(list(intervals, f), algo = "sha256"),
    matrix_id = cp$meta$matrix_id, n_cells = n)
  writers$write_terminal_primitive("features", scworkbench::wb_prim_feature_table(
    f, "trajectory_density_features", meta = meta))
  writers$write_terminal_primitive("intervals", scworkbench::wb_prim_obs_table(
    intervals, "trajectory_density_intervals", entity_kind = "interval", meta = meta))
  writers$write_terminal_primitive("membership", scworkbench::wb_prim_obs_table(
    membership, "trajectory_density_membership", entity_kind = "interval_member", meta = meta))
  writers$write_terminal_primitive("summary", scworkbench::wb_prim_obs_table(
    summary, "trajectory_density_summary", entity_kind = "analysis_run"))
  invisible(list(status = "ok"))
}

.transition_read <- function(readers, side) {
  read <- function(port) readers[[paste0(side, "_", port)]]()
  axis <- .transition_axis(read("order"))
  signature <- .transition_digest(axis$cell_id, axis$pseudotime)
  parts <- lapply(c("intervals", "features", "membership"), read)
  types <- vapply(parts, `[[`, "", "table_type")
  .trajectory_assert(identical(types, paste0("trajectory_density_",
    c("intervals", "features", "membership"))), "Expected trajectory density result tables.")
  for (part in parts) {
    .trajectory_assert(identical(part$meta$axis_digest, signature) &&
      all(vapply(c("threshold", "density_scale", "matrix_id", "result_digest"), function(key)
        identical(part$meta[[key]], parts[[1L]]$meta[[key]]), logical(1))),
      "Interval, feature and membership tables must share an order, scale and threshold.")
  }
  intervals <- parts[[1L]]$table
  f <- parts[[2L]]$table
  m <- parts[[3L]]$table
  i <- match(m$interval_id, intervals$interval_id)
  j <- match(m$feature_id, f$feature_id)
  .trajectory_assert(!anyDuplicated(intervals$interval_id) &&
    all(intervals$n_cells == nrow(axis)) &&
    all(intervals$start0 >= 0 & intervals$start0 < intervals$end0_exclusive &
      intervals$end0_exclusive <= nrow(axis)) &&
    !anyNA(f$qualified) && !anyDuplicated(m$feature_id) &&
    setequal(f$feature_id[f$qualified], m$feature_id) &&
    !anyNA(i) && !anyNA(j) && all(f$interval_id[j] == m$interval_id) &&
    all(f$direction[j] == intervals$direction[i] & f$direction[j] == m$direction) &&
    all(f$boundary_rank[j] == m$boundary_rank &
      m$boundary_rank >= intervals$start0[i] & m$boundary_rank < intervals$end0_exclusive[i]) &&
    all(tabulate(i, nbins = nrow(intervals)) == intervals$member_count),
    "Intervals and qualified feature memberships disagree.")
  list(axis = axis, n = nrow(axis), intervals = intervals, features = f, membership = m)
}

.transition_features <- function(left, right, relative) {
  ids <- union(left$features$feature_id, right$features$feature_id)
  side <- function(x, prefix) {
    i <- match(ids, x$features$feature_id)
    columns <- c("analysed", "boundary_rank", "change_point_pseudotime", "direction",
      "qualified", "qualification_reason", "interval_id")
    tab <- x$features[i, columns, drop = FALSE]
    tab$selected <- !is.na(i)
    tab$boundary <- tab$boundary_rank / (if (relative) x$n else 1)
    names(tab) <- paste0(prefix, names(tab))
    tab
  }
  out <- data.frame(feature_id = ids, side(left, "left_"), side(right, "right_"),
    row.names = NULL)
  out$selection <- with(out, ifelse(!left_selected, "entry", ifelse(!right_selected,
    "exit", "retained")))
  out$boundary_shift <- out$right_boundary - out$left_boundary
  out$pseudotime_shift <- out$right_change_point_pseudotime - out$left_change_point_pseudotime
  out$direction_changed <- with(out, ifelse(left_analysed & right_analysed,
    left_direction != right_direction, NA))
  out$qualification_changed <- out$left_qualified != out$right_qualified
  out
}

# Intervals within each direction are disjoint. Binary searches skip all
# earlier runs and omit touching endpoints, even when axis lengths differ.
.transition_links <- function(left, right, relative) {
  a <- left$intervals
  b <- right$intervals
  x <- if (relative) left$n else 1
  y <- if (relative) right$n else 1
  matches <- lapply(c("up", "down"), function(d) {
    rows <- which(b$direction == d)
    rows <- rows[order(b$start0[rows])]
    first <- findInterval(a$start0 / x, b$end0_exclusive[rows] / y) + 1L
    last <- findInterval(a$end0_exclusive / x, b$start0[rows] / y, left.open = TRUE)
    counts <- pmax(0L, last - first + 1L)
    counts[a$direction != d] <- 0L
    data.frame(i = rep(seq_len(nrow(a)), counts),
      j = rows[sequence(counts, from = first)])
  })
  hits <- do.call(rbind, matches)
  nl <- tabulate(hits$i, nrow(a))
  nr <- tabulate(hits$j, nrow(b))
  i <- c(hits$i, which(!nl), rep(NA_integer_, sum(!nr)))
  j <- c(hits$j, rep(NA_integer_, sum(!nl)), which(!nr))
  links <- data.frame(link_id = seq_along(i),
    left_interval_id = a$interval_id[i], right_interval_id = b$interval_id[j],
    left_direction = a$direction[i], right_direction = b$direction[j],
    left_start = a$start0[i] / x, left_end_exclusive = a$end0_exclusive[i] / x,
    right_start = b$start0[j] / y, right_end_exclusive = b$end0_exclusive[j] / y,
    left_member_count = a$member_count[i], right_member_count = b$member_count[j],
    split = !is.na(i) & nl[i] > 1L, merge = !is.na(j) & nr[j] > 1L)
  links$status <- ifelse(is.na(i), "right_only", ifelse(is.na(j), "left_only", "overlap"))
  links$same_direction <- links$left_direction == links$right_direction
  links$overlap <- with(links, pmin(left_end_exclusive, right_end_exclusive) -
    pmax(left_start, right_start))
  links$overlap[is.na(i) | is.na(j)] <- 0
  common <- merge(left$membership[c("feature_id", "interval_id")],
    right$membership[c("feature_id", "interval_id")], by = "feature_id", sort = FALSE)
  names(common) <- c("feature_id", "left_interval_id", "right_interval_id")
  intersections <- merge(links[c("link_id", "left_interval_id", "right_interval_id")],
    common, by = c("left_interval_id", "right_interval_id"), sort = FALSE)
  links$shared_members <- tabulate(intersections$link_id, nrow(links))
  links$entering <- ifelse(is.na(j), 0L, links$right_member_count - links$shared_members)
  links$leaving <- ifelse(is.na(i), 0L, links$left_member_count - links$shared_members)
  list(links = links, intersections = intersections)
}

.run_trajectory_transition_compare <- function(readers, writers, params, context) {
  for (side in c("left", "right"))
    .transition_siblings(context, paste0(side, c("_intervals", "_features", "_membership")),
      "trajectory_density_intervals")
  left <- .transition_read(readers, "left")
  right <- .transition_read(readers, "right")
  relative <- identical(params$axis, "relative")
  .trajectory_assert(relative || (identical(params$axis, "rank") &&
    identical(left$axis$cell_id, right$axis$cell_id)),
    "Rank comparison requires identical ordered cell IDs.")
  changes <- .transition_features(left, right, relative)
  pairs <- .transition_links(left, right, relative)
  a <- left$membership$feature_id
  b <- right$membership$feature_id
  summary <- data.frame(axis = params$axis, left_n_cells = left$n, right_n_cells = right$n,
    selected_union = nrow(changes), retained = sum(changes$selection == "retained"),
    entries = sum(changes$selection == "entry"), exits = sum(changes$selection == "exit"),
    direction_changes = sum(changes$direction_changed, na.rm = TRUE),
    qualification_changes = sum(changes$qualification_changed, na.rm = TRUE),
    left_qualified = length(a), right_qualified = length(b),
    qualified_union = length(union(a, b)), qualified_both = length(intersect(a, b)),
    shared_in_overlaps = length(unique(pairs$intersections$feature_id)),
    splits = length(unique(pairs$links$left_interval_id[pairs$links$split])),
    merges = length(unique(pairs$links$right_interval_id[pairs$links$merge])))
  publish <- function(name, table, entity) writers$write_terminal_primitive(name,
    scworkbench::wb_prim_obs_table(table, paste0("trajectory_transition_", name),
      entity_kind = entity, meta = list(axis = params$axis,
        left_n_cells = left$n, right_n_cells = right$n)))
  publish("feature_changes", changes, "feature")
  publish("interval_links", pairs$links, "interval_link")
  publish("member_intersections", pairs$intersections, "interval_member")
  publish("summary", summary, "analysis_run")
  invisible(list(status = "ok"))
}
