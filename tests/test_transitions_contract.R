test_transitions_contract <- function() {
  library(scworkbench)
  # The registered runtime supplies one authenticated producer occurrence
  # per bound port. Simulate distinct producers on opposite comparison sides.
  invoke <- function(op, inputs, params, override = list(), staged = FALSE) {
    runner <- getFromNamespace(paste0(".run_trajectory_", op), "scwbTrajectory")
    outputs <- list()
    write <- function(name, value) outputs[[name]] <<- value
    readers <- lapply(inputs, function(value) { force(value); function() value })
    ports <- names(inputs)
    bindings <- setNames(lapply(ports, function(port) {
      id <- if (!is.null(override[[port]])) override[[port]] else if (startsWith(port, "right_")) "right" else "left"
      list(reference = list(status = if (staged) "verified_staged" else "verified",
        producer_occurrence = list(source_run_id = id,
        source_snapshot_id = "fixture")))
    }), ports)
    if (op == "density_intervals" && !staged)
      readers$density_ancestry <- function() bindings$trend_density$reference$producer_occurrence
    runner(readers, list(write_terminal_primitive = write), params, list(inputs = bindings))
    outputs
  }
  rejects <- function(expr, expected) {
    err <- tryCatch(force(expr), error = identity)
    stopifnot(inherits(err, "error"), grepl(expected, conditionMessage(err), fixed = TRUE))
  }
  fixture <- function(right = FALSE, n = 16L, threshold = 2) {
    cells <- sprintf("sample::%02d", seq_len(n))
    ids <- c(cells, "absent", "outside")
    time <- seq_len(n) / n
    order <- wb_prim_obs_table(data.frame(cell_id = ids,
      status = c(rep("assigned", n), "unassigned", "excluded"),
      pseudotime = c(time, NA, NA), rank = c(seq_len(n), NA, NA),
      rank0 = c(seq_len(n) - 1L, NA, NA))[rev(seq_along(ids)), ],
      "trajectory_order", "cell")
    # Left [1,6) crosses two right runs. Right [5,10) also covers
    # left [8,10). Left [12,14) just touches right [14,16).
    up <- if (right) c(1:2, 5:9, 14:15) else c(1:5, 8:9, 12:13)
    down <- if (right) 12L else integer()
    density <- function(slots) c(2 * ((seq_len(n) - 1L) %in% slots), NA, NA)
    family <- wb_prim_cell_vector_family(rep(c("down", "up"), each = n + 2L),
      rep(ids, 2L), c(density(down), density(up)), meta = list(matrix_id = "rna"))
    ranks <- if (right) c(2L, 12L, 3L, 15L, NA) else c(1L, 5L, 8L, 13L, NA)
    features <- wb_prim_feature_table(data.frame(
      feature_id = c("both", "flip", "lost", if (right) "entry" else "exit", "flat"),
      analysed = !is.na(ranks), reason = c(rep("", 4L), "degenerate"),
      boundary_rank = ranks, boundary_before_cell_id = cells[ranks],
      boundary_after_cell_id = cells[ranks + 1L], change_point_pseudotime = time[ranks + 1L],
      direction = c("up", if (right) "down" else "up", "up", "up", NA)),
      "trajectory_single_changepoints", meta = list(matrix_id = "rna",
        n_cells = n, density_scale = 20))
    parts <- list(order = order, trend_density = family, feature_single_changepoints = features)
    args <- list(threshold = threshold)
    rejects(invoke("density_intervals", parts, args, list(trend_density = "other")),
      "same trajectory_single_changepoint_regions run")
    out <- invoke("density_intervals", parts, args)
    staged <- function(x) invoke("density_intervals", x, args, staged = TRUE)
    rejects(staged(parts), "same trajectory_single_changepoint_regions run")
    parts$trend_density$meta$scan_digest <- "scan1"
    parts$feature_single_changepoints$meta$scan_digest <- "scan2"
    rejects(staged(parts), "same trajectory_single_changepoint_regions run")
    parts$trend_density$meta$scan_digest <- "scan2"
    stopifnot(identical(staged(parts), out))
    c(list(order = order), out[c("features", "intervals", "membership")])
  }
  compare <- function(a, b, axis = "rank", override = list()) {
    prefix <- function(x, side) setNames(x, paste0(side, "_", names(x)))
    invoke("transition_compare", c(prefix(a, "left"), prefix(b, "right")), list(axis = axis), override)
  }
  a <- fixture()
  b <- fixture(TRUE)
  for (side in c("left", "right")) for (slot in c("intervals", "features", "membership")) {
    key <- paste(side, slot, sep = "_")
    rejects(compare(a, b, override = setNames(list("other"), key)),
      "same trajectory_density_intervals run")
  }
  x <- compare(a, b)
  s <- x$summary$table
  f <- x$feature_changes$table
  links <- x$interval_links$table
  stopifnot(identical(a$intervals$table$peak_rank0, c(1L,8L,12L)),
    a$intervals$table$last_pseudotime[1] == 6/16,
    identical(b$features$table$qualification_reason[3:5],
      c("below_threshold", "qualified", "not_analysed")),
    all(links$same_direction[links$status=="overlap"]),
    all(links$overlap[links$status!="overlap"]==0),
    all(links$shared_members[links$status!="overlap"]==0),
    sum(links$entering[links$status=="right_only"]) == 2L,
    sum(links$leaving[links$status=="left_only"]) == 1L,
    s$splits == 1, s$merges == 1, s$retained == 4, s$entries == 1, s$exits == 1,
    s$selected_union == 6, s$qualified_both == 2, s$qualified_union == 5,
    s$shared_in_overlaps == 1, s$direction_changes == 1, s$qualification_changes == 1,
    f$boundary_shift[1] == 1, sum(links$status == "overlap") == 3,
    sum(links$status == "left_only") == 1, sum(links$status == "right_only") == 2,
    identical(x$member_intersections$table$feature_id, "both"))
  empty <- fixture(threshold = 3)
  stopifnot(!nrow(compare(empty, empty)$interval_links$table),
    nrow(compare(empty, a)$interval_links$table) == 3L)
  other <- fixture(TRUE, 32L)
  relative <- compare(a, other, "relative")
  stopifnot(relative$feature_changes$table$boundary_shift[1] == 0,
    relative$summary$table$right_n_cells == 32,
    inherits(try(compare(a, other), silent = TRUE), "try-error"))
  b$membership$table$feature_id[1] <- "flat"
  stopifnot(inherits(try(compare(a, b), silent = TRUE), "try-error"))
  TRUE
}

# Use real staged references. Identical axes and planted signals can leave
# the same breakpoint after smoothing, but the settings still differ.
test_transition_scan_siblings <- function() {
  x <- cp_fixture()
  session <- wb_session_new()
  on.exit({ wb_session_discard(session); trajectory_close(x) })
  run <- function(name, inputs) {
    z <- wb_session_run_op(session, x$bundle, paste0("scwbtrajectory::", name), inputs = inputs)
    session <<- z$session
    z$run
  }
  scan <- function(width) run("trajectory_single_changepoint_regions",
    c(list(matrix = "RNA", pseudotime = x$pseudotime),
      modifyList(cp_test$params, list(smooth_window = width))))
  axis <- wb_prim_obs_table(data.frame(cell_id = x$cells, status = "assigned",
    pseudotime = as.numeric(x$pseudotime$value), rank = seq_along(x$cells),
    rank0 = seq_along(x$cells) - 1L), "trajectory_order", entity_kind = "cell")
  extract <- function(a, b, cutoff) run("trajectory_density_intervals",
    list(order = axis, trend_density = wb_ref_run(a$run_id, "trend_density"),
      feature_single_changepoints = wb_ref_run(b$run_id, "feature_single_changepoints"),
      threshold = cutoff))
  a <- scan(3L)
  b <- scan(5L)
  for (cutoff in 1:3)
    stopifnot(extract(a, a, cutoff)$outputs$summary$table$threshold == cutoff)
  stopifnot(extract(b, b, 2)$outputs$summary$table$threshold == 2)
  err <- tryCatch(extract(a, b, 2), error = identity)
  stopifnot(inherits(err, "error"), grepl("same trajectory_single_changepoint_regions run",
    conditionMessage(err), fixed = TRUE))
  TRUE
}
