test_transitions_contract <- function() {
  library(scworkbench)
  invoke <- function(op, inputs, params) {
    runner <- getFromNamespace(paste0(".run_trajectory_", op), "scwbTrajectory")
    outputs <- list()
    write <- function(name, value) outputs[[name]] <<- value
    readers <- lapply(inputs, function(value) { force(value); function() value })
    runner(readers, list(write_terminal_primitive = write), params, list())
    outputs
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
    out <- invoke("density_intervals", list(order = order, trend_density = family,
      feature_single_changepoints = features), list(threshold = threshold))
    c(list(order = order), out[c("features", "intervals", "membership")])
  }
  compare <- function(a, b, axis = "rank") {
    prefix <- function(x, side) setNames(x, paste0(side, "_", names(x)))
    invoke("transition_compare", c(prefix(a, "left"), prefix(b, "right")), list(axis = axis))
  }
  a <- fixture()
  b <- fixture(TRUE)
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
