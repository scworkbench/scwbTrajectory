library(scworkbench)
wb_operation_pack_load("scwbTrajectory")
b <- wb_init_bundle(tempfile())
cells <- sprintf("cell-%02d", 1:30)
time <- as.numeric(seq_along(cells))
counts <- rbind(a = 9 * (time > 15), b = 7 * (time > 15), c = 5 * (time <= 15),
  flat = rep(4, 30))
colnames(counts) <- cells
wb_define_cells(b, cells)
wb_attach_matrix(b, "rna", Matrix::Matrix(counts, sparse = TRUE), feature_type = "gene")
pt <- wb_prim_cell_vector(setNames(time, cells), "continuous")
run <- function(session, name, ...) wb_session_run_op(session, b,
  paste0("scwbtrajectory::", name), inputs = list(...))
ref <- function(z, key) wb_ref_run(z$run$run_id, key)
# Exact order fixture for this planted step at rank 15.
axis <- wb_prim_obs_table(data.frame(cell_id = cells, status = "assigned",
  pseudotime = time, rank = 1:30, rank0 = 0:29, weight = 1,
  relative_rank = (0:29) / 29)[30:1, ], "trajectory_order", entity_kind = "cell")
cp <- run(wb_session_new(), "trajectory_single_changepoint_regions",
  matrix = "rna", pseudotime = pt, smooth_window = 3L, window_width = 8L,
  window_jump = 1L, window_min_size = 2L, direction_window = 3L,
  density_smooth_window = 1L, density_scale = 1, degenerate_bkp_policy = "drop")
extract <- function(session, cutoff) run(session, "trajectory_density_intervals",
  order = axis, trend_density = ref(cp, "trend_density"),
  feature_single_changepoints = ref(cp, "feature_single_changepoints"), threshold = cutoff)
left <- extract(cp$session, 2)
right <- extract(left$session, 3)
comparison <- run(right$session, "trajectory_transition_compare", axis = "rank",
  left_order = axis, right_order = axis, left_features = ref(left, "features"),
  left_intervals = ref(left, "intervals"), left_membership = ref(left, "membership"),
  right_features = ref(right, "features"), right_intervals = ref(right, "intervals"),
  right_membership = ref(right, "membership"))
result <- comparison$run$outputs$summary$table
stopifnot(result$left_qualified == 2, result$right_qualified == 0,
  result$qualification_changes == 2)
print(result)
wb_close_bundle(b)
