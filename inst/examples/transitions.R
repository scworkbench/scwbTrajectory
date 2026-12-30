library(scworkbench)
path <- tempfile()
b <- wb_init_bundle(path)
cells <- sprintf("cell-%02d", 1:30)
time <- as.numeric(seq_along(cells))
counts <- rbind(a = 9 * (time > 15), b = 7 * (time > 15), c = 5 * (time <= 15),
  flat = rep(4, 30))
colnames(counts) <- cells
wb_define_cells(b, cells)
wb_attach_matrix(b, "rna", Matrix::Matrix(counts, sparse = TRUE), feature_type = "gene")
pt <- wb_prim_cell_vector(setNames(time, cells), "continuous")
wb_close_bundle(b)

wb <- scwbClient::scwb_open(path, packs = "scwbTrajectory")
# Exact order fixture for this planted step at rank 15.
axis <- wb_prim_obs_table(data.frame(cell_id = cells, status = "assigned",
  pseudotime = time, rank = 1:30, rank0 = 0:29, weight = 1,
  relative_rank = (0:29) / 29)[30:1, ], "trajectory_order", entity_kind = "cell")
cp <- wb$ops$trajectory_single_changepoint_regions(
  matrix = "rna", pseudotime = pt, smooth_window = 3L, window_width = 8L,
  window_jump = 1L, window_min_size = 2L, direction_window = 3L,
  density_smooth_window = 1L, density_scale = 1, degenerate_bkp_policy = "drop")
extract <- function(cutoff) wb$ops$trajectory_density_intervals(
  order = axis, trend_density = cp$trend_density,
  feature_single_changepoints = cp$feature_single_changepoints, threshold = cutoff)
left <- extract(2)
right <- extract(3)
comparison <- wb$ops$trajectory_transition_compare( axis = "rank",
  left_order = axis, right_order = axis, left_features = left$features,
  left_intervals = left$intervals, left_membership = left$membership,
  right_features = right$features, right_intervals = right$intervals,
  right_membership = right$membership)
result <- comparison$summary$data()
stopifnot(result$left_qualified == 2, result$right_qualified == 0,
  result$qualification_changes == 2)
print(result)
saved <- wb$keep(comparison)
wb$close()
