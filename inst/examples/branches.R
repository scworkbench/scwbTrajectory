# Compare two branches and smooth a probability-weighted route.
library(scworkbench)

trajectory_fixture <- function() {
  root <- tempfile("scwbTrajectory-test-")
  bundle <- wb_init_bundle(root, overwrite = TRUE)
  cells <- paste0("c", seq_len(24L))
  features <- paste0("g", seq_len(6L))
  wb_define_cells(bundle, cells)
  values <- outer(seq_len(6L), seq_len(24L), function(i, j) i + j %% 5L)
  dimnames(values) <- list(features, cells)
  wb_attach_matrix(bundle, "RNA", Matrix::Matrix(values, sparse = TRUE),
    feature_type = "gene")
  latent <- cbind(d1 = seq(0, 1, length.out = 24L),
    d2 = sin(seq(0, pi, length.out = 24L)),
    d3 = cos(seq(0, pi, length.out = 24L)))
  rownames(latent) <- cells
  plot <- cbind(x = latent[, 1L] + latent[, 2L], y = latent[, 3L])
  rownames(plot) <- cells
  wb_add_space(bundle, "latent", latent)
  wb_add_space(bundle, "plot", plot)
  wb_feature_set_import_list(bundle, "RNA",
    sets = list(selected = features[1:2]), namespace = "trajectory",
    created_by = "test", strict = TRUE, origin = "imported",
    is_readonly = FALSE)
  path <- wb_prim_space_path_family(rep("latent", 12L), rep("p", 12L),
    rep(seq_len(4L), each = 3L), rep(seq_len(3L), 4L),
    as.numeric(t(latent[c(1L, 8L, 16L, 24L), ])),
    meta = list(fit_mode = "linear", checkpoint_n = 2L,
      anchor_centroids = unname(latent[c(1L, 24L), ])))
  pseudotime_family <- wb_prim_cell_vector_family(
    rep(c("A", "B"), each = 24L), rep(cells, 2L),
    c(seq(0, 1, length.out = 24L), seq(1, 0, length.out = 24L)))
  branches <- wb_prim_relation_family(rep(c("A", "B"), each = 12L),
    c(cells[1:12], cells[13:24]), rep(1, 24L))
  pseudotime <- wb_prim_cell_vector(
    setNames(seq(0, 1, length.out = 24L), cells), "continuous")
  route <- wb_prim_relation_family(rep("A", 24L), cells,
    seq(.2, 1, length.out = 24L))
  list(root = root, bundle = bundle, cells = cells, features = features,
    values = values, latent = latent, plot = plot, path = path,
    pseudotime_family = pseudotime_family, branches = branches,
    pseudotime = pseudotime, route = route)
}

x <- trajectory_fixture()
wb_close_bundle(x$bundle)
wb <- scwbClient::scwb_open(x$root, packs = "scwbTrajectory")
comparison <- wb$ops$trajectory_branch_compare(
  matrix = "RNA",
  pseudotime = x$pseudotime_family,
  branch_membership = x$branches, branch_a = "A", branch_b = "B",
  features = x$features, min_pct = 0, p_adjust_method = "BH",
  min_cells = 1L)
smooth <- wb$ops$trajectory_route_smooth(
  matrix = "RNA",
  pseudotime = x$pseudotime, branch_membership = x$route,
  route_key = "A", features = x$features[1:2], n_bins = 5L,
  min_cells_per_bin = 1L, weight_mode = "probability", prob_min = 0,
  chunk_size = 128L, min_cells = 1L)
saved <- wb$keep(smooth)
wb$close()
