# Join two fitted intervals across a short bridge. Display paths are joined separately.
library(scworkbench)

trajectory_fixture <- function() {
  root <- tempfile("scwbTrajectory-test-")
  bundle <- wb_init_bundle(root, overwrite = TRUE)
  cells <- paste0("c", seq_len(24L))
  wb_define_cells(bundle, cells)
  latent <- cbind(d1 = seq(0, 1, length.out = 24L),
    d2 = sin(seq(0, pi, length.out = 24L)),
    d3 = cos(seq(0, pi, length.out = 24L)))
  rownames(latent) <- cells
  plot <- cbind(x = latent[, 1L] + latent[, 2L], y = latent[, 3L])
  rownames(plot) <- cells
  wb_add_space(bundle, "latent", latent)
  wb_add_space(bundle, "plot", plot)
  list(root = root, bundle = bundle, cells = cells)
}

segment_time <- function(cells, values, fit_id, key = "L1")
  wb_prim_cell_vector_family(rep(key, length(cells)), cells, values,
  value_type = "continuous", meta = list(trajectory_fit_id = fit_id,
    engine = "slingshot", family_kind = "trajectory_pseudotime"))
x <- trajectory_fixture()
b <- x$bundle
wb_cell_set_replace(b, "set:start", x$cells[1:4], source = "example")
wb_cell_set_replace(b, "set:end", x$cells[21:24], source = "example")

wb_close_bundle(b)

wb <- scwbClient::scwb_open(x$root, packs = "scwbTrajectory")
# Path
path <- wb$ops$space_path_define(space = "latent",
    checkpoint_sets = c("set:start", "set:end"), n_path_points = 8L,
    path_id_out = "s4_path", min_cells = 1L)
path <- wb$keep(path)
# Projected 1
projected_1 <- wb$ops$space_path_project_2d(
    path = path$path, source_space = "latent",
    plot_space = "plot", approx_points = 4L, min_cells = 1L)
projected_1 <- wb$keep(projected_1)

# Projected 2
projected_2 <- wb$ops$space_path_project_2d(
    path = path$path, source_space = "latent",
    plot_space = "plot", approx_points = 5L, min_cells = 1L)
projected_2 <- wb$keep(projected_2)
# Scored
scored <- wb$ops$space_path_score(space = "latent",
    path = path$path, min_cells = 1L)
scored <- wb$keep(scored)

# Fitted 1
fitted_1 <- wb$ops$trajectory_segment_from_artifacts(
    pseudotime = segment_time(x$cells[1:8],
      seq(0, 1, length.out = 8L), "fit_s1"), lineage = "L1",
    segment_id = "fitted_1", segment_order = 1L,
    source_engine = "slingshot",
    start_label = "root", end_label = "bridge", min_cells = 1L)
fitted_1 <- wb$keep(fitted_1)
# Bridge
bridge <- wb$ops$trajectory_space_path_segment(
    path_scores = scored$path_scores,
    display_path = projected_1$curves,
    display_space_id = "plot", start_endpoint = "set:start", end_endpoint = "set:end",
    endpoint_qc_action = "none",
    segment_id = "bridge", segment_order = 2L,
    candidate_cells = x$cells[8:17], distance_quantile = 1,
    start_label = "bridge", end_label = "terminal",
    min_cells = 1L)
stopifnot(nrow(bridge$display_endpoint_qc$data()) == 2L)
bridge <- wb$keep(bridge)
# Fitted 3
fitted_3 <- wb$ops$trajectory_segment_from_artifacts(
    pseudotime = segment_time(x$cells[17:24],
      seq(0, 1, length.out = 8L), "fit_s3"), lineage = "L1",
    segment_id = "fitted_3", segment_order = 3L,
    source_engine = "slingshot",
    start_label = "bridge", end_label = "terminal", min_cells = 1L)
fitted_3 <- wb$keep(fitted_3)

segment_spec <- function(promotion, id, order, lineage, source_kind,
    source_engine) list(segment_id = id, order = order,
  source_kind = source_kind, source_engine = source_engine,
  lineage = lineage,
  pseudotime = promotion$pseudotime, membership = promotion$membership,
  confidence = promotion$confidence, segment_manifest = promotion$segment_manifest)
# Joined
joined <- wb$ops$trajectory_segment_join(segments = list(
    segment_spec(fitted_1, "fitted_1", 1L, "L1", "fitted_model",
      "slingshot"),
    segment_spec(bridge, "bridge", 2L, "bridge", "space_path_bridge",
      "space_path"),
    segment_spec(fitted_3, "fitted_3", 3L, "L1", "fitted_model",
      "slingshot")), composite_id = "s4_composite",
    composite_key = "s4_composite", min_cells = 1L)
path_spec <- function(artifact, id, order, points) list(segment_id = id,
  order = order, source_kind = "space_path_bridge",
  source_engine = "space_path", lineage = "s4_path",
  path = artifact$curves,
  display_space_id = "plot", start_endpoint = "set:start",
  end_endpoint = "set:end", endpoint_qc_action = "none",
  start_label = paste0("path_", points, "_start"),
  end_label = paste0("path_", points, "_end"))
# Path joined
path_joined <- wb$ops$trajectory_segment_path_join(
    paths = list(path_spec(projected_1, "display_1", 1L, 4L),
      path_spec(projected_2, "display_2", 2L, 5L)),
    composite_id = "s4_display", composite_key = "s4_display",
    display_space_id = "plot", endpoint_qc_action = "none",
    min_cells = 1L)

print(joined$composite_manifest$data())
stopifnot(nrow(path_joined$curves$data()) > 0L)
saved <- wb$keep(path_joined)
wb$close()
