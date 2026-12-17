# Join two fitted intervals across a short bridge. Display paths are joined separately.
library(scworkbench)
wb_operation_pack_load("scwbTrajectory")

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

trajectory_close <- function(x) {
  try(wb_close_bundle(x$bundle), silent = TRUE)
  unlink(x$root, recursive = TRUE, force = TRUE)
}

segment_time <- function(cells, values, fit_id, key = "L1")
  wb_prim_cell_vector_family(rep(key, length(cells)), cells, values,
    value_type = "continuous", meta = list(trajectory_fit_id = fit_id,
      engine = "slingshot", family_kind = "trajectory_pseudotime"))
assemble <- function() {
  x <- trajectory_fixture(); b <- x$bundle
  on.exit({
    trajectory_close(x)
  }, add = TRUE)
  wb_cell_set_replace(b, "set:start", x$cells[1:4], source = "example")
  wb_cell_set_replace(b, "set:end", x$cells[21:24], source = "example")

  promote_all <- function(result) wb_session_promote_current(b,
    result$session, outputs = names(result$run$outputs),
    created_by = "example")
  artifact_id <- function(promotion, operation, output) {
    rows <- promotion$promoted$op_name == operation &
      promotion$promoted$output == output &
      promotion$promoted$status == "ok"
    stopifnot(sum(rows) == 1L)
    promotion$promoted$artifact_id[rows][[1L]]
  }

  # Path
  path <- wb_session_run_op(wb_session_new(), b,
    "scwbtrajectory::space_path_define", inputs = list(space = "latent",
      checkpoint_sets = c("set:start", "set:end"), n_path_points = 8L,
      path_id_out = "s4_path", min_cells = 1L))
  path_promotion <- promote_all(path)
  path_id <- artifact_id(path_promotion,
    "scwbtrajectory::space_path_define", "path")
  # Projected 1
  projected_1 <- wb_session_run_op(wb_session_new(), b,
    "scwbtrajectory::space_path_project_2d", inputs = list(
      path = wb_ref_artifact(path_id, "path"), source_space = "latent",
      plot_space = "plot", approx_points = 4L, min_cells = 1L))
  projection_1_promotion <- promote_all(projected_1)
  display_1_id <- artifact_id(projection_1_promotion,
    "scwbtrajectory::space_path_project_2d", "curves")

  # Projected 2
  projected_2 <- wb_session_run_op(wb_session_new(), b,
    "scwbtrajectory::space_path_project_2d", inputs = list(
      path = wb_ref_artifact(path_id, "path"), source_space = "latent",
      plot_space = "plot", approx_points = 5L, min_cells = 1L))
  display_2_promotion <- promote_all(projected_2)
  display_2_id <- artifact_id(display_2_promotion,
    "scwbtrajectory::space_path_project_2d", "curves")
  # Scored
  scored <- wb_session_run_op(wb_session_new(), b,
    "scwbtrajectory::space_path_score", inputs = list(space = "latent",
      path = wb_ref_artifact(path_id, "path"), min_cells = 1L))
  score_promotion <- promote_all(scored)
  score_id <- artifact_id(score_promotion,
    "scwbtrajectory::space_path_score", "path_scores")

  # Fitted 1
  fitted_1 <- wb_session_run_op(wb_session_new(), b,
    "scwbtrajectory::trajectory_segment_from_artifacts", inputs = list(
      pseudotime = segment_time(x$cells[1:8],
        seq(0, 1, length.out = 8L), "fit_s1"), lineage = "L1",
      segment_id = "fitted_1", segment_order = 1L,
      source_engine = "slingshot",
      start_label = "root", end_label = "bridge", min_cells = 1L))
  fitted_1_promotion <- promote_all(fitted_1)
  # Bridge
  bridge <- wb_session_run_op(wb_session_new(), b,
    "scwbtrajectory::trajectory_space_path_segment", inputs = list(
      path_scores = wb_ref_artifact(score_id, "path_scores"),
      display_path = wb_ref_artifact(display_1_id, "curves"),
      display_space_id = "plot", start_endpoint = "set:start", end_endpoint = "set:end",
      endpoint_qc_action = "none",
      segment_id = "bridge", segment_order = 2L,
      candidate_cells = x$cells[8:17], distance_quantile = 1,
      start_label = "bridge", end_label = "terminal",
      min_cells = 1L))
  stopifnot(nrow(bridge$run$outputs$display_endpoint_qc$table) == 2L)
  bridge_promotion <- promote_all(bridge)
  # Fitted 3
  fitted_3 <- wb_session_run_op(wb_session_new(), b,
    "scwbtrajectory::trajectory_segment_from_artifacts", inputs = list(
      pseudotime = segment_time(x$cells[17:24],
        seq(0, 1, length.out = 8L), "fit_s3"), lineage = "L1",
      segment_id = "fitted_3", segment_order = 3L,
      source_engine = "slingshot",
      start_label = "bridge", end_label = "terminal", min_cells = 1L))
  fitted_3_promotion <- promote_all(fitted_3)

  segment_spec <- function(promotion, id, order, lineage, source_kind,
      source_engine) list(segment_id = id, order = order,
    source_kind = source_kind, source_engine = source_engine,
    lineage = lineage,
    pseudotime = wb_ref_artifact(artifact_id(promotion,
      if (identical(source_kind, "space_path_bridge"))
        "scwbtrajectory::trajectory_space_path_segment" else
        "scwbtrajectory::trajectory_segment_from_artifacts", "pseudotime"),
      "pseudotime"),
    membership = wb_ref_artifact(artifact_id(promotion,
      if (identical(source_kind, "space_path_bridge"))
        "scwbtrajectory::trajectory_space_path_segment" else
        "scwbtrajectory::trajectory_segment_from_artifacts", "membership"),
      "membership"),
    confidence = wb_ref_artifact(artifact_id(promotion,
      if (identical(source_kind, "space_path_bridge"))
        "scwbtrajectory::trajectory_space_path_segment" else
        "scwbtrajectory::trajectory_segment_from_artifacts", "confidence"),
      "confidence"),
    segment_manifest = wb_ref_artifact(artifact_id(promotion,
      if (identical(source_kind, "space_path_bridge"))
        "scwbtrajectory::trajectory_space_path_segment" else
        "scwbtrajectory::trajectory_segment_from_artifacts",
      "segment_manifest"), "segment_manifest"))
  # Joined
  joined <- wb_session_run_op(wb_session_new(), b,
    "scwbtrajectory::trajectory_segment_join", inputs = list(segments = list(
      segment_spec(fitted_1_promotion, "fitted_1", 1L, "L1", "fitted_model",
        "slingshot"),
      segment_spec(bridge_promotion, "bridge", 2L, "bridge", "space_path_bridge",
        "space_path"),
      segment_spec(fitted_3_promotion, "fitted_3", 3L, "L1", "fitted_model",
        "slingshot")), composite_id = "s4_composite",
      composite_key = "s4_composite", min_cells = 1L))
  path_spec <- function(artifact, id, order, points) list(segment_id = id,
    order = order, source_kind = "space_path_bridge",
    source_engine = "space_path", lineage = "s4_path",
    path = wb_ref_artifact(artifact, "curves"),
    display_space_id = "plot", start_endpoint = "set:start",
    end_endpoint = "set:end", endpoint_qc_action = "none",
    start_label = paste0("path_", points, "_start"),
    end_label = paste0("path_", points, "_end"))
  # Path joined
  path_joined <- wb_session_run_op(wb_session_new(), b,
    "scwbtrajectory::trajectory_segment_path_join", inputs = list(
      paths = list(path_spec(display_1_id, "display_1", 1L, 4L),
        path_spec(display_2_id, "display_2", 2L, 5L)),
      composite_id = "s4_display", composite_key = "s4_display",
      display_space_id = "plot", endpoint_qc_action = "none",
      min_cells = 1L))

  print(joined$run$outputs$composite_manifest$table)
  stopifnot(length(path_joined$run$outputs$curves$x) > 0L)
}
assemble()
