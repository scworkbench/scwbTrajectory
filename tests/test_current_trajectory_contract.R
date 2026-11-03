test_current_trajectory_complete_scientific_surface_contract <- function() {
  trajectory_activate_pack()
  actual <- jsonlite::read_json(system.file("scworkbench", "operation-pack.json",
    package = "scwbTrajectory"), simplifyVector = FALSE)
  expected <- jsonlite::read_json(file.path(test_dir, "fixtures",
    "trajectory_scientific_surface_original_26.json"), simplifyVector = FALSE)
  stopifnot(identical(actual$schema_version, "scworkbench.operation_pack.current"),
    identical(actual$package$version, "0.1.2"), length(actual$operations) == 26L,
    identical(vapply(actual$operations, `[[`, "", "name"),
      vapply(expected$operations, `[[`, "", "name")))
  for (i in seq_along(actual$operations)) for (field in c("params_schema",
    "public_interface", "dependencies", "promotion_closure"))
    stopifnot(identical(actual$operations[[i]][[field]], expected$operations[[i]][[field]]))
  TRUE
}

test_current_trajectory_two_space_projection_and_retained_source_contract <- function() {
  x <- trajectory_fixture(); on.exit(trajectory_close(x), add = TRUE)
  result <- trajectory_execute_one(x, "space_path_project_2d")
  expected <- trajectory_reference()$outputs$space_path_project_2d$curves
  stopifnot(identical(trajectory_identity(x$bundle, result$run$outputs$curves), expected))
  promotion <- wb_session_promote_current(x$bundle, result$session, outputs = "curves")
  stopifnot(all(promotion$promoted$status == "ok"))
  loaded <- wb_art_load(x$bundle, promotion$promoted$artifact_id[[1L]])
  stopifnot(identical(loaded$key, result$run$outputs$curves$key),
    identical(loaded$point, result$run$outputs$curves$point),
    identical(loaded$x, result$run$outputs$curves$x),
    identical(loaded$y, result$run$outputs$curves$y))
  wb_session_discard(result$session)
  TRUE
}

test_current_trajectory_segment_axis_and_atomic_retry_contract <- function() {
  x <- trajectory_fixture(); on.exit(trajectory_close(x), add = TRUE)
  cells <- x$cells[c(3L, 1L, 4L, 2L)]
  pseudotime <- wb_prim_cell_vector_family(rep("L1", 4L), cells, c(0, .4, .7, 1),
    meta = list(trajectory_fit_id = "finite_segment", engine = "slingshot"))
  inputs <- list(pseudotime = pseudotime, cell_ids = cells, lineage = "L1", segment_id = "finite_segment",
    segment_order = 1L, source_engine = "slingshot", min_cells = 1L)
  operation <- "scwbtrajectory::trajectory_segment_from_artifacts"
  failed <- wb_operation_pack_sdk_run(x$bundle, operation, inputs, fault = "after_first_terminal")
  stopifnot(!failed$ok, failed$unchanged, failed$staging_unchanged)
  good <- wb_session_run_op(wb_session_new(), x$bundle, operation, inputs = inputs)
  stopifnot(identical(good$run$outputs$pseudotime$cell_id, cells),
    identical(good$run$outputs$pseudotime$value, c(0, .4, .7, 1)),
    identical(good$run$outputs$membership$value, rep("finite_segment", 4L)),
    identical(good$run$outputs$membership$value_type, "categorical"))
  publication <- wb_session_promote_current(x$bundle, good$session,
    outputs = names(good$run$outputs))
  stopifnot(all(publication$promoted$status == "ok"))
  wb_session_discard(good$session)
  TRUE
}

test_current_trajectory_checkpoint_native_dependencies_contract <- function() {
  x <- trajectory_fixture(); on.exit(trajectory_close(x), add = TRUE)
  wb_cell_set_replace(x$bundle, "set:left", x$cells[1:4], source = "finite-checkpoint")
  wb_cell_set_replace(x$bundle, "set:right", x$cells[21:24], source = "finite-checkpoint")
  result <- wb_session_run_op(wb_session_new(), x$bundle,
    "scwbtrajectory::space_path_define", inputs = list(space = "latent",
      cell_ids = x$cells[c(1L, 3L, 21L, 23L)],
      checkpoint_sets = c("set:left", "set:right"), n_path_points = 8L,
      path_id_out = "partial_checkpoints", min_cells = 1L))
  promotion <- wb_session_promote_current(x$bundle, result$session, outputs = "path")
  stopifnot(all(promotion$promoted$status == "ok"))
  details <- wb_prov_run_details(x$bundle, result$run$run_id,
    promotion$provenance_snapshot_id)
  bindings <- details$entity_bindings
  for (id in c("set:left", "set:right")) stopifnot(any(
    bindings$direction == "input" & bindings$entity_kind == "cell_set" &
      bindings$entity_id == id & bindings$relationship_type == "CONSUMES" &
      bindings$source == "declared_native_dependency" &
      grepl("^[a-f0-9]{64}$", bindings$content_hash)))
  dependencies <- Filter(function(x) identical(x$kind, "cell_set"),
    details$run$inputs$registry_dependencies)
  stopifnot(length(dependencies) == 2L,
    setequal(vapply(dependencies, `[[`, "", "reference"), c("set:left", "set:right")),
    all(vapply(dependencies, function(x) identical(as.integer(x$count), 2L), logical(1))))
  wb_session_discard(result$session)
  TRUE
}
