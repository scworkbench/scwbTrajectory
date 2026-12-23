test_current_trajectory_complete_scientific_surface_contract <- function() {
  trajectory_activate_pack()
  actual <- jsonlite::read_json(system.file("scworkbench", "operation-pack.json",
    package = "scwbTrajectory"), simplifyVector = FALSE)
  expected <- jsonlite::read_json(file.path(test_dir, "fixtures",
    "trajectory_scientific_surface_original_26.json"), simplifyVector = FALSE)
  stopifnot(identical(actual$schema_version, "scworkbench.operation_pack.current"),
    identical(actual$package$version, "0.1.13"),
    identical(digest::digest(file = system.file("scworkbench", "operation-pack.json",
      package = "scwbTrajectory"), algo = "sha256"),
      "08d5b0a8e28965acaedcb114af3d75a3dd2f23424963f272e20bbe47b96ce5e0"))
  pseudotime <- wb_op_interface("scwbtrajectory::trajectory_segment_from_artifacts")$inputs$pseudotime
  stopifnot(identical(pseudotime$kind, "cell_vector_family"),
    identical(pseudotime$vector_selection$role, "pseudotime"),
    identical(pseudotime$vector_selection$value_kind, "continuous"))
  projection <- wb_op_interface("scwbtrajectory::space_path_apply")$inputs$projection_summary$table_contract
  family <- wb_op_interface("scwbtrajectory::cell_vector_family_member")$inputs$family$vector_contract
  stopifnot(identical(projection$type, "peakvi_project_summary"),
    identical(projection$columns$transformation, "character"),
    identical(projection$columns$n_latent, "numeric"),
    identical(projection$columns$n_query_cells, "numeric"),
    identical(family$role, "any"),
    identical(unlist(family$value_kinds, use.names = FALSE), "continuous"))
  roles <- function(name) wb_op_interface(paste0("scwbtrajectory::", name))$scientific_arguments
  for (slot in list(roles("trajectory_segment_join")$segments,
                    roles("trajectory_segment_path_join")$paths)) {
    stopifnot(isTRUE(slot$required), identical(slot$role, "reference_collection"),
      isTRUE(slot$collection$minimum_items == 2L), isTRUE(slot$collection$maximum_items == 64L))
  }
  path <- roles("trajectory_space_path_segment")
  stopifnot(isTRUE(path$start_endpoint$exclusive), isTRUE(path$end_endpoint$exclusive))
  cp <- wb_op_interface("scwbtrajectory::trajectory_single_changepoint_regions")
  sling <- wb_op_interface("scwbtrajectory::slingshot_fit")
  stopifnot(all(c("ruptures", "Window", "L1") %in% cp$intent),
    all(c("getLineages", "getCurves", "simultaneous principal curves") %in% sling$intent),
    any(vapply(sling$params, function(p) p$name == "seed", logical(1))))
  windows <- Filter(function(p) p$name == "region_windows", cp$params)[[1L]]
  stopifnot(is.null(cp$scientific_arguments$region_windows),
    identical(unlist(windows$schema$items$properties$direction$enum), c("up", "down")),
    grepl("zero-based half-open ranks [rank_start, rank_end)", windows$help, fixed = TRUE),
    grepl("whole axis in both directions", windows$help, fixed = TRUE))
  # Keep the original operation identities and require the later additions.
  original <- vapply(expected$operations, `[[`, "", "name")
  current <- vapply(actual$operations, `[[`, "", "name")
  added <- c("slingshot_adopt", "slingshot_lineages", "trajectory_order", "cell_vector_family_member", "space_path_apply",
    "trajectory_geneset_scores",
    "trajectory_occupancy", "trajectory_preranked_gsea",
    "trajectory_pseudotime_from_cell_vector", "trajectory_signal_intervals",
    "trajectory_signal_regions", "trajectory_density_intervals", "trajectory_transition_compare")
  stopifnot(!anyDuplicated(current), setequal(current, c(original, added)))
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
  # The full recipient owner must recognize actual declared native facts and
  # still reject an extra binding with no matching invocation source.
  stopifnot(wb_finalize_recipient_bundle(x$bundle)$ready)
  wb_close_bundle(x$bundle)
  report <- wb_bundle_validation_report(x$root, "recipient")
  stopifnot(report$ok, nrow(report$diagnostics) == 0L,
    nrow(report$skipped_checks) == 0L,
    identical(report$pre_validation_fingerprint, report$post_validation_fingerprint))
  x$bundle <- wb_open_bundle(x$root)
  inserted <- DBI::dbExecute(x$bundle$con, paste0(
    "INSERT INTO prov_run_entity_bindings(snapshot_id,commit_id,run_id,direction,binding_name,",
    "entity_kind,entity_id,relationship_type,path,content_hash,content_identity_scheme,source,",
    "resolution_json,source_membership_sha256,source_membership_identity_scheme,source_member_count,",
    "effective_membership_sha256,effective_membership_identity_scheme,effective_member_count) SELECT snapshot_id,commit_id,run_id,direction,",
    "'declared_dependency.fabricated.cell_set.set:left',entity_kind,entity_id,",
    "relationship_type,path,content_hash,content_identity_scheme,source,resolution_json,",
    "source_membership_sha256,source_membership_identity_scheme,source_member_count,",
    "effective_membership_sha256,effective_membership_identity_scheme,effective_member_count ",
    "FROM prov_run_entity_bindings WHERE entity_kind='cell_set' AND entity_id='set:left' LIMIT 1;"))
  stopifnot(inserted == 1L, wb_finalize_recipient_bundle(x$bundle)$ready)
  wb_close_bundle(x$bundle)
  rejected <- wb_bundle_validation_report(x$root, "recipient")
  stopifnot(!rejected$ok, any(rejected$diagnostics$code ==
    "RUN_NAMED_CELL_SET_BINDING_FABRICATED"),
    identical(rejected$pre_validation_fingerprint, rejected$post_validation_fingerprint))
  TRUE
}

test_current_bridge_optional_paths <- function() {
  x <- trajectory_fixture()
  on.exit(trajectory_close(x))
  b <- x$bundle
  wb_cell_set_replace(b, "set:left", x$cells[1:4], source = "bridge")
  wb_cell_set_replace(b, "set:right", x$cells[21:24], source = "bridge")
  scores <- wb_prim_cell_vector_family(rep(c("progress", "distance",
    "nearest_segment", "nearest_anchor"), each = 24L), rep(x$cells, 4L),
    c(seq(0, 1, length.out = 24), rep(.05, 24), rep(1, 48)), "continuous")
  curve <- function(offset = 0) wb_prim_path_2d_family(rep("route", 3L), 1:3,
    c(0, .5, 1) + offset, c(1, 0, -1))
  run <- function(...) {
    extra <- list(...)
    args <- list(path_scores = scores, segment_id = "bridge",
                 distance_threshold = .1, min_cells = 1L)
    if (length(extra)) args <- c(args, extra, list(display_space_id = "plot",
      start_endpoint = "set:left", end_endpoint = "set:right", endpoint_qc_action = "none"))
    r <- wb_session_run_op(wb_session_new(), b,
      "scwbtrajectory::trajectory_space_path_segment", inputs = args)
    on.exit(wb_session_discard(r$session))
    r$run$outputs
  }
  plain <- run()
  original <- run(path = curve())
  display <- run(display_path = curve())
  both <- run(path = curve(), display_path = curve())
  stopifnot(nrow(plain$display_endpoint_qc$table) == 0L,
    nrow(both$display_endpoint_qc$table) == 2L,
    identical(original$display_endpoint_qc$table, both$display_endpoint_qc$table),
    identical(display$display_endpoint_qc$table, both$display_endpoint_qc$table),
    identical(plain$pseudotime$value, both$pseudotime$value))
  conflict <- tryCatch(run(path = curve(), display_path = curve(1)), error = identity)
  stopifnot(inherits(conflict, "error"), grepl("Conflicting path", conditionMessage(conflict)))
  TRUE
}
