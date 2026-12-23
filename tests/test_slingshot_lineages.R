test_slingshot_lineages <- function() {
  x <- slingshot_repair_fixture()
  on.exit(trajectory_close(x), add = TRUE)
  b <- x$bundle
  wb_attach_metadata(b, data.frame(cell_id = x$cells, cluster = x$groups))
  clusters <- wb_session_run_op(wb_session_new(), b, "metadata_cell_vector",
    inputs = list(source_column = "cluster", vector_name = "fit_clusters",
      value_type = "categorical", min_cells = 1L))
  pc <- wb_session_promote_current(b, clusters$session, outputs = "vector")
  cluster_ref <- wb_ref_artifact(pc$promoted$artifact_id[[1L]], "vector")
  wb_session_discard(clusters$session)
  cells <- x$cells[!x$cells %in% c("c1", "c2")]
  fit <- wb_session_run_op(wb_session_new(), b, "scwbtrajectory::slingshot_fit",
    inputs = list(fit_space = "fit", clusters = cluster_ref, cell_ids = cells,
      start.clus = "root", end.clus = c("left", "right"),
      model_id_out = "branches", seed = 4L, min_cells = 1L))
  stopifnot(identical(as.integer(fit$run$params$seed), 4L))
  paths <- function(model, s = wb_session_new()) wb_session_run_op(s, b,
    "scwbtrajectory::slingshot_lineages", inputs = list(model = model, min_cells = 1L))
  staged <- paths(wb_ref_run(fit$run$run_id, "model"), fit$session)
  out <- staged$run$outputs$lineages
  direct <- slingshot_repair_direct(x, cells, "root", c("left", "right"))
  native <- slingshot::slingLineages(direct)
  stopifnot(length(native) == 2L, identical(fit$run$outputs$model$fitted_cell_ids, cells),
    identical(out$meta$trajectory_fit_id, fit$run$outputs$model$trajectory_fit_id),
    identical(unique(out$table$lineage), c("L1","L2")))
  for (i in seq_along(native)) {
    rows <- out$table[out$table$lineage == paste0("L",i), ]
    stopifnot(identical(rows$position, seq_along(native[[i]])),
      identical(rows$cluster, as.character(native[[i]])))
  }
  slingshot_repair_check_family(fit$run$outputs$pseudotime,
    slingshot::slingPseudotime(direct), cells)
  slingshot_repair_check_family(fit$run$outputs$lineage_weights,
    slingshot::slingCurveWeights(direct), cells)
  kept <- wb_session_promote_current(b, staged$session, outputs = list(
    wb_ref_run(fit$run$run_id, "model"), wb_ref_run(staged$run$run_id, "lineages")))
  refs <- kept$promoted
  stopifnot(all(refs$status == "ok"))
  mid <- refs$artifact_id[refs$output == "model"][[1L]]
  tid <- refs$artifact_id[refs$output == "lineages"][[1L]]
  wb_session_discard(staged$session)
  wb_close_bundle(b)
  b <- wb_open_bundle(x$root)
  x$bundle <- b
  stored <- wb_art_load(b, tid)
  stopifnot(identical(stored$table, out$table))
  again <- paths(wb_ref_artifact(mid, "model"))
  stopifnot(identical(again$run$outputs$lineages$table, out$table))
  retained <- wb_session_promote_current(b, again$session, outputs = "lineages")
  wb_session_discard(again$session)
  # Refit and extract together. Reopening just the model does not exercise
  # replay of the explicitly restricted cell population.
  joint <- wb_prov_validate_replay(b, kept$provenance_snapshot_id,
    profile = "strict", strict = TRUE)
  stopifnot(isTRUE(joint$summary$valid), all(joint$per_output$output_match))
  refit <- joint$replay_session$runs[[joint$per_run$replay_run_id[[1L]]]]
  stopifnot(identical(refit$outputs$model$fitted_cell_ids, cells),
    identical(as.integer(refit$params$seed), 4L))
  wb_session_discard(joint$replay_session)
  replay <- wb_prov_validate_replay(b, retained$provenance_snapshot_id, profile = "strict", strict = TRUE)
  if (!isTRUE(replay$summary$valid)) print(replay$per_output)
  stopifnot(isTRUE(replay$summary$valid), all(replay$per_output$output_match))
  wb_session_discard(replay$replay_session)
  TRUE
}
