# Run with tests/run_slingshot_focused_repairs.R against the installed candidate.
slingshot_repair_fixture <- function() {
  trajectory_activate_pack()
  root <- tempfile("slingshot-repair-")
  b <- wb_init_bundle(root)
  cells <- paste0("c", seq_len(36L))
  groups <- rep(c("root", "left", "right"), each = 12L)
  coords <- cbind(PC1 = rep(c(0, -2, 2), each = 12L) +
      rep(seq(-.2, .2, length.out = 12L), 3L),
    PC2 = rep(c(0, 2, 2), each = 12L) + sin(seq_len(36L) * .37) * .12,
    PC3 = rep(c(0, -1, 1), each = 12L) + cos(seq_len(36L) * .23) * .11)
  rownames(coords) <- cells
  # Deliberately retain a nonlexical order in both the source and matrix.
  order <- c(3:36, 1:2)
  cells <- cells[order]; groups <- groups[order]; coords <- coords[order, ]
  values <- rbind(g1 = seq_along(cells), g2 = sin(seq_along(cells)))
  colnames(values) <- cells
  wb_define_cells(b, cells)
  wb_add_space(b, "fit", coords)
  plot <- coords[, 1:2]; colnames(plot) <- c("x", "y")
  wb_add_space(b, "plot", plot)
  wb_attach_matrix(b, "RNA", Matrix::Matrix(values, sparse = TRUE),
    feature_type = "gene")
  list(root = root, bundle = b, cells = cells, groups = groups,
    coords = coords, values = values,
    cluster = wb_prim_cell_vector(setNames(groups, cells), "categorical"))
}

slingshot_repair_smooth <- function(b, model, session = wb_session_new())
  wb_session_run_op(session, b, "scwbtrajectory::trajectory_smooth",
    inputs = list(matrix = "RNA", model = model, features = c("g1", "g2"),
      n_bins = 5L, min_cells_per_bin = 1L, summary_fun = "mean",
      chunk_size = 1L, min_cells = 1L))

slingshot_repair_direct <- function(x, cells, start, end = NULL) {
  sce <- SingleCellExperiment::SingleCellExperiment(assays = list(dummy =
    matrix(0, nrow = 1L, ncol = length(cells))))
  colnames(sce) <- cells
  SingleCellExperiment::reducedDims(sce) <- S4Vectors::SimpleList(
    space = x$coords[cells, , drop = FALSE])
  slingshot::slingshot(sce,
    clusterLabels = factor(x$groups[match(cells, x$cells)]),
    reducedDim = "space", start.clus = start, end.clus = end,
    stretch = 2, reweight = TRUE, shrink = 1, maxit = 10L)
}

slingshot_repair_reference <- function(x, model) {
  pt <- slingshot::slingPseudotime(model)
  source <- list(engine = "slingshot", axis = do.call(rbind,
    lapply(seq_len(ncol(pt)), function(i) data.frame(
      lineage_id = paste0("L", i), cell_id = rownames(pt),
      pseudotime = as.numeric(pt[, i])))))
  rownames(source$axis) <- NULL
  getFromNamespace(".trajectory_s2_smooth_model", "scwbTrajectory")(
    x$values, source, x$cells, "RNA", n_bins = 5L,
    min_cells_per_bin = 1L, summary_fun = "mean")$outputs
}

slingshot_repair_check_family <- function(family, reference, cells) {
  for (i in seq_len(ncol(reference))) {
    keep <- is.finite(reference[, i])
    rows <- family$key == paste0("L", i)
    stopifnot(identical(as.character(family$cell_id[rows]), cells[keep]),
      isTRUE(all.equal(family$value[rows], unname(reference[keep, i]),
        tolerance = 1e-12)))
  }
}

slingshot_repair_descriptor <- function(model) {
  model$model_obj <- NULL
  model
}

test_slingshot_focused_public_lifecycle <- function() {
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
  fit <- function(id, start, end = NULL, exclude = NULL)
    wb_session_run_op(wb_session_new(), b, "scwbtrajectory::slingshot_fit",
      inputs = list(fit_space = "fit", clusters = cluster_ref,
        model_id_out = id, start.clus = start, end.clus = end,
        exclude_cells = exclude, min_cells = 1L))
  before <- trajectory_s3_state(b)
  for (invalid in list(NULL, "")) {
    rejected <- try(fit(invalid, "root"), silent = TRUE)
    stopifnot(inherits(rejected, "try-error"), identical(trajectory_s3_state(b), before))
  }
  # Release the single writer before staging the next independent fit.
  equivalent <- fit("equivalent_fit", "root", c("left", "right"), c("c1", "c2"))
  wb_session_discard(equivalent$session)
  a <- fit("endpoint_fit", "root", c("left", "right"), c("c1", "c2"))
  fitted_a <- x$cells[!x$cells %in% c("c1", "c2")]
  stopifnot(identical(a$run$outputs$model$fitted_cell_ids, fitted_a),
    identical(a$run$outputs$model$model_space_id, "endpoint_fit"),
    identical(a$run$params$model_id_out, "endpoint_fit"))
  stopifnot(!identical(equivalent$run$outputs$model$model_space_id,
      a$run$outputs$model$model_space_id),
    identical(equivalent$run$outputs$model$trajectory_fit_id,
      a$run$outputs$model$trajectory_fit_id),
    identical(equivalent$run$outputs$pseudotime, a$run$outputs$pseudotime),
    identical(equivalent$run$outputs$lineage_weights, a$run$outputs$lineage_weights))
  direct_a <- slingshot_repair_direct(x, fitted_a, "root", c("left", "right"))
  slingshot_repair_check_family(a$run$outputs$pseudotime,
    slingshot::slingPseudotime(direct_a), fitted_a)
  slingshot_repair_check_family(a$run$outputs$lineage_weights,
    slingshot::slingCurveWeights(direct_a), fitted_a)
  # Public completed-output reference, with no display projection required.
  smooth <- slingshot_repair_smooth(b, wb_ref_run(a$run$run_id, "model"), a$session)
  expected_a <- slingshot_repair_reference(x, direct_a)
  stopifnot(identical(smooth$run$outputs, expected_a),
    nrow(smooth$run$outputs$trend_table$table) > 0L,
    all(is.finite(smooth$run$outputs$trend_table$table$expr)))
  selectors <- c(lapply(names(a$run$outputs), function(n) wb_ref_run(a$run$run_id, n)),
    lapply(names(smooth$run$outputs), function(n) wb_ref_run(smooth$run$run_id, n)))
  pa <- wb_session_promote_current(b, smooth$session, outputs = selectors)
  stopifnot(nrow(pa$promoted) == 5L, all(pa$promoted$status == "ok"))
  aid <- pa$promoted$artifact_id[pa$promoted$output == "model"][[1L]]
  first <- wb_art_load(b, aid, expected_kind = "model_ref")
  first_bytes <- readBin(file.path(first$model_tree_root, first$model_primary_path),
    "raw", n = file.info(file.path(first$model_tree_root, first$model_primary_path))$size)
  wb_session_discard(smooth$session)
  z <- fit("root_only_fit", "left")
  stopifnot(identical(z$run$outputs$model$fitted_cell_ids, x$cells),
    !identical(z$run$outputs$model$model_space_id, first$model_space_id),
    !identical(z$run$outputs$model$trajectory_fit_id, a$run$outputs$model$trajectory_fit_id))
  pz <- wb_session_promote_current(b, z$session, outputs = names(z$run$outputs))
  stopifnot(nrow(pz$promoted) == 3L, all(pz$promoted$status == "ok"))
  zid <- pz$promoted$artifact_id[pz$promoted$output == "model"][[1L]]
  wb_session_discard(z$session)
  stopifnot(identical(slingshot_repair_descriptor(wb_art_load(b, aid)),
      slingshot_repair_descriptor(first)))
  direct_z <- slingshot_repair_direct(x, x$cells, "left")
  expected_z <- slingshot_repair_reference(x, direct_z)
  stopifnot(!identical(expected_a$trend_table$table, expected_z$trend_table$table))
  for (item in list(list(a, pa, aid, "endpoint_fit"), list(z, pz, zid, "root_only_fit"))) {
    details <- wb_prov_run_details(b, item[[1]]$run$run_id, item[[2]]$provenance_snapshot_id)
    stopifnot(identical(details$run$symbolic_inputs$clusters$artifact_id,
        cluster_ref$artifact_id),
      identical(details$outputs$artifact_id[details$outputs$output_name == "model"], item[[3]]),
      identical(details$run$params$model_id_out, item[[4]]),
      identical(details$run$run_id, item[[1]]$run$run_id))
    retained <- wb_art_load(b, item[[3]])
    stopifnot(identical(retained$in_space_id, "fit"),
      identical(retained$model_source_linkage$source_space_id, "fit"),
      identical(retained$model_space_id, item[[4]]))
  }
  stopifnot(wb_finalize_recipient_bundle(b)$ready)
  wb_close_bundle(b)
  b <- wb_open_bundle(x$root); x$bundle <- b
  stopifnot(wb_validate_bundle(x$root), identical(slingshot_repair_descriptor(wb_art_load(b, aid)),
      slingshot_repair_descriptor(first)))
  for (item in list(list(aid, expected_a, a), list(zid, expected_z, z))) {
    ref <- wb_ref_artifact(item[[1]], "model")
    reuse <- slingshot_repair_smooth(b, ref)
    stopifnot(identical(reuse$run$outputs, item[[2]]))
    # Retain the actual consumer with its selected model provenance.
    p <- wb_session_promote_current(b, reuse$session, outputs = names(reuse$run$outputs))
    details <- wb_prov_run_details(b, reuse$run$run_id, p$provenance_snapshot_id)
    stopifnot(all(p$promoted$status == "ok"),
      identical(details$run$symbolic_inputs$model$artifact_id, item[[1]]))
    wb_session_discard(reuse$session)
    weights <- wb_session_run_op(wb_session_new(), b,
      "scwbtrajectory::slingshot_lineage_weights", inputs = list(model = ref, min_cells = 1L))
    stopifnot(identical(weights$run$outputs$lineage_weights,
      item[[3]]$run$outputs$lineage_weights))
    wb_session_discard(weights$session)
    project <- wb_session_run_op(wb_session_new(), b,
      "scwbtrajectory::slingshot_project", inputs = list(model = ref,
        plot_space = "plot", approx_points = 10L, min_cells = 1L))
    stopifnot(length(project$run$outputs$curves$x) > 0L,
      all(is.finite(project$run$outputs$curves$x)),
      identical(project$run$outputs$curves$meta$trajectory_fit_id,
        item[[3]]$run$outputs$model$trajectory_fit_id))
    wb_session_discard(project$session)
  }
  # The first fit payload bytes and descriptor are unchanged by either fit/consumer.
  stopifnot(identical(readBin(file.path(first$model_tree_root, first$model_primary_path),
    "raw", n = length(first_bytes)), first_bytes))
  # The smoother still rejects tampering before publication.
  model_path <- file.path(first$model_tree_root, first$model_primary_path)
  mode <- file.info(model_path)$mode
  Sys.chmod(model_path, "0644")
  writeBin(c(first_bytes, as.raw(127)), model_path)
  state <- trajectory_s3_state(b)
  rejected <- try(slingshot_repair_smooth(b, wb_ref_artifact(aid, "model")), silent = TRUE)
  stopifnot(inherits(rejected, "try-error"), identical(trajectory_s3_state(b), state))
  writeBin(first_bytes, model_path); Sys.chmod(model_path, mode)
  stopifnot(identical(slingshot_repair_descriptor(wb_art_load(b, aid)),
      slingshot_repair_descriptor(first)), wb_finalize_recipient_bundle(b)$ready)
  wb_close_bundle(b); b <- wb_open_bundle(x$root); x$bundle <- b
  stopifnot(wb_validate_bundle(x$root), identical(slingshot_repair_descriptor(wb_art_load(b, aid)),
      slingshot_repair_descriptor(first)))
  cat("PUBLIC_LIFECYCLE_TWO_FITS_SELECTION_TAMPER_FINALIZE_REOPEN_PASS\n")
  # Strict public replay preserves explicit operational IDs and scientific outputs.
  for (snapshot in c(pa$provenance_snapshot_id, pz$provenance_snapshot_id)) {
    replay <- wb_prov_validate_replay(b, snapshot, profile = "strict")
    print(replay$summary)
    print(replay$per_run)
    print(replay$per_output[, c("output_name", "replay_equivalence_policy", "equivalence_verified")])
    stopifnot(replay$summary$valid, all(replay$per_output$equivalence_verified))
    wb_session_discard(replay$replay_session)
  }
  TRUE
}

test_slingshot_focused_model_axis <- function() {
  x <- slingshot_repair_fixture(); on.exit(trajectory_close(x), add = TRUE)
  model <- slingshot_repair_direct(x, x$cells, "root", c("left", "right"))
  path <- tempfile(fileext = ".rds"); on.exit(unlink(path), add = TRUE)
  fitted <- x$coords
  reader <- function() list(primary_path = "model.rds", fitted_source_space = fitted,
    runtime_private_path = function(entry) { stopifnot(entry == "model.rds"); path })
  extract <- getFromNamespace(".trajectory_s2_model_axis", "scwbTrajectory")
  saveRDS(model, path); sce_axis <- extract(reader)
  saveRDS(slingshot::SlingshotDataSet(model), path)
  stopifnot(identical(extract(reader), sce_axis),
    identical(unique(sce_axis$axis$cell_id), x$cells))
  saveRDS(model, path); fitted <- x$coords[rev(seq_len(nrow(x$coords))), ]
  rejected <- try(extract(reader), silent = TRUE)
  stopifnot(inherits(rejected, "try-error"), grepl("authenticated fitted axis", rejected))
  fitted <- x$coords
  saveRDS(SingleCellExperiment::SingleCellExperiment(), path)
  stopifnot(inherits(try(extract(reader), silent = TRUE), "try-error"))
  saveRDS(list(pseudotime = sce_axis$axis), path)
  stopifnot(inherits(try(extract(reader), silent = TRUE), "try-error"))
  TRUE
}


# Identity uses Slingshot's existing scientific representation, with exact
# ordered axes/lineages; permutations are not silently treated as equivalent.
test_slingshot_focused_scientific_identity <- function() {
  x <- slingshot_repair_fixture(); on.exit(trajectory_close(x), add = TRUE)
  first <- slingshot_repair_direct(x, x$cells, "root", c("left", "right"))
  second <- slingshot_repair_direct(x, x$cells, "root", c("left", "right"))
  identity <- getFromNamespace(".trajectory_slingshot_fit_id", "scwbTrajectory")
  bytes <- getFromNamespace(".trajectory_slingshot_model_bytes", "scwbTrajectory")
  scientific <- slingshot::SlingshotDataSet(first)
  id <- identity(first)
  stopifnot(startsWith(id, "trajfit_slingshot_v2_"),
    !identical(bytes(first), bytes(second)),
    identical(id, identity(second)), identical(id, identity(scientific)),
    isTRUE(all.equal(slingshot::slingPseudotime(first),
      slingshot::slingPseudotime(second), tolerance = 0)),
    isTRUE(all.equal(slingshot::slingCurveWeights(first),
      slingshot::slingCurveWeights(second), tolerance = 0)))
  # Change each scientific component independently; do not filter model fields.
  variants <- list(
    pseudotime = function(m) { m@curves[[1L]]$lambda[1L] <-
        m@curves[[1L]]$lambda[1L] + .01; m },
    weight = function(m) { m@curves[[1L]]$w[1L] <- .5; m },
    coordinates = function(m) { m@reducedDim[1L, 1L] <-
        m@reducedDim[1L, 1L] + .01; m },
    cell_order = function(m) { m@reducedDim <-
        m@reducedDim[rev(seq_len(nrow(m@reducedDim))), , drop = FALSE]; m },
    cell_label = function(m) { rownames(m@reducedDim)[1L] <- "changed_cell"; m },
    cluster_label = function(m) { colnames(m@clusterLabels)[1L] <- "changed_cluster"; m },
    adjacency = function(m) { m@adjacency[1L, 2L] <-
        m@adjacency[1L, 2L] + .01; m },
    fitting_choice = function(m) { m@slingParams$maxit <- m@slingParams$maxit + 1L; m },
    lineage_order = function(m) { m@lineages <- rev(m@lineages);
        m@curves <- rev(m@curves); m },
    lineage_label = function(m) { names(m@lineages)[1L] <- "changed_lineage"; m })
  for (name in names(variants)) {
    stopifnot(!identical(id, identity(variants[[name]](scientific))))
    cat("SCIENTIFIC_IDENTITY_CHANGE_DETECTED", name, "\n")
  }
  TRUE
}
