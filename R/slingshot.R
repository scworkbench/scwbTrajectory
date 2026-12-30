.trajectory_slingshot_packages <- function() {
  for (package in c("SingleCellExperiment", "S4Vectors", "slingshot"))
    .trajectory_assert(requireNamespace(package, quietly = TRUE),
      paste0("Slingshot operation requires package '", package, "'."))
}

.trajectory_slingshot_fit_input <- function(space, clusters, cells, params) {
  .trajectory_kind(clusters, "cell_vector")
  coordinates <- .trajectory_space_matrix(space)
  cells <- as.character(cells)
  .trajectory_assert(length(cells) > 0L && !anyDuplicated(cells) &&
      all(cells %in% rownames(coordinates)),
    "Fitted cells must be a unique ordered subset of the authenticated space.")
  labels <- stats::setNames(as.character(clusters$value),
    as.character(clusters$cell_id))
  .trajectory_assert(!anyNA(labels[cells]),
    "Clusters are missing for selected fit cells.")
  exclude_cells <- as.character(params$exclude_cells %||% character())
  include_clusters <- as.character(params$include_clusters %||% character())
  exclude_clusters <- as.character(params$exclude_clusters %||% character())
  if (length(exclude_cells)) cells <- cells[!cells %in% exclude_cells]
  if (length(include_clusters)) cells <- cells[labels[cells] %in%
    include_clusters]
  if (length(exclude_clusters)) cells <- cells[!labels[cells] %in%
    exclude_clusters]
  .trajectory_assert(length(cells) >= 10L,
    "Too few cells after Slingshot filtering (need >= 10).")
  selected <- coordinates[match(cells, rownames(coordinates)), ,
    drop = FALSE]
  cluster <- factor(unname(labels[cells]))
  present <- sort(unique(as.character(cluster)))
  start <- as.character(params[["start.clus"]] %||% character())
  end <- as.character(params[["end.clus"]] %||% character())
  .trajectory_assert(length(start) <= 1L && all(start %in% present),
    "start.clus is absent after filtering.")
  .trajectory_assert(all(end %in% present),
    "end.clus is absent after filtering.")
  list(values = selected, cells = cells, clusters = cluster,
    source_count = length(as.character(space$cell_id %||%
      rownames(coordinates))))
}

.trajectory_slingshot_fit <- function(prepared, params) {
  .trajectory_slingshot_packages()
  sce <- SingleCellExperiment::SingleCellExperiment(assays = list(dummy =
    matrix(0, nrow = 1L, ncol = length(prepared$cells))))
  colnames(sce) <- prepared$cells
  SingleCellExperiment::reducedDims(sce) <- S4Vectors::SimpleList(
    space = prepared$values)
  arguments <- list(sce, clusterLabels = prepared$clusters,
    reducedDim = "space", start.clus = params[["start.clus"]] %||% NULL,
    end.clus = params[["end.clus"]] %||% NULL,
    stretch = as.numeric(params$stretch %||% 2),
    reweight = isTRUE(params$reweight %||% TRUE),
    shrink = as.numeric(params$shrink %||% 1),
    maxit = as.integer(params$maxit %||% 10))
  omega <- params[["omega"]]
  omega_distance <- params[["omega_distance"]]
  .trajectory_assert(is.null(omega) || is.null(omega_distance),
    "Supply either omega or omega_distance.")
  arguments$omega <- omega_distance %||% omega
  arguments$omega_scale <- params[["omega_scale"]]
  seed <- params[["seed"]]
  if (is.null(seed)) return(do.call(slingshot::slingshot, arguments))
  .trajectory_assert(is.numeric(seed) && length(seed) == 1L &&
    is.finite(seed) && seed >= 0 && seed <= .Machine$integer.max &&
    seed == floor(seed), "seed must be an integer from 0 to 2147483647.")
  .trajectory_regions_with_seed(as.integer(seed),
    do.call(slingshot::slingshot, arguments),
    kind = "Mersenne-Twister", normal.kind = "Inversion", sample.kind = "Rejection")
}

.trajectory_slingshot_family <- function(model, accessor, fit_id,
    fit_space_id, family_kind, semantics) {
  values <- as.matrix(accessor(model))
  cells <- rownames(values)
  .trajectory_assert(nrow(values) > 0L && ncol(values) > 0L &&
      !is.null(cells) && !anyDuplicated(cells),
    "Slingshot family has no unique fitted cell axis.")
  keys <- paste0("L", seq_len(ncol(values)))
  retained <- lapply(seq_len(ncol(values)), function(i) {
    index <- which(!is.na(values[, i]))
    list(key = rep(keys[[i]], length(index)), cell_id = cells[index],
      value = as.numeric(values[index, i]))
  })
  key <- unlist(lapply(retained, `[[`, "key"), use.names = FALSE)
  cell_id <- unlist(lapply(retained, `[[`, "cell_id"), use.names = FALSE)
  value <- unlist(lapply(retained, `[[`, "value"), use.names = FALSE)
  .trajectory_assert(length(value) > 0L && all(is.finite(value)),
    "Slingshot family contains no finite values.")
  if (identical(family_kind, "trajectory_membership_weight")) {
    .trajectory_assert(all(value >= -1e-8 & value <= 1 + 1e-8),
      "Slingshot lineage weights must lie in [0, 1].")
    value <- pmax(0, pmin(1, value))
  }
  scworkbench::wb_prim_cell_vector_family(key, cell_id, value,
    value_type = "continuous", meta = list(trajectory_fit_id = fit_id,
      engine = "slingshot", fit_space_id = fit_space_id,
      n_lineages = as.integer(ncol(values)), family_kind = family_kind,
      value_semantics = semantics))
}

.trajectory_slingshot_sparse_layout <- function(writers, output, family) {
  keys <- unique(as.character(family$key))
  cells <- lapply(keys, function(key) as.character(family$cell_id[
    family$key == key]))
  writers$declare_sparse_cell_family_layout(output, keys, cells)
}

.trajectory_slingshot_curves <- function(model, fit_id = NULL,
    fit_space_id = NULL, semantics = NULL, maximum_points = NULL) {
  curves <- slingshot::slingCurves(model)
  .trajectory_assert(length(curves) > 0L,
    "Slingshot model has no fitted lineage curves.")
  rows <- lapply(seq_along(curves), function(i) {
    coords <- as.matrix(curves[[i]]$s)
    .trajectory_assert(nrow(coords) > 0L && ncol(coords) >= 2L &&
        all(is.finite(coords[, 1:2, drop = FALSE])),
      "Slingshot curve is not finite and two-dimensional.")
    if (!is.null(maximum_points) && is.finite(maximum_points) &&
        maximum_points > 0L && nrow(coords) > maximum_points)
      coords <- coords[unique(round(seq.int(1L, nrow(coords),
        length.out = maximum_points))), , drop = FALSE]
    data.frame(key = paste0("L", i), point = seq_len(nrow(coords)),
      x = as.numeric(coords[, 1L]), y = as.numeric(coords[, 2L]))
  })
  rows <- do.call(rbind, rows)
  meta <- if (is.null(fit_id)) list() else list(
    trajectory_fit_id = fit_id, engine = "slingshot",
    fit_space_id = fit_space_id,
    n_lineages = as.integer(length(curves)),
    family_kind = "trajectory_curve_2d", value_semantics = semantics)
  scworkbench::wb_prim_path_2d_family(rows$key, rows$point, rows$x,
    rows$y, meta = meta)
}

.trajectory_slingshot_model_bytes <- function(model) serialize(model, NULL,
  version = 3L)

.trajectory_slingshot_read_model <- function(reader) {
  primary <- reader$primary_path
  .trajectory_assert(identical(primary, "model.rds"),
    "Authenticated Slingshot model primary entry changed.")
  model <- unserialize(reader$read_bytes(primary))
  .trajectory_assert(inherits(model, "SingleCellExperiment") ||
      inherits(model, "SlingshotDataSet"),
    "Authenticated Slingshot model has an unsupported R object type.")
  model
}

# Slingshot's scientific container retains reduced dimensions, cluster labels,
# ordered lineages, adjacency, curves (including lambda/weights), and parameters.
# Hash that existing representation, not the SCE's serialized igraph identity.
# The native SCE remains untouched and its complete bytes stay authenticated by
# the model tree. v2 deliberately does not alias historical byte-derived IDs.
.trajectory_slingshot_fit_id <- function(model) paste0("trajfit_slingshot_v2_",
  substr(digest::digest(list(
    schema = "scwbTrajectory.slingshot.scientific_fit.v2",
    fit = slingshot::SlingshotDataSet(model)),
    algo = "sha256", serialize = TRUE), 1L, 20L))

.run_slingshot <- function(readers, writers, params, context) {
  fit <- .trajectory_slingshot_fit_input(readers$space_2d(),
    readers$clusters(), context$effective_cells, params)
  model <- .trajectory_slingshot_fit(fit, params)
  pseudotime <- .trajectory_slingshot_family(model,
    slingshot::slingPseudotime, "", as.character(context$input_ids$space_2d),
    "trajectory_pseudotime", "lineage_specific_pseudotime")
  curves <- .trajectory_slingshot_curves(model)
  .trajectory_slingshot_sparse_layout(writers, "pseudotime", pseudotime)
  writers$write_terminal_primitive("pseudotime", pseudotime)
  writers$write_path_2d_family("curves", curves)
  invisible(list(status = "ok"))
}

.run_slingshot_fit <- function(readers, writers, params, context) {
  space <- readers$fit_space()
  fit <- .trajectory_slingshot_fit_input(space, readers$clusters(),
    context$effective_cells, params)
  writers$declare_derived_fitted_axis(fit$cells)
  model <- .trajectory_slingshot_fit(fit, params)
  bytes <- .trajectory_slingshot_model_bytes(model)
  fit_id <- .trajectory_slingshot_fit_id(model)
  fit_space_id <- as.character(context$input_ids$fit_space)[1L]
  pseudotime <- .trajectory_slingshot_family(model,
    slingshot::slingPseudotime, fit_id, fit_space_id,
    "trajectory_pseudotime", "lineage_specific_pseudotime")
  weights <- .trajectory_slingshot_family(model,
    slingshot::slingCurveWeights, fit_id, fit_space_id,
    "trajectory_membership_weight", "lineage_membership_weight")
  writers$write_terminal_primitive("pseudotime", pseudotime)
  writers$write_terminal_primitive("lineage_weights", weights)
  tree <- writers$open_model_tree("model")
  writeBin(bytes, tree$path(tree$primary_path))
  # Operational fit identity is explicit and replayable; the scientific
  # trajectory_fit_id above continues to identify the scientific fit family.
  reference <- scworkbench::wb_prim_model_ref(params$model_id_out, fit_space_id,
    engine = "slingshot")
  reference$model_type <- "slingshot"
  reference$trajectory_fit_id <- fit_id
  reference$cells <- fit$cells
  reference$n_lineages <- length(unique(pseudotime$key))
  reference$fit_space_id <- fit_space_id
  reference$meta <- list(trajectory_fit_id = fit_id, n_lineages = reference$n_lineages)
  tree$finish(reference)
  invisible(list(status = "ok"))
}

.run_slingshot_lineage_weights <- function(readers, writers, params,
    context) {
  verified <- readers$fitted_model()
  model <- .trajectory_slingshot_read_model(verified)
  fit_space_id <- as.character(verified$source_space_id)[1L]
  .trajectory_assert(length(fit_space_id) == 1L && !is.na(fit_space_id) &&
      nzchar(fit_space_id),
    "Authenticated Slingshot model source-space ID is unavailable.")
  weights <- .trajectory_slingshot_family(model,
    slingshot::slingCurveWeights, .trajectory_slingshot_fit_id(model),
    fit_space_id, "trajectory_membership_weight",
    "lineage_membership_weight")
  .trajectory_slingshot_sparse_layout(writers, "lineage_weights", weights)
  writers$write_terminal_primitive("lineage_weights", weights)
  invisible(list(status = "ok"))
}

.run_slingshot_project <- function(readers, writers, params, context) {
  verified <- readers$fitted_model()
  model <- .trajectory_slingshot_read_model(verified)
  fitted_cells <- rownames(slingshot::slingPseudotime(model))
  display <- .trajectory_space_matrix(readers$plot_space())
  index <- match(fitted_cells, rownames(display))
  .trajectory_assert(!anyNA(index) && ncol(display) == 2L,
    "Display space is not two-dimensional or lacks fitted cells.")
  display <- display[index, , drop = FALSE]
  projected <- slingshot::embedCurves(model, display,
    stretch = params$stretch %||% NULL,
    shrink = params$shrink %||% NULL,
    approx_points = as.integer(params$approx_points %||% 200L))
  fit_space_id <- as.character(verified$source_space_id)[1L]
  .trajectory_assert(length(fit_space_id) == 1L && !is.na(fit_space_id) &&
      nzchar(fit_space_id),
    "Authenticated Slingshot model source-space ID is unavailable.")
  curves <- .trajectory_slingshot_curves(projected,
    .trajectory_slingshot_fit_id(model),
    fit_space_id,
    "projected_lineage_curve",
    as.integer(params$approx_points %||% 200L))
  writers$write_path_2d_family("curves", curves)
  invisible(list(status = "ok"))
}

.trajectory_slingshot_lineages <- function(model, fit_space_id) {
  paths <- slingshot::slingLineages(model)
  .trajectory_assert(length(paths) > 0L && all(lengths(paths) > 0L),
    "Slingshot model contains missing lineage paths.")
  # Retain native order. The fit's vector families also use L + column index.
  rows <- do.call(rbind, lapply(seq_along(paths), function(i) {
    labels <- as.character(paths[[i]])
    .trajectory_assert(!anyNA(labels) && all(nzchar(labels)),
      "Slingshot path contains a missing cluster identifier.")
    data.frame(lineage = paste0("L", i), position = seq_along(labels),
      cluster = labels, stringsAsFactors = FALSE)
  }))
  scworkbench::wb_prim_obs_table(rows, "slingshot_lineages", "lineage_position",
    list(engine = "slingshot", trajectory_fit_id = .trajectory_slingshot_fit_id(model),
      fit_space_id = fit_space_id, n_lineages = length(paths)))
}

.run_slingshot_lineages <- function(readers, writers, params, context) {
  verified <- readers$fitted_model()
  model <- .trajectory_slingshot_read_model(verified)
  paths <- .trajectory_slingshot_lineages(model, verified$source_space_id)
  writers$write_terminal_primitive("lineages", paths)
  invisible(list(status = "ok"))
}
