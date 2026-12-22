# The client registers the complete capture. Inspect only the documented
# Seurat misc component, never search arbitrary fields for candidate fits.
.plan_slingshot <- function(view, spaces) {
  if (!inherits(view, "Seurat")) return(list())
  misc <- methods::slot(view, "misc")
  if (!"slingshot" %in% names(misc)) return(list())
  .trajectory_slingshot_packages()
  root <- c("misc", "slingshot")
  fits <- misc[["slingshot"]]
  paths <- list(root)
  if (is.list(fits)) {
    if (!length(fits)) return(list())
    .trajectory_assert(!is.null(names(fits)) && !anyNA(names(fits)) &&
      all(nzchar(names(fits))) && !anyDuplicated(names(fits)),
      "Slingshot fits require unique names.")
    paths <- lapply(names(fits), function(key) c(root, key))
  } else fits <- list(fits)
  plans <- lapply(seq_along(fits), function(i) {
    matches <- list()
    failures <- character()
    for (id in names(spaces)) {
      error <- tryCatch({
        .check_slingshot(fits[[i]], spaces[[id]]())
        NULL
      }, error = conditionMessage)
      if (is.null(error)) matches[[length(matches) + 1L]] <- list(
        path = paths[[i]], space = id, dims = 1:2, unmet = character())
      else failures <- c(failures, paste(id, error))
    }
    if (length(matches)) return(matches)
    list(list(path = paths[[i]], unmet = c("No matching Slingshot space", failures)))
  })
  do.call(c, plans)
}

.slingshot_tolerance <- 1e-8

.check_slingshot <- function(model, target) {
  .trajectory_assert(inherits(model, "SlingshotDataSet"),
    "Expected a SlingshotDataSet.")
  coords <- as.matrix(methods::slot(model, "reducedDim"))
  cells <- rownames(coords)
  .trajectory_assert(length(cells) > 0L && !anyNA(cells) &&
    all(nzchar(cells)) && !anyDuplicated(cells) &&
    identical(cells, target$cell_id) && identical(cells, rownames(target$values)),
    "Slingshot fitted cell order differs from the complete target axis.")
  .trajectory_assert(ncol(coords) == 2L && identical(dim(coords), dim(target$values)) &&
    all(is.finite(coords)) && all(is.finite(target$values)),
    "Slingshot requires finite two-dimensional coordinates.")
  difference <- max(abs(target$values - coords))
  .trajectory_assert(difference <= .slingshot_tolerance,
    "Slingshot coordinates differ from the target.")
  pt <- slingshot::slingPseudotime(model)
  weights <- slingshot::slingCurveWeights(model)
  curves <- slingshot::slingCurves(model)
  n <- ncol(pt)
  .trajectory_assert(n > 0L && ncol(weights) == n && length(curves) == n &&
    length(slingshot::slingLineages(model)) == n,
    "Inconsistent Slingshot lineage counts.")
  .trajectory_assert(identical(rownames(pt), cells) && identical(rownames(weights), cells),
    "Slingshot families disagree on fitted cell order.")
  .trajectory_assert(all(vapply(curves, function(curve) {
    xy <- as.matrix(curve$s)
    nrow(xy) > 0L && ncol(xy) == 2L && all(is.finite(xy))
  }, logical(1))), "Slingshot requires finite two-dimensional curves.")
  list(cells = cells, difference = difference, n = n)
}

.prepare_slingshot <- function(object, target) {
  .trajectory_assert(identical(target$dims, 1:2), "Invalid Slingshot dimensions.")
  fit <- .check_slingshot(object, target)
  list(cells = fit$cells, entries = list(model.rds = .trajectory_slingshot_model_bytes(object)))
}

# Preserve the legacy trajectory_fit identifier's length-framed UTF-8 bytes.
.slingshot_adoption_id <- function(source, object, space) {
  parts <- lapply(enc2utf8(c(source, object, space)), function(value) {
    bytes <- charToRaw(value)
    c(charToRaw(sprintf("%016x", length(bytes))), as.raw(0), bytes)
  })
  framed <- c(charToRaw("identifier:trajectory_fit"), as.raw(0), unlist(parts))
  paste0("trajectory_fit:sha256:", digest::digest(framed, algo = "sha256", serialize = FALSE))
}

.run_slingshot_adopt <- function(readers, writers, params, context) {
  target <- readers$source()
  prepared <- readers$prepared()
  bytes <- prepared$read_entry(prepared$primary_path)
  model <- unserialize(bytes)
  fit <- .check_slingshot(model, target)
  space <- as.character(context$input_ids$source)[1L]
  source <- prepared$source_sha256
  .trajectory_assert(length(source) == 1L && grepl("^[0-9a-f]{64}$", source) &&
    length(prepared$source_id) == 1L && nzchar(prepared$source_id),
    "Authenticated Slingshot source identity unavailable.")
  object <- digest::digest(model, algo = "sha256", serialize = TRUE)
  id <- .slingshot_adoption_id(source, object, space)
  writers$declare_derived_fitted_axis(fit$cells)
  pt <- .trajectory_slingshot_family(model, slingshot::slingPseudotime, id,
    space, "trajectory_pseudotime", "lineage_specific_pseudotime")
  weights <- .trajectory_slingshot_family(model, slingshot::slingCurveWeights,
    id, space, "trajectory_membership_weight", "lineage_membership_weight")
  weights$meta$range <- c(0, 1)
  weights$meta$promoted <- FALSE
  writers$write_terminal_primitive("pseudotime", pt)
  writers$write_terminal_primitive("lineage_weights", weights)
  writers$write_path_2d_family("curves", .trajectory_slingshot_curves(model,
    id, space, "source_derived_lineage_curve"))
  summary <- data.frame(source_id = prepared$source_id, source_sha256 = source,
    source_object_sha256 = object, trajectory_fit_id = id, fit_space_id = space,
    n_cells = length(fit$cells), n_lineages = fit$n, coordinate_match_required = TRUE,
    coordinate_match_max_abs_difference = fit$difference,
    upstream_execution = "external", scworkbench_refit_performed = FALSE)
  writers$write_terminal_primitive("adoption_summary", scworkbench::wb_prim_obs_table(
    summary, "slingshot_adoption_summary", "trajectory_fit", list(
      trajectory_fit_id = id, engine = "slingshot", source_derived = TRUE,
      upstream_execution = "external")))
  ref <- scworkbench::wb_prim_model_ref(space, space, engine = "slingshot")
  ref$model_type <- "slingshot"
  ref$cells <- fit$cells
  ref$lineage_weight_family_kind <- "trajectory_membership_weight"
  ref$source_derived <- TRUE
  ref$coordinate_tolerance <- .slingshot_tolerance
  fields <- setdiff(names(summary), c("source_id", "n_cells", "upstream_execution",
    "scworkbench_refit_performed"))
  ref[fields] <- as.list(summary[fields])
  # This digest identifies the native fit under the legacy R serialization
  # convention. Core separately authenticates the capture and fitted axis.
  ref$meta <- list(trajectory_fit_id = id, native_fit_sha256 = object,
    coordinate_tolerance = .slingshot_tolerance, n_lineages = fit$n)
  tree <- writers$open_model_tree("model")
  tree$write_bytes(tree$primary_path, bytes)
  tree$finish(ref)
  invisible(list(status = "ok"))
}
