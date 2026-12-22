.wb_empty_df <- function(cols) {
  out <- as.data.frame(stats::setNames(rep(list(character(0)), length(cols)), cols), stringsAsFactors = FALSE)
  rownames(out) <- NULL
  out
}

.wb_collapse_chr <- function(x) {
  x <- unique(as.character(x %||% character(0)))
  x <- x[!is.na(x) & nzchar(x)]
  if (!length(x)) return(NA_character_)
  paste(x, collapse = ";")
}

.wb_assert_kind <- function(x, kind) {
  .trajectory_assert(identical(x$kind, kind), paste("Expected", kind))
}
.wb_require_pkg <- function(pkg, reason) {
  .trajectory_assert(requireNamespace(pkg, quietly = TRUE), paste("Install", pkg, "for", reason))
}

# Read-only trajectory-model payload inspection for pack reporting.
#' @keywords internal
.wb_reporting_trajectory_load_model_obj <- function(model) {
  .wb_assert_kind(model, "model_ref")
  obj <- model$model_obj %||% NULL
  if (!is.null(obj)) return(obj)

  path <- as.character(model$model_path %||% "")[1]
  .trajectory_assert(
    identical(as.character(model$deserialization_trust %||% "")[1], "trusted_provenance_or_runtime"),
    "MODEL_DESERIALIZATION_TRUST_REQUIRED: trajectory model_path deserialization requires a model_ref loaded through the trusted bundle boundary."
  )
  .trajectory_assert(nzchar(path) && file.exists(path),
             "trajectory model report requires model_ref with in-memory model_obj or readable model_path.")
  readRDS(path)
}

#' @keywords internal
.wb_reporting_trajectory_pt_from_slingshot <- function(model) {
  .wb_require_pkg("slingshot", "trajectory model report for slingshot models")
  sds <- .wb_reporting_trajectory_load_model_obj(model)
  pt <- slingshot::slingPseudotime(sds)
  .trajectory_assert(is.matrix(pt) || is.data.frame(pt), "trajectory model report: invalid slingshot pseudotime payload.")

  n_lin <- ncol(pt)
  .trajectory_assert(n_lin >= 1L, "trajectory model report: slingshot model has no lineages.")
  cells <- rownames(pt) %||% character(0)
  .trajectory_assert(length(cells) == nrow(pt), "trajectory model report: slingshot pseudotime rownames missing.")

  # Keep lineage keys aligned with retained and pack-produced Slingshot fits.
  keys <- paste0("L", seq_len(n_lin))
  out <- lapply(seq_len(n_lin), function(j) {
    data.frame(
      lineage_id = as.character(keys[j]),
      cell_id = as.character(cells),
      pseudotime = as.numeric(pt[, j]),
      stringsAsFactors = FALSE
    )
  })
  do.call(rbind, out)
}

# Read-only reporting reconstructs lineage keys from a retained CDS when a
# model_ref artifact does not carry the fit runner's transient lineage fields.
#' @keywords internal
.wb_reporting_monocle3_paths <- function(cds) {
  graph <- monocle3::principal_graph(cds)[["UMAP"]] %||% NULL
  aux <- monocle3::principal_graph_aux(cds)[["UMAP"]] %||% NULL
  .trajectory_assert(!is.null(graph) && !is.null(aux),
    "trajectory model report: Monocle3 graph is unavailable.")
  vertices <- as.character(igraph::V(graph)$name %||% character())
  roots <- unique(as.character(aux$root_pr_nodes %||% character()))
  roots <- roots[nzchar(roots)]
  .trajectory_assert(length(vertices) > 0L && length(roots) > 0L &&
    all(roots %in% vertices) && isTRUE(igraph::is_connected(graph)) &&
    isTRUE(igraph::is_tree(graph, mode = "all")),
    "trajectory model report: Monocle3 graph is not a rooted tree.")
  degree <- igraph::degree(graph)
  all_leaves <- as.character(names(degree)[degree == 1L])
  leaves <- setdiff(all_leaves, roots)
  use_root_leaves <- !length(leaves)
  if (use_root_leaves) leaves <- all_leaves
  .trajectory_assert(length(leaves) > 0L,
    "trajectory model report: Monocle3 graph has no terminal leaves.")
  paths <- lapply(leaves, function(leaf) {
    distances <- as.numeric(igraph::distances(graph, v = roots,
      to = leaf, mode = "all"))
    .trajectory_assert(any(is.finite(distances)),
      "trajectory model report: Monocle3 leaf is unreachable.")
    nearest <- which(is.finite(distances) &
      distances == min(distances[is.finite(distances)]))
    root <- sort(roots[nearest])[[1L]]
    route <- igraph::shortest_paths(graph, from = root, to = leaf,
      output = "vpath")$vpath[[1L]]
    nodes <- as.character(igraph::V(graph)[route]$name)
    .trajectory_assert(length(nodes) >= if (use_root_leaves) 1L else 2L,
      "trajectory model report: Monocle3 root-to-leaf path is invalid.")
    list(key = paste0("root:", root, "::lineage:", leaf), nodes = nodes)
  })
  stats::setNames(lapply(paths, `[[`, "nodes"),
    vapply(paths, `[[`, character(1), "key"))
}

#' @keywords internal
.wb_reporting_trajectory_pt_from_monocle3 <- function(model) {
  .wb_require_pkg("monocle3", "trajectory model report for Monocle3 models")
  .wb_require_pkg("igraph", "trajectory model report for Monocle3 models")
  cds <- .wb_reporting_trajectory_load_model_obj(model)

  pt <- monocle3::pseudotime(cds)
  pt <- suppressWarnings(as.numeric(pt))
  names(pt) <- as.character(names(monocle3::pseudotime(cds)) %||% names(pt))
  .trajectory_assert(length(pt) > 0, "trajectory model report: monocle3 pseudotime is empty.")
  .trajectory_assert(!is.null(names(pt)) && all(nzchar(names(pt))), "trajectory model report: monocle3 pseudotime names missing.")

  paths <- model$lineage_paths %||%
    .wb_reporting_monocle3_paths(cds)
  .trajectory_assert(is.list(paths) && length(paths) > 0L &&
    !is.null(names(paths)) && all(nzchar(names(paths))),
    "trajectory model report: Monocle3 model has no retained lineage paths.")
  graph <- monocle3::principal_graph(cds)[["UMAP"]] %||% NULL
  aux <- monocle3::principal_graph_aux(cds)[["UMAP"]] %||% NULL
  .trajectory_assert(!is.null(graph) && !is.null(aux),
    "trajectory model report: Monocle3 graph is unavailable.")
  closest <- aux$pr_graph_cell_proj_closest_vertex %||% NULL
  .trajectory_assert(!is.null(closest),
    "trajectory model report: Monocle3 closest-vertex mapping is unavailable.")
  if (is.matrix(closest) || is.array(closest)) {
    cell_ids <- rownames(closest)
    vertices <- closest[, 1L, drop = TRUE]
  } else {
    cell_ids <- names(closest)
    vertices <- closest
  }
  .trajectory_assert(length(cell_ids) == length(vertices) &&
    !anyDuplicated(cell_ids),
    "trajectory model report: Monocle3 closest-vertex mapping is malformed.")
  names_of_vertices <- as.character(igraph::V(graph)$name)
  if (is.numeric(vertices) || is.integer(vertices)) {
    indices <- suppressWarnings(as.integer(vertices))
    mapped <- rep(NA_character_, length(indices))
    valid <- !is.na(indices) & indices >= 1L &
      indices <= length(names_of_vertices)
    mapped[valid] <- names_of_vertices[indices[valid]]
  } else {
    mapped <- as.character(vertices)
    mapped[!mapped %in% names_of_vertices] <- NA_character_
  }
  rows <- lapply(seq_along(paths), function(i) {
    hit <- !is.na(mapped) & mapped %in% as.character(paths[[i]]) &
      cell_ids %in% names(pt)
    data.frame(key = rep(names(paths)[[i]], sum(hit)),
      cell_id = as.character(cell_ids[hit]), stringsAsFactors = FALSE)
  })
  rel_tbl <- do.call(rbind, rows)
  .trajectory_assert(nrow(rel_tbl) > 0L,
    "trajectory model report: no overlap between Monocle3 branch members and pseudotime.")

  data.frame(
    lineage_id = as.character(rel_tbl$key),
    cell_id = as.character(rel_tbl$cell_id),
    pseudotime = as.numeric(pt[as.character(rel_tbl$cell_id)]),
    stringsAsFactors = FALSE
  )
}

#' @keywords internal
.wb_reporting_trajectory_resolve_pt <- function(model) {
  pt_tbl <- model$pseudotime_table %||% model$pseudotime_df %||% NULL
  if (is.data.frame(pt_tbl)) {
    .trajectory_assert(all(c("lineage_id", "cell_id", "pseudotime") %in% colnames(pt_tbl)),
               "trajectory model report: model_ref pseudotime_table must contain lineage_id, cell_id, and pseudotime.")
    out <- pt_tbl[, c("lineage_id", "cell_id", "pseudotime"), drop = FALSE]
    out$lineage_id <- as.character(out$lineage_id)
    out$cell_id <- as.character(out$cell_id)
    out$pseudotime <- suppressWarnings(as.numeric(out$pseudotime))
    out <- out[nzchar(out$lineage_id) & nzchar(out$cell_id) & is.finite(out$pseudotime), , drop = FALSE]
    .trajectory_assert(nrow(out) > 0L, "trajectory model report: model_ref pseudotime_table has no finite pseudotime rows.")
    rownames(out) <- NULL
    return(out)
  }

  engine <- as.character(model$engine %||% "")[1]
  .trajectory_assert(nzchar(engine), "trajectory model report: model_ref is missing engine.")

  if (identical(engine, "slingshot")) return(.wb_reporting_trajectory_pt_from_slingshot(model))
  if (identical(engine, "monocle3")) return(.wb_reporting_trajectory_pt_from_monocle3(model))

  stop(
    "trajectory model report currently supports model_ref engines 'slingshot' and 'monocle3'. ",
    "Received engine='", engine, "'.",
    call. = FALSE
  )
}

#' @keywords internal
.wb_reporting_trajectory_lineages <- function(model, lineage = NULL, cells = NULL) {
  pt_df <- .wb_reporting_trajectory_resolve_pt(model)
  .trajectory_assert(is.data.frame(pt_df) && nrow(pt_df) > 0L,
             "trajectory model report: resolved pseudotime is empty.")

  if (!is.null(cells)) {
    keep_cells <- unique(as.character(cells))
    pt_df <- pt_df[as.character(pt_df$cell_id) %in% keep_cells, , drop = FALSE]
  }

  if (!is.null(lineage)) {
    lineage <- unique(as.character(lineage))
    lineage <- lineage[nzchar(lineage)]
    .trajectory_assert(length(lineage) > 0L, "trajectory model report: lineage is empty after cleaning.")
    pt_df <- pt_df[as.character(pt_df$lineage_id) %in% lineage, , drop = FALSE]
  }

  .trajectory_assert(nrow(pt_df) > 0L, "trajectory model report: no pseudotime rows remain after filters.")
  split(pt_df, as.character(pt_df$lineage_id))
}

#' List trajectory model artifacts
#'
#' Returns promoted `model_ref` artifacts with trajectory-relevant metadata and,
#' when requested, lineage/pseudotime coverage derived by loading the model.
#'
#' @param bundle Open scworkbench bundle.
#' @param inspect_payload If `TRUE`, load each model and summarize lineage
#'   pseudotime coverage. Failures are recorded in `warnings`.
#' @return Data frame, one row per model_ref artifact.
#' @export
wb_list_trajectory_models <- function(bundle, inspect_payload = TRUE) {
  rows <- scworkbench::wb_model_records(bundle)
  if (!nrow(rows)) {
    return(.wb_empty_df(c(
      "artifact_id", "name", "model_type", "engine", "source_op", "cell_set", "input_matrix_id",
      "source_space_id", "output_space_id", "model_space_id", "in_space_id", "fitted_cell_count", "n_lineages",
      "lineage_ids", "finite_pseudotime_cells", "pseudotime_min", "pseudotime_max",
      "root_label", "end_label", "run_id", "snapshot_id", "lineage_status", "warnings"
    )))
  }

  out <- lapply(seq_len(nrow(rows)), function(i) {
    r <- rows[i, , drop = FALSE]
    prov <- tryCatch(jsonlite::parse_json(r$provenance_json[[1]], simplifyVector = FALSE), error = function(e) list())
    params <- prov$params %||% list()
    exec <- prov$inputs$execution_inputs %||% list()
    fitted_cell_count <- suppressWarnings(as.integer(
      params$cells_fit %||% params$n_cells_fit %||% exec$effective_n %||% NA_integer_
    ))
    n_lineages <- suppressWarnings(as.integer(params$n_lineages %||% NA_integer_))
    lineage_ids <- NA_character_
    finite_cells <- NA_integer_
    pt_min <- NA_real_
    pt_max <- NA_real_
    warnings <- character(0)

    if (isTRUE(inspect_payload)) {
      loaded <- tryCatch(scworkbench::wb_art_load(bundle, as.character(r$artifact_id[[1]]), expected_kind = "model_ref"), error = function(e) e)
      if (inherits(loaded, "error")) {
        warnings <- c(warnings, conditionMessage(loaded))
      } else {
        lin <- tryCatch(.wb_reporting_trajectory_lineages(model = loaded, lineage = NULL, cells = NULL), error = function(e) e)
        if (inherits(lin, "error")) {
          warnings <- c(warnings, conditionMessage(lin))
        } else {
          lineage_ids <- .wb_collapse_chr(names(lin))
          n_lineages <- length(lin)
          finite_by_lin <- vapply(lin, function(d) sum(is.finite(suppressWarnings(as.numeric(d$pseudotime)))), integer(1))
          finite_cells <- as.integer(sum(finite_by_lin))
          pts <- unlist(lapply(lin, function(d) suppressWarnings(as.numeric(d$pseudotime))), use.names = FALSE)
          pts <- pts[is.finite(pts)]
          if (length(pts)) {
            pt_min <- min(pts)
            pt_max <- max(pts)
          }
        }
      }
    }

    data.frame(
      artifact_id = as.character(r$artifact_id[[1]]),
      name = as.character(r$name[[1]] %||% NA_character_),
      model_type = as.character(r$model_type[[1]] %||% NA_character_),
      engine = as.character(r$engine[[1]] %||% NA_character_),
      source_op = as.character(r$source_op[[1]] %||% NA_character_),
      cell_set = as.character(r$cell_set[[1]] %||% NA_character_),
      input_matrix_id = as.character(r$input_matrix_id[[1]] %||% NA_character_),
      source_space_id = as.character(r$in_space_id[[1]] %||% NA_character_),
      output_space_id = as.character(r$model_space_id[[1]] %||% NA_character_),
      model_space_id = as.character(r$model_space_id[[1]] %||% NA_character_),
      in_space_id = as.character(r$in_space_id[[1]] %||% NA_character_),
      fitted_cell_count = fitted_cell_count,
      n_lineages = n_lineages,
      lineage_ids = lineage_ids,
      finite_pseudotime_cells = finite_cells,
      pseudotime_min = pt_min,
      pseudotime_max = pt_max,
      root_label = as.character(params$start_label %||% params$root_label %||% NA_character_)[1],
      end_label = as.character(params$end_label %||% NA_character_)[1],
      run_id = as.character(prov$run_id %||% NA_character_)[1],
      snapshot_id = as.character(r$provenance_snapshot_id[[1]] %||% NA_character_),
      lineage_status = as.character(r$lineage_status[[1]] %||% NA_character_),
      warnings = .wb_collapse_chr(warnings),
      stringsAsFactors = FALSE
    )
  })

  out <- do.call(rbind, out)
  rownames(out) <- NULL
  out
}

.wb_trajectory_ref_artifact_id <- function(x) {
  if (is.null(x)) return(NULL)
  if (is.character(x) && length(x) == 1L && nzchar(x)) {
    return(sub("^artifact:", "", as.character(x)[1]))
  }
  if (is.list(x) && identical(as.character(x$ref_type %||% "")[1], "artifact")) {
    aid <- as.character(x$artifact_id %||% "")[1]
    if (nzchar(aid)) return(aid)
  }
  NULL
}

.wb_trajectory_lineage_weights_meta <- function(promoted = TRUE) {
  list(
    family_kind = "trajectory_membership_weight",
    engine = "slingshot",
    value_semantics = "lineage_membership_weight",
    range = c(0, 1),
    promoted = isTRUE(promoted)
  )
}

.wb_trajectory_attach_weight_meta <- function(prim, promoted = TRUE, artifact_id = NULL) {
  .wb_assert_kind(prim, "cell_vector_family")
  prim$meta <- utils::modifyList(.wb_trajectory_lineage_weights_meta(promoted = promoted), prim$meta %||% list())
  if (!is.null(artifact_id)) prim$meta$artifact_id <- as.character(artifact_id)[1]
  prim
}

.wb_trajectory_lineage_weights_from_model <- function(model_ref) {
  .wb_assert_kind(model_ref, "model_ref")
  .trajectory_assert(identical(as.character(model_ref$engine %||% "")[1], "slingshot"),
             "lineage weight fallback currently supports only model_ref(engine='slingshot').")
  sds <- model_ref$model_obj %||% NULL
  .trajectory_assert(!is.null(sds),
             "lineage weight fallback requires an in-memory Slingshot model payload.")
  prim <- .trajectory_slingshot_family(sds, slingshot::slingCurveWeights, "", "",
    "trajectory_membership_weight", "lineage_membership_weight")
  .wb_trajectory_attach_weight_meta(prim, promoted = FALSE)
}

#' Load Slingshot Lineage Membership Weights
#'
#' Resolve trajectory lineage membership weights as a `cell_vector_family`.
#' Prefer promoted `lineage_weights` artifacts; optional in-memory extraction
#' from a Slingshot model_ref is a fallback for session-only workflows.
#'
#' @param bundle Open scworkbench bundle.
#' @param model_ref Optional model_ref primitive, model artifact id, or
#'   `wb_ref_artifact()` pointing to a promoted model.
#' @param pseudotime_artifact Optional promoted pseudotime artifact id or
#'   artifact ref. Used to resolve a sibling `lineage_weights` artifact from
#'   the same provenance run/snapshot.
#' @param lineage_weights_artifact Optional promoted lineage_weights artifact
#'   id or artifact ref.
#'
#' @return A `cell_vector_family` primitive whose keys are lineage ids such as
#'   `L1`, `L2`, and whose numeric values are Slingshot membership weights.
#' @export
wb_trajectory_lineage_weights <- function(bundle,
                                          model_ref = NULL,
                                          pseudotime_artifact = NULL,
                                          lineage_weights_artifact = NULL) {
  .trajectory_assert(inherits(bundle, "scworkbench_bundle"), "bundle must be scworkbench_bundle")

  weight_aid <- .wb_trajectory_ref_artifact_id(lineage_weights_artifact)
  if (!is.null(weight_aid)) {
    for (src in list(pseudotime_artifact, model_ref)) {
      src_aid <- .wb_trajectory_ref_artifact_id(src)
      if (!is.null(src_aid)) {
        scworkbench::wb_trajectory_assert_fit_compatible(bundle, weight_aid, src_aid)
      }
    }
    prim <- scworkbench::wb_art_load(bundle, artifact_id = weight_aid, expected_kind = "cell_vector_family")
    return(.wb_trajectory_attach_weight_meta(prim, promoted = TRUE, artifact_id = weight_aid))
  }

  for (src in list(pseudotime_artifact, model_ref)) {
    src_aid <- .wb_trajectory_ref_artifact_id(src)
    if (is.null(src_aid)) next
    sib <- scworkbench::wb_art_sibling(bundle, src_aid, "lineage_weights")
    if (!is.null(sib)) {
      prim <- scworkbench::wb_art_load(bundle, artifact_id = sib, expected_kind = "cell_vector_family")
      return(.wb_trajectory_attach_weight_meta(prim, promoted = TRUE, artifact_id = sib))
    }
  }

  if (inherits(model_ref, "wb_primitive")) {
    warning(
      "wb_trajectory_lineage_weights(): no promoted lineage_weights artifact resolved; extracting from in-memory Slingshot model_ref.",
      call. = FALSE
    )
    return(.wb_trajectory_lineage_weights_from_model(model_ref))
  }

  model_aid <- .wb_trajectory_ref_artifact_id(model_ref)
  if (!is.null(model_aid)) {
    model_prim <- scworkbench::wb_art_load(bundle, artifact_id = model_aid, expected_kind = "model_ref")
    warning(
      "wb_trajectory_lineage_weights(): no promoted lineage_weights artifact resolved; extracting from supplied Slingshot model_ref artifact without refitting.",
      call. = FALSE
    )
    return(.wb_trajectory_lineage_weights_from_model(model_prim))
  }

  stop(
    "wb_trajectory_lineage_weights(): could not resolve lineage_weights. ",
    "Supply lineage_weights_artifact, or a pseudotime/model artifact promoted from a slingshot_fit run, ",
    "or an in-memory Slingshot model_ref.",
    call. = FALSE
  )
}
