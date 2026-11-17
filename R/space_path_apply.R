# Apply stored geometry only after core-issued original-path and projection
# witnesses establish the same unchanged fitted coordinate frame.
.run_space_path_apply <- function(readers, writers, params, context) {
  path <- readers$path()
  reference <- readers$reference_space()
  model <- readers$fitted_model()
  projection <- readers$projection_summary()
  lineage <- readers$projection_lineage()
  source <- readers$path_source()
  .trajectory_kind(path, "space_path_family")
  .trajectory_kind(reference, "space")
  .trajectory_kind(projection, "obs_table")
  F <- as.character(context$input_ids$reference_space)[1L]
  Q <- as.character(context$input_ids$query_space)[1L]
  linkage <- model$model_source_linkage %||% list()
  d <- as.integer(linkage$latent_dimension_count)
  .trajectory_assert(identical(as.character(linkage$engine), "peakvi") &&
      identical(as.character(linkage$model_type), "peakvi") &&
      identical(linkage$schema, "scworkbench.operation_pack.matrix_model_source_linkage.v1") &&
      length(d) == 1L && !is.na(d) && d >= 2L &&
      identical(as.character(linkage$paired_fitted_space_id), F) &&
      identical(as.character(model$fitted_cells), as.character(reference$cell_id)),
    "space_path_apply requires the exact authenticated PeakVI model and fitted reference.")
  .trajectory_assert(identical(lineage$source_mode, "completed_staged_or_retained_producer_v1") &&
      identical(lineage$source_op_name, "scwblatent::peakvi_project") &&
      identical(lineage$query_space$space_id, Q) &&
      identical(lineage$fitted_space$space_id, F) &&
      identical(lineage$model$fitted_space_id, F) &&
      identical(lineage$model$producer_occurrence, lineage$projection_summary$consumed_model_occurrence),
    "space_path_apply lacks the exact completed model/projection/reference association.")
  .trajectory_assert(identical(source$reader, "read_artifact_producer_input_binding") &&
      identical(source$source_mode, "completed_staged_or_retained_producer_v1") &&
      identical(source$artifact$kind, "space_path_family") &&
      identical(source$consumed_input$name, "space") &&
      identical(source$consumed_input$space_id, F) &&
      identical(source$reference_space$space_id, F) &&
      identical(source$reference_space$status, "current_exact_match") &&
      identical(source$consumed_input$content_identity, source$reference_space$content_identity) &&
      identical(unique(as.character(path$space_id)), F),
    "Original path producer did not consume this exact current fitted-space content.")
  points <- .trajectory_path_matrix(path)
  anchors <- .trajectory_anchor_matrix(path)
  labels <- paste0("latent_", seq_len(d))
  reference_values <- .trajectory_space_matrix(reference)
  .trajectory_assert(identical(points$dimensions, seq_len(d)) &&
      identical(source$reference_space$dimension_count, d) &&
      identical(source$reference_space$dimension_labels, labels) &&
      identical(colnames(reference_values), labels),
    "Path/reference dimensions differ from the exact ordered PeakVI latent axis.")
  table <- projection$table
  .trajectory_assert(is.data.frame(table) && nrow(table) == 1L &&
      identical(projection$table_type, "peakvi_project_summary") &&
      identical(as.character(table$transformation), "transfer_without_refit") &&
      identical(as.integer(table$n_latent), d) &&
      is.numeric(table$n_query_cells) && is.finite(table$n_query_cells) &&
      table$n_query_cells >= length(context$effective_cells),
    "Projection summary does not attest the admitted fixed-frame no-refit transfer.")
  cells <- as.character(context$effective_cells)
  .trajectory_assert(identical(as.character(context$space_reads$query_chunks$cells), cells),
    "Query read grant differs from the selected ordered scoring cells.")
  keys <- c("progress", "distance", "nearest_segment", "nearest_anchor")
  prefix <- as.character(params$score_prefix %||% "")[1L]
  output_keys <- if (nzchar(prefix)) paste0(prefix, keys) else keys
  values <- matrix(NA_real_, nrow = length(keys), ncol = length(cells),
    dimnames = list(output_keys, cells))
  cursor <- 1L
  for (selected in scworkbench::wb_partition_axis(cells, as.integer(params$chunk_size))) {
    block <- readers$query_chunks(cells = selected)
    .trajectory_assert(identical(as.character(block$cell_id), selected) &&
        identical(rownames(block$values), selected) &&
        identical(colnames(block$values), labels) &&
        identical(as.integer(dim(block$values)), c(length(selected), d)) &&
        all(is.finite(block$values)),
      "Query coordinates differ from the authenticated ordered PeakVI latent axis.")
    scored <- .trajectory_score_linear(block$values, points$points, anchors)
    cols <- seq.int(cursor, length.out = length(selected))
    for (i in seq_along(keys)) values[i, cols] <- scored[[keys[[i]]]]
    cursor <- cursor + length(selected)
  }
  .trajectory_assert(cursor == length(cells) + 1L && all(is.finite(values)),
    "Frozen path scoring did not produce complete finite selected-cell scores.")
  meta <- list(path_id = points$path_id, reference_space_id = F, query_space_id = Q,
    coordinate_operation = "score_unchanged_reference_path_without_refit",
    path_source = source$artifact, path_source_receipt_identity = source$source_receipt_identity,
    path_native_input_record_identity = source$consumed_input$native_input_record_identity,
    original_consumed_space_content_identity = source$consumed_input$content_identity,
    current_reference_descriptor_identity = source$reference_space$input_descriptor_identity,
    current_dimension_order_identity = source$reference_space$dimension_order_identity,
    path_source_grant_identity = source$grant_identity,
    model = lineage$model, projection_summary = lineage$projection_summary,
    projection_source_run_id = lineage$source_run_id,
    projection_source_receipt_identity = lineage$source_receipt_identity,
    projection_lineage_grant_identity = lineage$grant_identity)
  writers$write_terminal_primitive("path_scores", scworkbench::wb_prim_cell_vector_family(
    key = output_keys, cell_id = cells, value = values, value_type = "continuous",
    row_order = "key_major", meta = meta))
  distance <- values[2L, ]
  scalar_id <- function(x) if (is.null(x)) NA_character_ else as.character(x)[1L]
  summary <- data.frame(path_id = points$path_id, reference_space_id = F, query_space_id = Q,
    path_artifact_id = scalar_id(source$artifact$artifact_id),
    path_source_run_id = source$source_run_id, path_source_output = source$artifact$output_name,
    model_artifact_id = scalar_id(lineage$model$artifact_id),
    model_source_run_id = lineage$model$producer_occurrence$run_id,
    projection_summary_artifact_id = scalar_id(lineage$projection_summary$artifact_id),
    projection_source_run_id = lineage$source_run_id,
    n_dimensions = d, n_path_points = nrow(points$points), cells_scored = length(cells),
    mean_distance = mean(distance), median_distance = stats::median(distance),
    p90_distance = as.numeric(stats::quantile(distance, .9, names = FALSE)),
    stringsAsFactors = FALSE)
  writers$write_terminal_primitive("fit_summary", scworkbench::wb_prim_obs_table(summary,
    table_type = "space_path_apply_summary", entity_kind = "path", meta = meta))
  invisible(list(status = "ok"))
}
