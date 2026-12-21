test_trajectory_table_columns <- function() {
  path <- system.file("scworkbench", "operation-pack.json", package = "scwbTrajectory",
    mustWork = TRUE)
  ops <- jsonlite::read_json(path)$operations
  declarations <- list()
  for (op in ops) {
    for (out in op$outputs) {
      if (!out$kind %in% c("obs_table", "feature_table")) next
      public <- Filter(function(x) x$name == out$name, op$public_interface$outputs)
      stopifnot(length(public) == 1L)
      cols <- public[[1L]]$columns
      stopifnot(length(cols) > 0L, !anyDuplicated(vapply(cols, `[[`, "", "name")),
        all(nzchar(trimws(vapply(cols, `[[`, "", "description")))))
      declarations[[op$name]][[out$name]] <- cols
    }
  }
  check <- function(op, out, table) {
    cols <- declarations[[op]][[out]]
    stopifnot(identical(vapply(cols, `[[`, "", "name"), names(table)),
      identical(vapply(cols, `[[`, "", "type"), unname(vapply(table, typeof, ""))))
  }
  method <- function(name) getFromNamespace(paste0(".trajectory_", name), "scwbTrajectory")
  order <- method("order_rows")(c("z", "a", "missing"), c(2, 2, NA), c(1, 1, 0))
  check("trajectory_order", "order", order$rows)
  check("trajectory_order", "summary", order$summary)
  empty <- c(global_enrichment = "enrichment", window_enrichment = "enrichment",
    enrichment_intervals = "intervals", leading_edge = "leading",
    ranked_features = "ranked", fit_summary = "summary")
  for (out in names(empty)) {
    check("trajectory_preranked_gsea", out, method(paste0("gsea_empty_", empty[[out]]))())
  }
  check("trajectory_signal_regions", "candidate_regions", method("regions_empty_candidates")())
  check("trajectory_signal_regions", "regions", method("regions_empty_regions")())
  for (op in c("geneset_dynamics", "signal_dynamics")) {
    model <- declarations[[paste0("trajectory_", op)]]
    explicit <- declarations[[paste0("trajectory_", op, "_explicit")]]
    stopifnot(identical(model, explicit))
  }
  qc <- declarations$trajectory_segment_path_join$endpoint_qc
  stopifnot(identical(vapply(Filter(function(x) !is.null(x$when), qc), `[[`, "", "name"),
    c("trajectory_composite_id", "composite_key")))
  TRUE
}
