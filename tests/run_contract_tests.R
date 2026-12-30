# Current migration gate. Historical ABI/prototype tests and their original
# numerical oracles remain in the source; they are not claimed as current gates.
test_dir <- if (file.exists("helper_trajectory_fixture.R")) "." else "tests"
source(file.path(test_dir, "helper_trajectory_fixture.R"), local = .GlobalEnv)
for (file in c("test_current_trajectory_contract.R", "test_slingshot_focused_repairs.R", "test_slingshot_lineages.R",
  "test_output_columns_contract.R", "test_transitions_contract.R", "test_typed_selection_contract.R", "test_s2_preparation_contract.R",
  "test_single_changepoint_contract.R", "test_changepoint_parallel.R", "test_pseudotime_adapter_contract.R"))
  source(file.path(test_dir, file), local = .GlobalEnv)
cases <- c("test_changepoint_filtered_axis", "test_changepoint_missing_prefix_parity",
  "test_changepoint_parallel", "test_trajectory_rank_window_evidence", "test_trajectory_single_changepoint_rejection_contract",
  "test_slingshot_lineages", "test_trajectory_table_columns", "test_transitions_contract", "test_transition_scan_siblings", "test_typed_selection_contract",
  "test_trajectory_discovery_contract",
  "test_current_trajectory_complete_scientific_surface_contract",
  "test_current_bridge_optional_paths",
  "test_current_trajectory_two_space_projection_and_retained_source_contract",
  "test_current_trajectory_segment_axis_and_atomic_retry_contract",
  "test_current_trajectory_checkpoint_native_dependencies_contract",
  "test_trajectory_s2_explicit_pseudotime_selection_contract",
  "test_trajectory_s2_summary_equations_contract")
results <- lapply(cases, function(name) {
  value <- tryCatch(get(name, .GlobalEnv)(), error = identity)
  status <- if (inherits(value, "error")) "failed" else if (!is.null(attr(value, "skip"))) "skipped" else "passed"
  cat(toupper(status), name, if (inherits(value, "error")) conditionMessage(value) else "", "\n")
  list(name = name, status = status)
})
status <- vapply(results, `[[`, "", "status")
cat(sprintf("RESULT discovered=%d executed=%d passed=%d skipped=%d failed=%d\n",
  length(cases), length(results), sum(status == "passed"), sum(status == "skipped"), sum(status == "failed")))
if (any(status != "passed")) quit(status = 1L)
