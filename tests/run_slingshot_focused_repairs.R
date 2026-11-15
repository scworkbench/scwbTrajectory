source("tests/helper_trajectory_fixture.R")
source("tests/test_s3_slingshot_contract.R")
source("tests/test_s2_model_execution_contract.R")
source("tests/test_slingshot_focused_repairs.R")
cases <- c("test_slingshot_focused_model_axis",
  "test_slingshot_focused_public_lifecycle",
  "test_trajectory_s3_registered_fit_contract",
  "test_trajectory_s3_model_and_axis_tampering_contract",
  "test_trajectory_s2_model_direct_oracle_contract",
  "test_trajectory_s2_model_direct_rejection_contract",
  "test_trajectory_s2_model_parameter_equivalence_contract")
results <- lapply(cases, function(name) {
  start <- proc.time()[["elapsed"]]
  value <- tryCatch(get(name)(), error = identity)
  elapsed <- proc.time()[["elapsed"]] - start
  status <- if (inherits(value, "error")) "failed" else
    if (!is.null(attr(value, "skip"))) "skipped" else "passed"
  message <- if (inherits(value, "error")) conditionMessage(value) else ""
  cat(toupper(status), name, sprintf("elapsed=%.3fs", elapsed), message, "\n")
  flush.console()
  list(name = name, status = status, elapsed_seconds = elapsed, message = message)
})
jsonlite::write_json(results, Sys.getenv("SLINGSHOT_REPAIR_RESULTS", "slingshot-repair-results.json"),
  auto_unbox = TRUE, pretty = TRUE)
if (any(vapply(results, `[[`, "", "status") != "passed")) quit(status = 1L)
