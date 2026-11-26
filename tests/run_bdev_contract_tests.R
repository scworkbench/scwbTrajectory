test_dir <- if (file.exists("helper_trajectory_fixture.R")) "." else "tests"
for (file in c("helper_trajectory_fixture.R", "test_slingshot_focused_repairs.R",
    "test_bdev_slingshot_controls_contract.R", "test_depth_adjustment_contract.R",
    "test_preranked_gsea_contract.R", "test_pseudotime_adapter_contract.R",
    "test_signal_intervals_contract.R", "test_signal_regions_contract.R",
    "test_trajectory_occupancy_contract.R")) {
  source(file.path(test_dir, file), local = .GlobalEnv)
}
cases <- ls(.GlobalEnv, pattern = "^test_trajectory_")
selector <- commandArgs(trailingOnly = TRUE)
if (length(selector)) cases <- grep(selector[[1L]], cases, value = TRUE)
stopifnot(length(cases) > 0L)
status <- vapply(cases, function(name) {
  value <- tryCatch(get(name, .GlobalEnv)(), error = identity)
  ok <- isTRUE(value)
  cat(if (ok) "PASS" else "FAIL", name,
    if (inherits(value, "error")) conditionMessage(value) else "", "\n")
  ok
}, logical(1))
cat(sprintf("RESULT executed=%d passed=%d failed=%d\n",
  length(cases), sum(status), sum(!status)))
if (!all(status)) quit(status = 1L)
