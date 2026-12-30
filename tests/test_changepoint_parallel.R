# Exercise the installed runner and real Python core with controlled reader
# failures. No persisted matrix can contain this fixture's deliberate NA.
test_changepoint_parallel <- function() {
  library(scworkbench)
  runner <- getFromNamespace(".run_trajectory_single_changepoint_regions",
    "scwbTrajectory")
  directory <- tempfile("cp-resume-")
  old <- options(scwbTrajectory.changepoint_checkpoint_dir = directory)
  on.exit({ options(old); unlink(directory, recursive = TRUE) })
  cells <- sprintf("cell%02d", 1:30)
  time <- seq_len(30)
  time[20:22] <- 20L
  up <- c(rep(0, 15), rep(pi, 15))
  values <- rbind(up = up, down = rev(up), flat = 1, missing = NA_real_,
    skip1 = up, skip2 = up)
  colnames(values) <- cells
  ids <- rownames(values)
  selection <- wb_prim_feature_table(data.frame(feature_id = ids,
    selected = 1:6 <= 4, rank = c(3L, 2L, 4L, 1L, 5L, 6L)), "feature_selection_table")
  context <- list(input_ids = list(matrix = "fixture"),
    inputs = list(matrix = list(features = ids)), effective_cells = cells)
  outputs <- list()
  reused <- NULL
  run <- function(workers = 2L, chunk_size = 2L, checkpoint = TRUE,
      fail = FALSE, ...) {
    outputs <<- list()
    readers <- list(pseudotime = function() wb_prim_cell_vector(
      setNames(time, cells), "continuous"), selection = function() selection,
      feature_sets = function() list(), matrix_chunks = function(features, cells) {
        if (fail && "flat" %in% features) stop("interrupted reader")
        list(values = values[features, cells, drop = FALSE])
      })
    write <- function(name, value) outputs[[name]] <<- value
    params <- modifyList(cp_test$params, list(workers = workers, chunk_size = chunk_size,
      pseudotime_direction = "descending", checkpoint = checkpoint, ...))
    reused <<- NULL
    withCallingHandlers(
      runner(readers, list(write_terminal_primitive = write), params, context),
      scwb_progress_units = function(e) reused <<- e$reused)
    outputs
  }
  science <- function(x) {
    x$run_summary$table[c("workers", "chunk_size", "partition_count",
      "checkpoint")] <- NULL
    x
  }
  batches <- function() list.files(directory, pattern = "[.]batch$", full.names = TRUE)
  serial <- run(1L, 6L, FALSE)
  table <- serial$feature_single_changepoints$table
  stopifnot(identical(table$feature_id, c("missing", "down", "up", "flat")),
    identical(table$analysed, c(FALSE, TRUE, TRUE, FALSE)),
    identical(table$reason[c(1, 4)], c("non_finite", "degenerate")))
  parallel <- run(2L, 3L, FALSE)
  stopifnot(identical(science(serial), science(parallel)))
  err <- tryCatch(run(fail = TRUE), error = conditionMessage)
  stopifnot(identical(err, "interrupted reader"), !length(outputs), length(batches()) == 1L)
  phases <- list()
  log <- capture.output(partial <- withCallingHandlers(run(progress = TRUE),
    scwb_progress_units = function(e) phases[[length(phases) + 1L]] <<- e),
    type = "message")
  stopifnot(all(vapply(phases, function(e) identical(e$total, "4"), logical(1))),
    identical(tail(phases, 1)[[1]]$completed, "4"),
    identical(tail(phases, 1)[[1]]$unit, "selected features"))
  stopifnot(reused == 2L, identical(science(serial), science(partial)),
    any(grepl("selected features completed 4/4", log)),
    sum(grepl("global aggregation", log)) == 1L, any(grepl("writing outputs", log)),
    length(batches()) == 2L)
  stopifnot(any(grepl("reused 2", log)))
  warm <- run()
  stopifnot(reused == 4L, identical(warm, partial),
    !"n_features_reused" %in% names(warm$run_summary$table))
  options(scwbTrajectory.changepoint_checkpoint_dir = "")
  uncached <- run()
  stopifnot(reused == 0L, identical(uncached, warm))
  options(scwbTrajectory.changepoint_checkpoint_dir = file.path(directory, "cold"))
  cold <- run()
  stopifnot(reused == 0L, identical(cold, warm))
  options(scwbTrajectory.changepoint_checkpoint_dir = directory)
  full <- run(1L)
  stopifnot(reused == 4L, identical(science(serial), science(full)))
  # A new threshold must rerun the single global pass even on an all-hit scan.
  lower <- run(change_threshold = 0.5)
  stopifnot(reused == 4L,
    !identical(lower$trend_regions$table, full$trend_regions$table))
  writeBin(as.raw(1:10), batches()[1])
  writeLines("unfinished", file.path(directory, ".batch-interrupted"))
  repaired <- run()
  stopifnot(reused == 2L, identical(science(serial), science(repaired)))
  # A copied, internally intact checkpoint for a different key is stale.
  stopifnot(file.copy(batches()[2], batches()[1], overwrite = TRUE))
  swapped <- run()
  stopifnot(reused == 2L, identical(science(serial), science(swapped)))
  values["up", ] <- 2 * up
  changed <- run()
  stopifnot(reused == 2L,
    !identical(table$delta, changed$feature_single_changepoints$table$delta))
  time <- time / 2
  invisible(run())
  stopifnot(reused == 0L)
  err <- tryCatch(run(non_finite_policy = "error"), error = conditionMessage)
  stopifnot(grepl("COMPUTE_FAILED", err), grepl("feature 'missing'", err),
    !length(outputs), inherits(try(run(workers = 0L), silent = TRUE), "try-error"))
  TRUE
}
