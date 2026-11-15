# Exact byte compatibility of private numeric-array carriers. These tests
# deliberately retain legacy loss at this performance-only boundary.
.bridge_json <- function(x, changepoint = TRUE) {
  opts <- list(x = x, auto_unbox = TRUE, null = "null", digits = NA)
  if (changepoint) opts$na <- "null"
  as.character(do.call(jsonlite::toJSON, opts))
}

.bridge_capture_cp_payload <- function(values, selected = rownames(values),
    chunk_size = nrow(values)) {
  ns <- asNamespace("scwbTrajectory")
  e <- new.env(parent = ns)
  e$.trajectory_cp_call <- function(phase, request, ...) {
    if (phase == "probe") return(list(changepoint_core_sha256 =
      digest::digest(get(".trajectory_cp_script", ns)(), file = TRUE,
        algo = "sha256")))
    stop(structure(list(message = "captured", call = NULL, request = request),
      class = c("bridge_captured", "error", "condition")))
  }
  runner <- get(".run_trajectory_single_changepoint_regions", ns)
  environment(runner) <- e
  cells <- colnames(values)
  tryCatch(runner(list(matrix_chunks = function(features, cells)
      list(values = values[features, cells, drop = FALSE]),
    pseudotime = function() scworkbench::wb_prim_cell_vector(
      setNames(seq_along(cells), cells), "continuous"),
    feature_sets = function() list(sets = list())), list(),
    list(features = selected, chunk_size = chunk_size),
    list(effective_cells = cells, input_ids = list(matrix = "test"),
      inputs = list(matrix = list(features = rownames(values))))),
    bridge_captured = function(e) e$request)
}

test_changepoint_atomic_carrier_bytes_contract <- function() {
  for (v in list(c(-0, 0, pi, 1 + .Machine$double.eps,
      .Machine$double.xmax, .Machine$double.xmin, 5e-324,
      NA_real_, NaN, Inf, -Inf), c(1L, 2L), c(NA_real_, NA_real_))) {
    x <- matrix(v, 1L, dimnames = list("f", paste0("c", seq_along(v))))
    request <- .bridge_capture_cp_payload(x)
    legacy <- request
    legacy$features[[1L]]$values <- I(as.list(as.numeric(v)))
    stopifnot(identical(.bridge_json(request), .bridge_json(legacy)),
      is.numeric(request$features[[1L]]$values),
      !is.list(request$features[[1L]]$values))
  }
  x <- matrix(1:4, 2L, dimnames = list(c("f1", "f2"), c("c1", "c2")))
  empty <- .bridge_capture_cp_payload(x, selected = "f2", chunk_size = 1L)
  stopifnot(identical(.bridge_json(empty$features), "[]"))
  # Empty selected partitions still have an array, not null/an object. The
  # selected feature is in a later source partition in the production loop.
  stopifnot(identical(.bridge_json(I(numeric())), "[]"),
    identical(.bridge_json(I(1)), "[1]"),
    identical(.bridge_json(I(c(1, 2))), "[1,2]"))
  TRUE
}
