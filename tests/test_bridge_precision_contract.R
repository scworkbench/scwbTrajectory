.bridge_finite_edges <- function() c(pi, 1 + .Machine$double.eps,
  1 - .Machine$double.eps / 2, .Machine$double.xmax,
  .Machine$double.xmin, 5e-324, -5e-324, 0,
  readBin(as.raw(c(rep(0L, 7L), 128L)), "double", n = 1L, endian = "little"),
  1e100, 1e-100, 1)

.bridge_precision_setup <- function() {
  root <- tempfile("bridge-binary64-"); dir.create(root)
  expected <- file.path(root, "expected.f64")
  writeBin(.bridge_finite_edges(), expected, size = 8L, endian = "little")
  fixture <- normalizePath(file.path("tests", "fixtures", "bridge_numeric_consumer.py"))
  list(root = root, expected = expected, fixture = fixture)
}

test_changepoint_binary64_decoder_contract <- function() {
  x <- .bridge_precision_setup()
  on.exit(unlink(x$root, recursive = TRUE), add = TRUE)
  old <- Sys.getenv(c("SCWB_TEST_EXPECTED_F64", "SCWB_TEST_CP_SCRIPT"), unset = "")
  on.exit(do.call(Sys.setenv, as.list(old)), add = TRUE)
  ns <- asNamespace("scwbTrajectory")
  Sys.setenv(SCWB_TEST_EXPECTED_F64 = x$expected,
    SCWB_TEST_CP_SCRIPT = get(".trajectory_cp_script", ns)())
  # Empty/singleton arrays are transport cases, not valid scientific axes.
  for (v in list(numeric(), .bridge_finite_edges()[9L], .bridge_finite_edges())) {
    writeBin(v, x$expected, size = 8L, endian = "little")
    result <- get(".trajectory_cp_call", ns)("features", list(
    schema = get(".trajectory_cp_schema", ns), phase = "features",
    cells = I(as.list(paste0("c", seq_along(v)))),
    features = I(list(list(feature_id = "edge", values = I(v)))),
    params = list(smooth_window = 1L)), "python3", x$fixture)
    stopifnot(isTRUE(result$validated))
  }
  TRUE
}
