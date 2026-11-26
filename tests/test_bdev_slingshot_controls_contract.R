test_trajectory_bdev_slingshot_controls_contract <- function() {
  x <- slingshot_repair_fixture()
  on.exit(trajectory_close(x), add = TRUE)
  model_op <- "scwbtrajectory::slingshot_fit"
  parameters <- wb_op_interface(model_op)$params
  types <- stats::setNames(vapply(parameters, `[[`, "", "type"),
    vapply(parameters, `[[`, "", "name"))
  stopifnot(identical(unname(types[c("omega", "omega_distance",
    "omega_scale")]), c("bool", "dbl", "dbl")))
  inputs <- list(fit_space = "fit", clusters = x$cluster,
    start.clus = "root", min_cells = 1L)
  fit <- function(id, flags = list())
    wb_session_run_op(wb_session_new(), x$bundle, model_op,
      inputs = c(inputs, list(model_id_out = id), flags))
  direct <- function(...) {
    sce <- SingleCellExperiment::SingleCellExperiment(assays = list(dummy =
      matrix(0, nrow = 1L, ncol = length(x$cells))))
    colnames(sce) <- x$cells
    SingleCellExperiment::reducedDims(sce) <- S4Vectors::SimpleList(
      space = x$coords)
    slingshot::slingshot(sce, clusterLabels = factor(x$groups),
      reducedDim = "space", start.clus = "root", stretch = 2,
      reweight = TRUE, shrink = 1, maxit = 10L, ...)
  }
  bad <- tryCatch(fit("bad", list(omega = TRUE, omega_distance = 5)),
    error = identity)
  stopifnot(inherits(bad, "error"),
    grepl("Supply either omega or omega_distance", conditionMessage(bad), fixed = TRUE))
  configurations <- list(
    automatic = list(flags = list(omega = TRUE, omega_scale = 5),
      native = list(omega = TRUE, omega_scale = 5)),
    fixed = list(flags = list(omega_distance = 5), native = list(omega = 5)),
    omitted = list(flags = list(), native = list()))
  for (id in names(configurations)) {
    config <- configurations[[id]]
    result <- fit(id, config$flags)
    on.exit(wb_session_discard(result$session), add = TRUE)
    oracle <- do.call(direct, config$native)
    slingshot_repair_check_family(result$run$outputs$pseudotime,
      slingshot::slingPseudotime(oracle), x$cells)
    slingshot_repair_check_family(result$run$outputs$lineage_weights,
      slingshot::slingCurveWeights(oracle), x$cells)
  }
  TRUE
}
