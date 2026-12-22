library(scworkbench)
library(scwbClient)
source("tests/test_slingshot_focused_repairs.R")

reject <- function(expr, pattern) {
  error <- tryCatch({force(expr); NULL}, error = conditionMessage)
  stopifnot(!is.null(error), grepl(pattern, error, ignore.case = TRUE))
}

fixture <- function() {
  n <- 120L
  cells <- paste0("bdev_", seq_len(n))
  t <- seq(0, 1, length.out = n)
  coords <- cbind(UMAP_1 = t * 8, UMAP_2 = sin(t * pi))
  branch <- "--branch" %in% commandArgs(TRUE)
  if (branch) {
    coords[, 1] <- rep(c(0, -2, 2), each = 40) + rep(seq(-.2,.2,length.out=40),3)
    coords[, 2] <- rep(c(0, 2, 2), each = 40) + sin(seq_len(n)*.37)*.12
  }
  rownames(coords) <- cells
  groups <- rep(c("early", "middle", "late"), each = n / 3)
  fit <- function(start, end) slingshot::SlingshotDataSet(
    slingshot_repair_direct(list(coords = coords, groups = groups, cells = cells),
      cells, start, end))
  counts <- rbind(g1 = round(10 * t), g2 = round(10 * (1 - t)))
  colnames(counts) <- cells
  obj <- SeuratObject::CreateSeuratObject(counts)
  obj[["umap"]] <- SeuratObject::CreateDimReducObject(coords, key = "UMAP_", assay = "RNA")
  obj$cluster <- groups
  obj@misc$slingshot <- fit("early", if (branch) c("middle","late") else "late")
  if (branch) stopifnot(length(slingshot::slingLineages(obj@misc$slingshot)) == 2L)
  other <- fit("late", "early")
  stopifnot(!identical(slingshot::slingLineages(other),
    slingshot::slingLineages(obj@misc$slingshot)))
  list(obj = obj, other = other, target = list(space = "umap", dims = 1:2,
    values = coords, cell_id = cells))
}

# Run the pinned pre-removal engine out of process on exactly the same capture.
legacy <- function(path, model, ref) {
  input <- tempfile()
  output <- tempfile()
  on.exit(unlink(c(input, output)))
  saveRDS(list(path = path, model = model, ref = ref), input)
  status <- system2(file.path(R.home("bin"), "Rscript"),
    c("--vanilla", "tests/legacy_oracle.R", shQuote(input), shQuote(output)))
  stopifnot(status == 0L)
  readRDS(output)
}

# Unit test the runner with recording writers. This does not exercise SDK
# activation, grants, publication or replay. Those have their own gate below.
conversion <- function(x, ref, expected) {
  plan <- getFromNamespace(".plan_slingshot", "scwbTrajectory")
  prepare <- getFromNamespace(".prepare_slingshot", "scwbTrajectory")
  runner <- getFromNamespace(".run_slingshot_adopt", "scwbTrajectory")
  target <- x$target
  model <- x$obj@misc$slingshot
  bad <- target
  bad$cell_id <- rev(bad$cell_id)
  bad$values <- bad$values[bad$cell_id, ]
  reject(prepare(model, bad), "order")
  reject(prepare(model, within(target, dims <- 2:1)), "dimensions")
  bad <- target
  bad$values[1, 1] <- target$values[1, 1] + 1e-8
  stopifnot(identical(prepare(model, bad)$cells, target$cell_id))
  bad$values[1, 1] <- target$values[1, 1] + 1.01e-8
  reject(prepare(model, bad), "differ")
  bad$values[1, 1] <- Inf
  reject(prepare(model, bad), "finite")
  corrupt <- model
  corrupt@curves[[1]]$s[1, 1] <- Inf
  reject(prepare(corrupt, target), "finite")
  spaces <- list(umap = function() target, wrong = function() bad)
  stopifnot(length(plan(x$obj, spaces)) == 1L,
    length(plan(x$obj, list(a = function() target, b = function() target))) == 2L)
  obj <- x$obj
  obj@misc$slingshot <- list(first = model, second = x$other)
  stopifnot(length(plan(obj, spaces)) == 2L)
  fit <- prepare(model, target)
  outputs <- new.env(parent = emptyenv())
  record <- function(name, value) outputs[[name]] <- value
  tree <- list(primary_path = "model.rds",
    write_bytes = function(path, bytes) stopifnot(identical(path, "model.rds"),
      identical(unserialize(bytes), model)),
    finish = function(value) record("model", value))
  writers <- list(write_terminal_primitive = record, write_path_2d_family = record,
    declare_derived_fitted_axis = function(ids) stopifnot(identical(ids, target$cell_id)),
    open_model_tree = function(name) tree)
  grant <- list(primary_path = "model.rds", source_id = ref$source_id,
    source_sha256 = ref$sha256, read_entry = function(path) fit$entries[[path]])
  run <- function() runner(list(source = function() target, prepared = function() grant),
    writers, list(dims = 1:2), list(input_ids = list(source = "umap")))
  run()
  expected$model$model_obj <- NULL
  stopifnot(setequal(names(expected), ls(outputs)))
  for (key in names(expected)) {
    value <- outputs[[key]]
    if (key == "model") value <- value[names(expected$model)]
    if (key == "model") stopifnot(identical(value, unclass(expected$model)))
    else stopifnot(identical(value, expected[[key]]))
  }
  grant$source_sha256 <- NULL
  reject(run(), "source identity")
  message("PASS Slingshot conversion and legacy parity")
}

test <- function() {
  x <- fixture()
  path <- tempfile()
  file <- tempfile(fileext = ".rds")
  saveRDS(x$obj, file, version = 3)
  wb_close_bundle(wb_init_bundle(path))
  on.exit(unlink(c(path, file), recursive = TRUE))
  wb <- scwb_open(path)
  report <- wb$import_seurat(file)
  stopifnot(report$adopted == 0L, !length(report$candidates))
  wb$close()
  expected <- legacy(path, x$obj@misc$slingshot, report$source_ref)
  conversion(x, report$source_ref, expected)
  if ("--conversion-only" %in% commandArgs(TRUE)) return(invisible(TRUE))
  wb <- scwb_open(path)
  wb$activate("scwbTrajectory")
  ref <- report$source_ref
  selection <- wb$plan_adoption(ref)[[1L]]$selection
  stopifnot(identical(selection$op, "scwbtrajectory::slingshot_adopt"))
  wb$close()

  # Fit the local positive control before prohibiting further execution.
  b <- wb_open_bundle(path)
  clusters <- wb_session_run_op(wb_session_new(), b, "metadata_cell_vector",
    inputs = list(source_column = "cluster", vector_name = "fit_clusters",
      value_type = "categorical", min_cells = 1L))
  pc <- wb_session_promote_current(b, clusters$session, outputs = "vector")
  wb_session_discard(clusters$session)
  wb_close_bundle(b)
  wb <- scwb_open(path)
  wb$activate("scwbTrajectory")
  by_id <- function(id) {
    results <- wb$results()
    wb$get(results$key[which(results$id == id)])
  }
  fit <- wb$ops$scwbtrajectory$slingshot_fit(fit_space = "umap",
    clusters = by_id(pc$promoted$artifact_id[[1L]]),
    start.clus = "late", end.clus = "early", model_id_out = "reverse",
    min_cells = 1L)
  local_meta <- list(trajectory_fit_id = fit$pseudotime$metadata()$trajectory_fit_id,
    n_lineages = length(slingshot::slingLineages(x$other)))
  stopifnot(identical(fit$model$metadata(), local_meta),
    identical(fit$model$cells(), x$target$cell_id), is.null(fit$model$source_ref()))
  local <- fit$model$keep()
  local_id <- local$id
  wb$close()
  b <- wb_open_bundle(path)
  before <- nrow(wb_art_list(b))
  wb_close_bundle(b)
  trace("slingshot", where = asNamespace("slingshot"),
    tracer = quote(stop("Unexpected Slingshot refit")), print = FALSE)
  on.exit(untrace("slingshot", where = asNamespace("slingshot")), add = TRUE)
  wb <- scwb_open(path)
  stopifnot(!length(wb$plan_adoption(ref)))
  wb$activate("scwbTrajectory")
  reject(wb$adopt(within(ref, sha256 <- strrep("0", 64)), selection), "binding")
  changed <- x$obj
  changed@misc$slingshot <- x$other
  swapped <- tempfile(fileext = ".rds")
  saveRDS(changed, swapped)
  on.exit(unlink(swapped), add = TRUE)
  reject(wb$adopt(ref, selection, swapped), "capture")
  stale <- selection
  stale$object_sha256 <- strrep("0", 64)
  reject(wb$adopt(ref, stale), "selection")
  stopifnot(length(wb$adoption_receipts()) == 0L)
  result <- wb$adopt(ref, selection)
  receipt <- result$receipt
  stopifnot(result$adopted == 1L, wb$adopt(ref, selection)$status == "existing",
    receipt$upstream_execution == "external", identical(receipt$refit_performed, FALSE),
    receipt$verification == "bytes_verified", identical(receipt$source_ref, ref),
    setequal(names(receipt$outputs), names(expected)))
  wb$close()
  wb <- scwb_open(path)
  wb$activate("scwbTrajectory")
  stopifnot(identical(wb$adoption_receipts(), list(receipt)),
    wb$replay_adoption(receipt)$status == "verified",
    wb$replay_adoption(receipt, swapped)$status == "mismatch")
  unlink(file)
  stopifnot(wb$replay_adoption(receipt)$status == "unavailable")
  local <- wb$get(local$key)
  adopted <- by_id(receipt$outputs$model$artifact_id)
  legacy_model <- expected$model
  adopted_meta <- list(trajectory_fit_id = legacy_model$trajectory_fit_id,
    native_fit_sha256 = legacy_model$source_object_sha256,
    coordinate_tolerance = legacy_model$coordinate_tolerance,
    n_lineages = legacy_model$n_lineages)
  stopifnot(identical(local$metadata(), local_meta), is.null(local$source_ref()),
    identical(local$cells(), x$target$cell_id),
    identical(local$certificate()$subject$id, local_id),
    identical(adopted$metadata(), adopted_meta),
    identical(adopted$cells(), legacy_model$cells),
    identical(adopted$source_ref()$source_id, ref$source_id),
    identical(adopted$source_ref()$sha256, legacy_model$source_sha256),
    identical(adopted$certificate()$subject$id, receipt$outputs$model$artifact_id))
  wb$close()

  b <- wb_open_bundle(path)
  stopifnot(nrow(wb_art_list(b)) == before + 5L)
  actual <- lapply(receipt$outputs, function(out) wb_art_load(b, out$artifact_id))
  for (key in setdiff(names(expected), "model"))
    stopifnot(identical(unclass(actual[[key]]), unclass(expected[[key]])))
  stopifnot(identical(actual$model$meta, adopted_meta),
    identical(actual$model$model_source_ref$sha256, legacy_model$source_sha256),
    identical(actual$model$fitted_cell_ids, legacy_model$cells))
  paths <- function(id, native) {
    run <- wb_session_run_op(wb_session_new(), b, "scwbtrajectory::slingshot_lineages",
      inputs = list(model = wb_ref_artifact(id, "model"), min_cells = 1L))
    on.exit(wb_session_discard(run$session))
    out <- run$run$outputs$lineages$table
    labels <- slingshot::slingLineages(native)
    stopifnot(identical(unique(out$lineage), paste0("L", seq_along(labels))))
    for (i in seq_along(labels)) {
      rows <- out[out$lineage == paste0("L", i), ]
      stopifnot(identical(rows$position, seq_along(labels[[i]])),
        identical(rows$cluster, as.character(labels[[i]])))
    }
  }
  models <- scwbTrajectory::wb_list_trajectory_models(b, inspect_payload = TRUE)
  hit <- models[models$artifact_id == receipt$outputs$model$artifact_id, ]
  stopifnot(identical(hit$n_lineages, adopted_meta$n_lineages),
    is.finite(hit$pseudotime_min), is.finite(hit$pseudotime_max),
    identical(actual$model$model_obj, x$obj@misc$slingshot))
  stopifnot(all(c(local_id, receipt$outputs$model$artifact_id) %in% models$artifact_id))
  weights <- scwbTrajectory::wb_trajectory_lineage_weights(b,
    model_ref = receipt$outputs$model$artifact_id)
  stopifnot(identical(weights$value, actual$lineage_weights$value),
    identical(weights$meta$artifact_id, receipt$outputs$lineage_weights$artifact_id))
  paths(local_id, x$other)
  paths(receipt$outputs$model$artifact_id, x$obj@misc$slingshot)
  wb_close_bundle(b)
  message("PASS Slingshot adoption, replay and both retained lineage readers")
}
test()
