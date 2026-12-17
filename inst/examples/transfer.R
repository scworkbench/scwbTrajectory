# A one-epoch CPU demonstration. The synthetic fit is only a software check.
library(scworkbench)
wb_operation_pack_load("scwbLatent")
wb_operation_pack_load("scwbTrajectory")
b <- wb_init_bundle(tempfile())
reference <- paste0("r", 1:32)
query <- paste0("q", 1:12)
wb_define_cells(b, c(reference, query))
set.seed(28)
for (kind in c("peak", "gene")) {
  for (cells in list(reference, query)) {
    id <- paste(kind, if (identical(cells, reference)) "train" else "new", sep = "_")
    x <- matrix(rpois(40 * length(cells), 2), 40,
                dimnames = list(paste0(kind, 1:40), cells))
    wb_attach_matrix(b, id, Matrix::Matrix(x, sparse = TRUE),
                     feature_type = kind, cell_ids = cells)
  }
}
run <- function(name, ...) {
  z <- wb_session_run_op(wb_session_new(), b, paste0("scwblatent::", name),
                         inputs = list(..., min_cells = 1L))
  stopifnot(length(z$run$outputs) > 0L)
  message("OK ", name)
  z
}
keep <- function(z, key) {
  p <- wb_session_promote_current(b, z$session, outputs = key)$promoted
  stopifnot(all(p$status == "ok"))
  wb_session_discard(z$session)
  p$artifact_id[p$output == key][[1]]
}
# Only authorize deserialization of the models just trained in this example.
trust <- "operator_verified_source_v1"
fit <- run("peakvi_fit", matrix = "peak_train", n_latent = 2L,
           n_hidden = 16L, max_epochs = 1L, use_gpu = FALSE)
id <- keep(fit, "model")
model <- wb_ref_artifact(id, "model")
ref <- wb_art_load(b, id, expected_kind = "model_ref")$model_space_id
projection <- run("peakvi_project", model = model, query_matrix = "peak_new",
                  space_id_out = "query", pickle_execution_trust = trust)
summary_id <- keep(projection, "projection_summary")
# Define a path in the retained reference space, then transfer its geometry.
wb_cell_set_replace(b, "set:start", reference[1:4], source = "example")
wb_cell_set_replace(b, "set:end", reference[25:32], source = "example")
path <- wb_session_run_op(wb_session_new(), b, "scwbtrajectory::space_path_define",
  inputs = list(space = ref, checkpoint_sets = c("set:start", "set:end"),
                n_path_points = 8L, min_cells = 1L))
path_id <- keep(path, "path")
scores <- wb_session_run_op(wb_session_new(), b, "scwbtrajectory::space_path_apply",
  inputs = list(path = wb_ref_artifact(path_id, "path"), reference_space = ref,
    query_space = "query", model = model,
    projection_summary = wb_ref_artifact(summary_id, "projection_summary"), min_cells = 1L))
print(scores$run$outputs$fit_summary$table)
invisible(wb_session_discard(scores$session))
wb_close_bundle(b)
