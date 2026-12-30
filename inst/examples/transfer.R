# A one-epoch CPU demonstration. The synthetic fit is only a software check.
library(scworkbench)
path <- tempfile()
b <- wb_init_bundle(path)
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
wb_cell_set_replace(b, "set:start", reference[1:4], source = "example")
wb_cell_set_replace(b, "set:end", reference[25:32], source = "example")
wb_close_bundle(b)

wb <- scwbClient::scwb_open(path, packs = c("scwbLatent", "scwbTrajectory"))
# Authorize only the models just trained here.
trust <- "operator_verified_source_v1"
fit <- wb$ops$peakvi_fit(min_cells = 1L, matrix = "peak_train", n_latent = 2L,
           n_hidden = 16L, max_epochs = 1L, use_gpu = FALSE)
trained <- wb$keep(fit)
model <- trained$model
ref <- trained$space
projection <- wb$ops$peakvi_project(min_cells = 1L, model = model, query_matrix = "peak_new",
                  space_id_out = "query", pickle_execution_trust = trust)
query_fit <- wb$keep(projection)
# Define a path in the retained reference space, then transfer its geometry.
path <- wb$ops$space_path_define(space = ref, checkpoint_sets = c("set:start", "set:end"),
                n_path_points = 8L, min_cells = 1L)
route <- wb$keep(path)
scores <- wb$ops$space_path_apply(path = route$path, reference_space = ref,
    query_space = "query", model = model,
    projection_summary = query_fit$projection_summary, min_cells = 1L)
print(scores$fit_summary$data())
saved <- wb$keep(scores)
wb$close()
