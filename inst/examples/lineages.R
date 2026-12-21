# A synthetic feature-by-cell count matrix with two groups.
library(scworkbench)
wb_operation_pack_load("scwbTrajectory")
set.seed(42)
b <- wb_init_bundle(tempfile())
cells <- paste0("c", 1:60, "-", rep(1:2, each = 30))
genes <- paste0("g", 1:100)
groups <- rep(c("A", "B"), each = 30)
counts <- matrix(rpois(6000, 3), 100, dimnames = list(genes, cells))
counts[1:10, 1:30] <- counts[1:10, 1:30] + 4
wb_define_cells(b, cells, metadata = data.frame(cell_id = cells, group = groups))
wb_attach_matrix(b, "rna", Matrix::Matrix(counts, sparse = TRUE), feature_type = "gene")
run <- function(name, ..., session = wb_session_new()) {
  z <- wb_session_run_op(session, b, paste0("scwbtrajectory::", name),
                         inputs = list(..., min_cells = 1L))
  stopifnot(length(z$run$outputs) > 0L)
  message("OK ", name)
  z
}
ref <- function(z, key) wb_ref_run(z$run$run_id, key)
time <- seq(0, 1, length.out = length(cells))
coords <- cbind(one = time, two = sin(4 * time), three = cos(4 * time)) +
  matrix(rnorm(180, sd = .012), 60)
rownames(coords) <- cells
wb_add_space(b, "latent", coords)
plot <- coords[, 1:2]
colnames(plot) <- c("x", "y")
wb_add_space(b, "plot", plot)
wb_feature_set_import_list(b, "rna", sets = list(early = genes[1:10], late = genes[11:20]),
                           namespace = "sets", created_by = "example", strict = TRUE,
                           origin = "imported", is_readonly = FALSE)
group <- wb_prim_cell_vector(setNames(groups, cells), "categorical")
pt <- wb_prim_cell_vector(setNames(time, cells), "continuous")
family <- function(key, values) wb_prim_cell_vector_family(rep(key, 60), cells, values)
signal <- family("activity", time + rnorm(60, sd = .1))
# Fit in the original coordinates and draw the fitted lineage in a second space.
clusters <- wb_prim_cell_vector(setNames(rep(c("A","B","C"), each = 20), cells), "categorical")
direct <- run("slingshot", space_2d = "plot", clusters = clusters, start.clus = "A")
fit <- run("slingshot_fit", fit_space = "latent", clusters = clusters,
           start.clus = "A", model_id_out = "lineage")
ordered <- run("trajectory_order", session = fit$session,
  pseudotime = ref(fit, "pseudotime"), weights = ref(fit, "lineage_weights"), key = "L1")
print(ordered$run$outputs$summary$table)
kept <- wb_session_promote_current(b, fit$session, outputs = "model")$promoted
model <- wb_ref_artifact(kept$artifact_id[kept$output == "model"][[1]], "model")
invisible(wb_session_discard(fit$session))
weights <- run("slingshot_lineage_weights", model = model)
display <- run("slingshot_project", model = model, plot_space = "plot")
de <- run("trajectory_de", model = model, matrix = "rna", features = genes[1:5])
smooth <- run("trajectory_smooth", model = model, matrix = "rna",
              features = genes[1:5], n_bins = 6L, min_cells_per_bin = 1L)
signature <- run("trajectory_signature_smooth", model = model, matrix = "rna",
                 feature_set = "early", n_bins = 6L, min_cells_per_bin = 1L)
curve <- run("trajectory_vector_smooth", model = model, signal = signal,
             n_bins = 6L, min_cells_per_bin = 1L)
dynamics <- run("trajectory_signal_dynamics", model = model, signal = signal,
                n_bins = 6L, min_cells_per_bin = 1L, bootstrap_n = 0L)
programs <- run("trajectory_geneset_dynamics", matrix = "rna", model = model,
                namespace = "sets", n_bins = 6L, min_cells_per_bin = 1L,
                bootstrap_n = 0L, n_permutations = 0L)
print(head(smooth$run$outputs$trend_table$table))
wb_close_bundle(b)
