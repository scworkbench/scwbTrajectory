# A synthetic feature-by-cell count matrix with two groups.
library(scworkbench)
set.seed(42)
path <- tempfile()
b <- wb_init_bundle(path)
cells <- paste0("c", 1:60, "-", rep(1:2, each = 30))
genes <- paste0("g", 1:100)
groups <- rep(c("A", "B"), each = 30)
counts <- matrix(rpois(6000, 3), 100, dimnames = list(genes, cells))
counts[1:10, 1:30] <- counts[1:10, 1:30] + 4
wb_define_cells(b, cells, metadata = data.frame(cell_id = cells, group = groups))
wb_attach_matrix(b, "rna", Matrix::Matrix(counts, sparse = TRUE), feature_type = "gene")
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
wb_close_bundle(b)

wb <- scwbClient::scwb_open(path, packs = "scwbTrajectory")
direct <- wb$ops$slingshot(min_cells = 1L, space_2d = "plot", clusters = clusters, start.clus = "A")
fit <- wb$ops$slingshot_fit(min_cells = 1L, fit_space = "latent", clusters = clusters,
           start.clus = "A", model_id_out = "lineage")
ordered <- wb$ops$trajectory_order(min_cells = 1L, pseudotime = fit$pseudotime, weights = fit$lineage_weights, key = "L1")
print(ordered$summary$data())
saved <- wb$keep(fit)
model <- saved$model
weights <- wb$ops$slingshot_lineage_weights(min_cells = 1L, model = model)
display <- wb$ops$slingshot_project(min_cells = 1L, model = model, plot_space = "plot")
de <- wb$ops$trajectory_de(min_cells = 1L, model = model, matrix = "rna", features = genes[1:5])
smooth <- wb$ops$trajectory_smooth(min_cells = 1L, model = model, matrix = "rna",
              features = genes[1:5], n_bins = 6L, min_cells_per_bin = 1L)
signature <- wb$ops$trajectory_signature_smooth(min_cells = 1L, model = model, matrix = "rna",
                 feature_set = "early", n_bins = 6L, min_cells_per_bin = 1L)
curve <- wb$ops$trajectory_vector_smooth(min_cells = 1L, model = model, signal = signal,
             n_bins = 6L, min_cells_per_bin = 1L)
dynamics <- wb$ops$trajectory_signal_dynamics(min_cells = 1L, model = model, signal = signal,
                n_bins = 6L, min_cells_per_bin = 1L, bootstrap_n = 0L)
programs <- wb$ops$trajectory_geneset_dynamics(min_cells = 1L, matrix = "rna", model = model,
                namespace = "sets", n_bins = 6L, min_cells_per_bin = 1L,
                bootstrap_n = 0L, n_permutations = 0L)
print(head(smooth$trend_table$data()))
# Keep the selected result and its dependencies from this comparison.
saved <- wb$keep(smooth)
wb$close()
