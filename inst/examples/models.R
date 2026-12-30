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
wb_close_bundle(b)

wb <- scwbClient::scwb_open(path, packs = "scwbTrajectory")
mono <- wb$ops$monocle3_fit(min_cells = 1L, fit_space = "latent", root_cells = cells[1:3], k = 6L)
draw <- wb$ops$monocle3_project(min_cells = 1L, model = mono$model, plot_space = "plot")
pal <- wb$ops$palantir_fit(min_cells = 1L, fit_space = "latent", root_cell = cells[1],
           terminal_cells = cells[60], dims = 1:3, n_diffusion_components = 3L,
           knn = 8L, n_waypoints = 25L)
# This model was produced in the same session.
projection <- wb$ops$palantir_project(min_cells = 1L, model = pal$model, plot_space = "plot",
                  pickle_execution_trust = "operator_verified_source_v1",
                  min_cells_per_branch = 5L)
print(names(projection))
# Keep the selected result and its dependencies from this comparison.
saved <- wb$keep(projection)
wb$close()
