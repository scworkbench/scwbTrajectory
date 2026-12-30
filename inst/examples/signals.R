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
wb_define_cells(b, cells, metadata = data.frame(cell_id = cells, group = groups, time = seq(0, 1, length.out = 60)))
wb_attach_matrix(b, "rna", Matrix::Matrix(counts, sparse = TRUE), feature_type = "gene")
time <- seq(0, 1, length.out = length(cells))
wb_feature_set_import_list(b, "rna", sets = list(early = genes[1:10], late = genes[11:20]),
                           namespace = "sets", created_by = "example", strict = TRUE,
                           origin = "imported", is_readonly = FALSE)
group <- wb_prim_cell_vector(setNames(groups, cells), "categorical")
pt <- wb_prim_cell_vector(setNames(time, cells), "continuous")
family <- function(key, values) wb_prim_cell_vector_family(rep(key, 60), cells, values)
axis <- family("L1", time)
signal <- family("activity", time + rnorm(60, sd = .1))
wb_close_bundle(b)

wb <- scwbClient::scwb_open(path, packs = "scwbTrajectory")
# Small permutation counts keep this demonstration short.
# Retain a continuous metadata vector so that the adapter can verify its origin.
raw <- wb$ops$core$metadata_cell_vector(source_column = "time", vector_name = "ordered",
                                         value_type = "continuous")
kept <- wb$keep(raw)
adapt <- wb$ops$trajectory_pseudotime_from_cell_vector(min_cells = 1L, pseudotime = kept$vector, lineage_key = "L1")
member <- wb$ops$cell_vector_family_member(min_cells = 1L, family = axis, key = "L1")
ledger <- wb_prim_obs_table(data.frame(query_cell_id = cells, output_key = "time",
                                        accepted = TRUE, acceptance_reason = "accepted"))
occupancy <- wb$ops$trajectory_occupancy(min_cells = 1L, pseudotime = axis, pseudotime_key = "L1",
                 group_id = group, mapping_acceptance = ledger, acceptance_output_key = "time")
scores <- wb$ops$trajectory_geneset_scores(min_cells = 1L, matrix = "rna", namespace = "sets",
              feature_sets = c("early","late"), pseudotime = axis,
              pseudotime_key = "L1", adjust_depth = FALSE)
genesets <- wb$ops$trajectory_geneset_dynamics_explicit(min_cells = 1L, matrix = "rna", namespace = "sets",
                pseudotime = axis, pseudotime_key = "L1", n_bins = 6L, min_cells_per_bin = 1L,
                bootstrap_n = 0L, n_permutations = 0L)
signals <- wb$ops$trajectory_signal_dynamics_explicit(min_cells = 1L, signal = signal, pseudotime = axis,
               pseudotime_key = "L1", n_bins = 6L, min_cells_per_bin = 1L, bootstrap_n = 0L)
regions <- wb$ops$trajectory_signal_regions(min_cells = 1L, signal = signal, pseudotime = axis,
               pseudotime_key = "L1", window_width_fraction = .3, min_cells_per_window = 5L,
               adjust_depth = FALSE, n_permutations = 19L)
intervals <- wb$ops$trajectory_signal_intervals(min_cells = 1L, signal = signal, pseudotime = axis,
                 pseudotime_key = "L1", window_width_fraction = .3, min_cells_per_window = 5L,
                 adjust_depth = FALSE, n_permutations = 19L)
cp <- wb$ops$trajectory_single_changepoint_regions(min_cells = 1L, matrix = "rna", pseudotime = pt,
          features = genes[1:5], smooth_window = 3L, window_width = 8L, window_jump = 1L,
          direction_window = 3L, density_smooth_window = 3L)
gsea <- wb$ops$trajectory_preranked_gsea(min_cells = 1L, matrix = "rna", namespace = "sets",
            pseudotime = axis, pseudotime_key = "L1", analysis_scope = "global",
            n_permutations = 19L)
print(head(gsea$global_enrichment$data()))
# Keep the selected result and its dependencies from this comparison.
saved <- wb$keep(gsea)
wb$close()
