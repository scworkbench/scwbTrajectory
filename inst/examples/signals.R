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
wb_define_cells(b, cells, metadata = data.frame(cell_id = cells, group = groups, time = seq(0, 1, length.out = 60)))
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
wb_feature_set_import_list(b, "rna", sets = list(early = genes[1:10], late = genes[11:20]),
                           namespace = "sets", created_by = "example", strict = TRUE,
                           origin = "imported", is_readonly = FALSE)
group <- wb_prim_cell_vector(setNames(groups, cells), "categorical")
pt <- wb_prim_cell_vector(setNames(time, cells), "continuous")
family <- function(key, values) wb_prim_cell_vector_family(rep(key, 60), cells, values)
axis <- family("L1", time)
signal <- family("activity", time + rnorm(60, sd = .1))
# Small permutation counts keep this demonstration short.
# Retain a continuous metadata vector so that the adapter can verify its origin.
raw <- wb_session_run_op(wb_session_new(), b, "metadata_cell_vector",
                         inputs = list(source_column = "time", vector_name = "ordered", value_type = "continuous"))
kept <- wb_session_promote_current(b, raw$session, outputs = "vector")$promoted
invisible(wb_session_discard(raw$session))
adapt <- run("trajectory_pseudotime_from_cell_vector",
             pseudotime = wb_ref_artifact(kept$artifact_id[[1]], "vector"), lineage_key = "L1")
member <- run("cell_vector_family_member", family = axis, key = "L1")
ledger <- wb_prim_obs_table(data.frame(query_cell_id = cells, output_key = "time",
                                        accepted = TRUE, acceptance_reason = "accepted"))
occupancy <- run("trajectory_occupancy", pseudotime = axis, pseudotime_key = "L1",
                 group_id = group, mapping_acceptance = ledger, acceptance_output_key = "time")
scores <- run("trajectory_geneset_scores", matrix = "rna", namespace = "sets",
              feature_sets = c("early","late"), pseudotime = axis,
              pseudotime_key = "L1", adjust_depth = FALSE)
genesets <- run("trajectory_geneset_dynamics_explicit", matrix = "rna", namespace = "sets",
                pseudotime = axis, pseudotime_key = "L1", n_bins = 6L, min_cells_per_bin = 1L,
                bootstrap_n = 0L, n_permutations = 0L)
signals <- run("trajectory_signal_dynamics_explicit", signal = signal, pseudotime = axis,
               pseudotime_key = "L1", n_bins = 6L, min_cells_per_bin = 1L, bootstrap_n = 0L)
regions <- run("trajectory_signal_regions", signal = signal, pseudotime = axis,
               pseudotime_key = "L1", window_width_fraction = .3, min_cells_per_window = 5L,
               adjust_depth = FALSE, n_permutations = 19L)
intervals <- run("trajectory_signal_intervals", signal = signal, pseudotime = axis,
                 pseudotime_key = "L1", window_width_fraction = .3, min_cells_per_window = 5L,
                 adjust_depth = FALSE, n_permutations = 19L)
cp <- run("trajectory_single_changepoint_regions", matrix = "rna", pseudotime = pt,
          features = genes[1:5], smooth_window = 3L, window_width = 8L, window_jump = 1L,
          direction_window = 3L, density_smooth_window = 3L)
gsea <- run("trajectory_preranked_gsea", matrix = "rna", namespace = "sets",
            pseudotime = axis, pseudotime_key = "L1", analysis_scope = "global",
            n_permutations = 19L)
print(head(gsea$run$outputs$global_enrichment$table))
wb_close_bundle(b)
