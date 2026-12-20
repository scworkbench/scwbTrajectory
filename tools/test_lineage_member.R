# Real Slingshot smoke test. Requires core with round-trip cell vector support.
library(scworkbench)
wb_operation_pack_load("scwbTrajectory")
test_lineage_member <- function() {
  set.seed(42)
  path <- tempfile("lineages-")
  on.exit(unlink(path, recursive = TRUE))
  b <- wb_init_bundle(path)
  cells <- paste0("c", 1:60, "-1")
  wb_define_cells(b, cells)
  time <- seq(0, 1, length.out = length(cells))
  coords <- cbind(one = time, two = sin(4 * time), three = cos(4 * time)) +
    matrix(rnorm(180, sd = .012), 60)
  rownames(coords) <- cells
  wb_add_space(b, "latent", coords)
  clusters <- wb_prim_cell_vector(setNames(rep(c("A","B","C"), each = 20), cells), "categorical")
  fit <- wb_session_run_op(wb_session_new(), b, "scwbtrajectory::slingshot_fit",
    inputs = list(fit_space = "latent", clusters = clusters, start.clus = "A",
      model_id_out = "lineage", min_cells = 1L))
  kept <- wb_session_promote_current(b, fit$session, outputs = "pseudotime")$promoted
  id <- kept$artifact_id[kept$output == "pseudotime"][[1]]
  wb_session_discard(fit$session)
  wb_close_bundle(b)
  b <- wb_open_bundle(path)
  source <- wb_art_load(b, id)
  rows <- which(source$key == "L1")
  stopifnot(length(rows) > 5)
  cells <- rev(source$cell_id[rows])
  values <- rev(source$value[rows])
  selected <- wb_session_run_op(wb_session_new(), b, "scwbtrajectory::cell_vector_family_member",
    inputs = list(family = wb_ref_artifact(id, "pseudotime"), key = "L1",
      cell_ids = cells, min_cells = 1L))
  retained <- wb_session_promote_current(b, selected$session, outputs = "vector")$promoted
  wb_session_discard(selected$session)
  wb_close_bundle(b)
  b <- wb_open_bundle(path, read_only = TRUE)
  on.exit(wb_close_bundle(b), add = TRUE)
  v <- wb_art_load(b, retained$artifact_id[[1]])
  stopifnot(identical(v$cell_id, cells), identical(as.numeric(v$value), as.numeric(values)),
    identical(v$meta$family_key, "L1"))
  cat("PASS Slingshot lineage member retained in requested order with exact values\n")
}
test_lineage_member()
