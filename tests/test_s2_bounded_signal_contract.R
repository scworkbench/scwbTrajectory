test_trajectory_s2_bounded_signal_parity_contract <- function() {
  library(scworkbench)
  ns <- asNamespace('scwbTrajectory')
  dynamics <- get('.trajectory_s2_signal_dynamics', ns)
  vector <- get('.trajectory_s2_vector_model', ns)
  cells <- paste0('cell_', seq_len(24L)); keys <- c('rising', 'falling', 'all_na')
  values <- c(seq(0, 1, length.out = 24), seq(1, 0, length.out = 24), rep(NA_real_, 24))
  signal <- wb_prim_cell_vector_family(rep(keys, each = 24L), rep(cells, 3L), values)
  signal$value[c(2, 35)] <- NA_real_
  source <- list(engine = 'slingshot', axis = data.frame(
    lineage_id = rep(c('L1', 'L2'), each = 24L), cell_id = rep(cells, 2L),
    pseudotime = c(seq(0, 1, length.out = 24), seq(1, 0, length.out = 24))))
  pt <- wb_prim_cell_vector_family(source$axis$lineage_id, source$axis$cell_id, source$axis$pseudotime)
  requests <- list()
  reader <- function(keys, cells) {
    stopifnot(length(keys) == 1L)
    requests[[length(requests) + 1L]] <<- list(keys = keys, cells = cells)
    keep <- signal$key %in% keys & signal$cell_id %in% cells
    wb_prim_cell_vector_family(signal$key[keep], signal$cell_id[keep], signal$value[keep])
  }
  for (selection in list(NULL, 'falling', c('falling', 'rising'))) {
    fixed <- list(effective_cells = cells, signal_keys = selection, n_bins = 5L,
      min_cells_per_bin = 1L, min_bins_observed = 2L, bootstrap_n = 8L, bootstrap_seed = 17L)
    for (source_args in list(list(pseudotime = pt, pseudotime_key = 'L1'), list(model_source = source))) {
      legacy <- do.call(dynamics, c(list(signal = signal), fixed, source_args))
      bounded <- do.call(dynamics, c(list(signal_reader = reader,
        signal_key_axis = keys, signal_cell_axis = cells), fixed, source_args))
      stopifnot(identical(legacy, bounded))
    }
    fixed <- list(source = source, effective_cells = cells, signal_keys = selection,
      n_bins = 5L, min_cells_per_bin = 1L)
    stopifnot(identical(do.call(vector, c(list(signal = signal), fixed)),
      do.call(vector, c(list(signal_reader = reader, signal_key_axis = keys,
        signal_cell_axis = cells), fixed))))
  }
  for (selection in list('all_na', 'unknown', character()))
    stopifnot(inherits(try(dynamics(effective_cells = cells, signal_reader = reader,
      signal_key_axis = keys, signal_cell_axis = cells, pseudotime = pt,
      signal_keys = selection), silent = TRUE), 'try-error'))
  stopifnot(length(requests) > 0L,
    all(vapply(requests, function(x) length(x$keys) == 1L, logical(1))))
  TRUE
}
