# Adapt authenticated family readers to one-key blocks. Legacy direct method
# callers retain their original table path; registered runners pass the reader
# and its authenticated intrinsic axes instead of materializing the family.
.trajectory_s2_signal_blocks <- function(signal, signal_reader, signal_key_axis,
                                         signal_cell_axis, requested, prefix) {
  if (is.null(signal_reader)) {
    .trajectory_kind(signal, "cell_vector_family")
    tbl <- scworkbench::wb_primitive_to_table(signal, include_context = FALSE)
    tbl$key <- as.character(tbl$key); tbl$cell_id <- as.character(tbl$cell_id)
    tbl$value <- suppressWarnings(as.numeric(tbl$value))
    tbl <- tbl[nzchar(tbl$key) & nzchar(tbl$cell_id) & is.finite(tbl$value), , drop = FALSE]
    available <- unique(tbl$key)
    read <- function(key, cells) tbl[tbl$key == key & tbl$cell_id %in% cells,
      c("key", "cell_id", "value"), drop = FALSE]
  } else {
    .trajectory_assert(is.function(signal_reader) && is.character(signal_key_axis) &&
      is.character(signal_cell_axis) && !anyDuplicated(signal_key_axis) &&
      !anyDuplicated(signal_cell_axis), paste0(prefix, ": invalid signal reader axes."))
    read <- function(key, cells) {
      block <- signal_reader(keys = key, cells = cells)
      .trajectory_kind(block, "cell_vector_family")
      tbl <- scworkbench::wb_primitive_to_table(block, include_context = FALSE)
      tbl$value <- suppressWarnings(as.numeric(tbl$value))
      tbl[nzchar(tbl$key) & nzchar(tbl$cell_id) & is.finite(tbl$value),
        c("key", "cell_id", "value"), drop = FALSE]
    }
    available <- character()
    # Only identifier axes and a finite-cell membership vector survive a block.
    finite_cells <- rep(FALSE, length(signal_cell_axis))
    selected <- if (is.null(requested)) signal_key_axis else as.character(unlist(requested, use.names = FALSE))
    for (key in signal_key_axis) {
      block <- read(key, signal_cell_axis)
      if (nrow(block)) available <- c(available, key)
      if (key %in% selected) finite_cells[match(block$cell_id, signal_cell_axis)] <- TRUE
    }
  }
  .trajectory_assert(length(available) > 0L, paste0(prefix, ": signal has no finite rows."))
  if (!is.null(requested)) {
    requested <- unique(as.character(unlist(requested, use.names = FALSE)))
    requested <- requested[!is.na(requested) & nzchar(requested)]
    .trajectory_assert(length(requested) > 0L && !length(setdiff(requested, available)),
      paste0(prefix, ": signal_keys is empty or unknown."))
    available <- available[available %in% requested]
  }
  cells <- if (is.null(signal_reader)) unique(tbl$cell_id[tbl$key %in% available]) else
    signal_cell_axis[finite_cells]
  list(keys = available, cells = cells, read = read)
}
