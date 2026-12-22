library(scworkbench)
library(scwbTrajectory)
cells <- paste0("cell", 1:5)
report_model <- wb_prim_model_ref("umap_test", "umap_test", engine = "synthetic")
report_model$pseudotime_table <- data.frame(
  lineage_id = "L1", cell_id = cells,
  pseudotime = seq(0, 1, length.out = length(cells)),
  stringsAsFactors = FALSE
)
inspected <- scwbTrajectory:::.wb_reporting_trajectory_lineages(report_model)
stopifnot(identical(names(inspected), "L1"),
          identical(as.character(inspected$L1$cell_id), cells),
          identical(as.numeric(inspected$L1$pseudotime),
                    seq(0, 1, length.out = length(cells))))
