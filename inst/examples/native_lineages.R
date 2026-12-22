# Synthetic fork. For an existing fit, start at slingshot_lineages.
library(scworkbench)
library(scwbClient)
path <- tempfile()
b <- wb_init_bundle(path)
ids <- paste0("cell", seq_len(36))
labels <- rep(c("root", "left", "right"), each = 12)
xy <- cbind(one = rep(c(0,-2,2), each = 12) + rep(seq(-.2,.2,length.out=12),3),
            two = rep(c(0,2,2), each = 12) + sin(seq_len(36) * .37) * .12,
            three = rep(c(0,-1,1), each = 12) + cos(seq_len(36) * .23) * .11)
rownames(xy) <- ids
wb_define_cells(b, ids, metadata = data.frame(cell_id = ids, group = labels))
wb_add_space(b, "latent", xy)
wb_close_bundle(b)

wb <- scwb_open(path, packs = "scwbTrajectory")
op <- wb$ops$scwbtrajectory
groups <- wb$ops$core$metadata_cell_vector(source_column = "group",
  vector_name = "clusters", value_type = "categorical")
reviewed_ids <- ids[-c(1,2)]
fit <- op$slingshot_fit(fit_space = "latent", clusters = groups$vector,
  start.clus = "root", end.clus = c("left", "right"),
  cell_ids = reviewed_ids, model_id_out = "branches")
stopifnot(setequal(fit$lineage_weights$cells(), reviewed_ids))

paths <- op$slingshot_lineages(model = fit$model)
tab <- paths$lineages$data()
print(tab)
branches <- split(tab, tab$lineage)
matches <- names(Filter(function(x) {
  path <- x$cluster[order(x$position)]
  path[1] == "root" && path[length(path)] == "right"
}, branches))
stopifnot(length(matches) == 1L, matches %in% fit$pseudotime$keys())
wb$keep(groups, fit, paths)
wb$close()
