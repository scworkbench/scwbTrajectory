args <- commandArgs(TRUE)
lib <- Sys.getenv("SCWB_LEGACY_LIB")
if (!nzchar(lib)) stop("Set SCWB_LEGACY_LIB to the pinned pre-removal library (6932af64).")
library(scworkbench, lib.loc = lib)
stopifnot("slingshot_adopt" %in% wb_list_ops())
x <- readRDS(args[1])
b <- wb_open_bundle(x$path)
prepared <- wb_slingshot_adoption_model(b, x$model, "umap", x$ref$sha256)
out <- wb_op_slingshot_adopt(b, prepared, prepared$cells,
  wb_ref_entity("external_source", x$ref$source_id))$outputs
wb_close_bundle(b)
saveRDS(out, args[2])
