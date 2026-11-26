# Validate the checked-in current declaration through the public core owner.
# Run after installing the matching core and pack in the intended R library.
library(scworkbench)
path <- system.file("scworkbench", "operation-pack.json", package = "scwbTrajectory")
stopifnot(nzchar(path))
invisible(wb_operation_pack_manifest_validate(path))
invisible(wb_operation_pack_load("scwbTrajectory"))
pack <- wb_operation_pack_inspect("scwbtrajectory")
stopifnot(length(pack$operations) == 33L,
  identical(pack$manifest$schema_version, "scworkbench.operation_pack.current"))
cat("PASS all 33 installed current declarations and explicit activation\n")
