library(scworkbench)
invisible(wb_operation_pack_load("scwbTrajectory"))
test_order <- function() {
  path <- tempfile()
  on.exit(unlink(path, recursive=TRUE))
  b <- wb_init_bundle(path)
  ids <- c("z-2","z-10","b","a","c","d")
  wb_define_cells(b, ids)
  time <- wb_prim_cell_vector_family(rep("route",5), ids[1:5], c(1,1,0,3,2), "continuous")
  weights <- wb_prim_cell_vector_family(rep("route",6), rev(ids), c(0,0,.4,1,1,1), "continuous")
  go <- function(...) wb_session_run_op(wb_session_new(),b,"scwbtrajectory::trajectory_order",
    inputs=list(pseudotime=time,key="route",min_cells=1L,...))
  run <- go(weights=weights)
  out <- run$run$outputs
  rows <- out$order$table
  stopifnot(identical(rows$cell_id,ids), identical(as.integer(rows$rank),c(3L,2L,1L,4L,NA_integer_,NA_integer_)),
    all(is.na(rows$pseudotime[5:6])),all(rows$weight[5:6]==0),
    all(rows$tie_size[1:2]==2), out$summary$table$n_assigned==4)
  kept <- wb_session_promote_current(b, run$session, outputs="order")$promoted
  stopifnot(all(kept$status=="ok"),all(c("relative_rank","membership","order","pseudotime","summary") %in% kept$output))
  wb_session_discard(run$session)
  unweighted <- go(cell_ids=ids[c(3,5)])
  stopifnot(all(unweighted$run$outputs$order$table$weight==1),
    identical(as.numeric(unweighted$run$outputs$relative_rank$value),c(0,1)))
  wb_session_discard(unweighted$session)
  wb_close_bundle(b)
  b <- wb_open_bundle(path,read_only=TRUE)
  on.exit(wb_close_bundle(b), add=TRUE, after=FALSE)
  recover <- function(key) wb_art_load(b,kept$artifact_id[kept$output==key])
  stopifnot(identical(as.numeric(recover("relative_rank")$value), c(2/3,1/3,0,1,NA,NA)),
    identical(as.character(recover("membership")$value),rep(c("assigned","unassigned"),c(4,2))),
    identical(as.numeric(recover("pseudotime")$value),c(1,1,0,3,NA,NA)))
  cat("PASS sparse trajectory order, exact ties, subsetting, unit weights and reopen\n")
}
test_order()
