# These tests consume an existing owned, genuine PeakVI fixture. They never
# train a model or run a projection.
.path_apply_scalar_oracle <- function(query, path, anchors = NULL) {
  if (is.null(anchors)) anchors <- path[c(1L, nrow(path)), , drop = FALSE]
  lengths <- sqrt(rowSums((path[-1L,,drop=FALSE] - path[-nrow(path),,drop=FALSE])^2))
  result <- t(vapply(seq_len(nrow(query)), function(i) {
    distances <- fractions <- numeric(length(lengths))
    for (j in seq_along(lengths)) {
      a <- path[j,]; v <- path[j+1L,] - a
      fractions[j] <- max(0,min(1,sum((query[i,]-a)*v)/sum(v*v)))
      distances[j] <- sqrt(sum((query[i,]-a-fractions[j]*v)^2))
    }
    segment <- which.min(distances)
    anchor <- which.min(vapply(seq_len(nrow(anchors)),function(j)
      sum((query[i,]-anchors[j,])^2),numeric(1)))
    c(progress=(sum(lengths[seq_len(segment-1L)])+fractions[segment]*lengths[segment])/sum(lengths),
      distance=distances[segment],nearest_segment=segment,nearest_anchor=anchor)
  },numeric(4)))
  colnames(result) <- c('progress','distance','nearest_segment','nearest_anchor')
  result
}

test_space_path_apply_scalar_arithmetic <- function() {
  score <- get('.trajectory_score_linear',asNamespace('scwbTrajectory'))
  path <- rbind(c(0,0),c(2,0),c(2,2))
  query <- rbind(c(-1,0),c(0,0),c(1,1),c(2,0),c(2,3),c(3,1))
  actual <- do.call(cbind,score(query,path))
  expected <- .path_apply_scalar_oracle(query,path)
  stopifnot(isTRUE(all.equal(unname(actual),unname(expected),tolerance=1e-12)),
    actual[1,'progress']==0,actual[5,'progress']==1,
    actual[3,'nearest_segment']==1,actual[4,'nearest_segment']==1)
  error <- tryCatch(score(query,rbind(c(0,0),c(0,0))),error=identity)
  stopifnot(inherits(error,'error'),grepl('zero-length',conditionMessage(error),fixed=TRUE))
  invisible(TRUE)
}

.path_apply_case <- function() {
  file <- Sys.getenv('SCWB_TRAJECTORY_PATH_APPLY_STATE')
  stopifnot(nzchar(file),file.exists(file))
  state <- readRDS(file); root <- tempfile('owned-path-apply-')
  fs::dir_copy(state$root,root)
  list(root=root,bundle=wb_open_bundle(root),state=state)
}
.path_apply_close <- function(x,session=NULL) {
  if(!is.null(session))try(wb_session_discard(session),silent=TRUE)
  try(wb_close_bundle(x$bundle),silent=TRUE);unlink(x$root,recursive=TRUE)
}
.path_apply_args <- function(x) {
  f <- x$state$fixture
  list(path=wb_ref_artifact(x$state$path_artifact_id,'path'),
    reference_space=f$reference_space_id,query_space=f$query_space_id,
    model=wb_ref_artifact(f$model_artifact_id,'model'),
    projection_summary=wb_ref_artifact(f$projection_artifact_id,'projection_summary'),
    min_cells=1L,chunk_size=4L)
}

test_space_path_apply_public_arithmetic_selection <- function() {
  x <- .path_apply_case(); current <- wb_session_new()
  on.exit(.path_apply_close(x,current))
  args <- .path_apply_args(x); f <- x$state$fixture
  path_before <- serialize(wb_art_load(x$bundle,x$state$path_artifact_id),NULL)
  points <- get('.trajectory_path_matrix',asNamespace('scwbTrajectory'))(x$state$path)$points
  anchors <- get('.trajectory_anchor_matrix',asNamespace('scwbTrajectory'))(x$state$path)
  expected <- .path_apply_scalar_oracle(f$query_values,points,anchors)
  for(spec in list(list(chunk=1L),list(chunk=4L),list(chunk=8L),
      list(chunk=1L,cells=f$querycells[c(7L,2L,5L)]),list(chunk=4L,cells=f$querycells[4L]))) {
    a <- args;a$chunk_size <- spec$chunk
    if(!is.null(spec$cells))a$cell_ids <- spec$cells
    r <- wb_session_run_op(current,x$bundle,'scwbtrajectory::space_path_apply',inputs=a)
    current <- r$session
    table <- wb_primitive_to_table(r$run$outputs$path_scores,include_context=FALSE)
    cells <- unique(table$cell_id)
    stopifnot(setequal(cells,spec$cells %||% f$querycells),
      identical(unique(table$key),colnames(expected)))
    actual <- matrix(table$value,nrow=length(cells),ncol=4L)
    stopifnot(isTRUE(all.equal(unname(actual),unname(expected[match(cells,f$querycells),,drop=FALSE]),tolerance=1e-12)),
      identical(serialize(wb_art_load(x$bundle,x$state$path_artifact_id),NULL),path_before),
      identical(r$run$outputs$fit_summary$table$path_artifact_id,x$state$path_artifact_id),
      r$run$outputs$fit_summary$table$cells_scored==length(cells))
  }
  old <- wb_session_run_op(current,x$bundle,'scwbtrajectory::space_path_score',
    inputs=list(space=f$reference_space_id,path=args$path,min_cells=1L))
  current <- old$session
  expected_old <- .path_apply_scalar_oracle(f$reference_values,points,anchors)
  stopifnot(isTRUE(all.equal(unname(matrix(old$run$outputs$path_scores$value,ncol=4L)),
    unname(expected_old),tolerance=1e-12)))
  rejected <- wb_operation_pack_sdk_run(x$bundle,'scwbtrajectory::space_path_score',
    list(space=f$query_space_id,path=args$path,min_cells=1L),session=current)
  stopifnot(!rejected$ok,rejected$unchanged,rejected$staging_unchanged,
    grepl('path and scoring space to match',conditionMessage(rejected$error),fixed=TRUE))
  TRUE
}

test_space_path_apply_public_sources_and_rollback <- function() {
  x <- .path_apply_case(); current <- wb_session_new()
  on.exit(.path_apply_close(x,current)); args <- .path_apply_args(x)
  f <- x$state$fixture
  bads <- list(
    list(reference_space=f$query_space_id),list(query_space=f$reference_space_id),
    list(model=wb_prim_model_ref('forged',f$reference_space_id,engine='peakvi')),
    list(projection_summary=wb_art_load(x$bundle,f$projection_artifact_id)),
    list(projection_summary=wb_ref_artifact(x$state$path_summary_artifact_id,'fit_summary')),
    list(path=wb_art_load(x$bundle,x$state$path_artifact_id)))
  for(change in bads) {
    a <- modifyList(args,change)
    failed <- wb_operation_pack_sdk_run(x$bundle,'scwbtrajectory::space_path_apply',a,session=current)
    stopifnot(!failed$ok,failed$unchanged,failed$staging_unchanged)
  }
  for(fault in c('after_first_terminal','before_publication')) {
    failed <- wb_operation_pack_sdk_run(x$bundle,'scwbtrajectory::space_path_apply',args,
      session=current,fault=fault)
    stopifnot(!failed$ok,failed$unchanged,failed$staging_unchanged)
  }
  r <- wb_session_run_op(current,x$bundle,'scwbtrajectory::space_path_apply',inputs=args)
  current <- r$session;before <- wb_operation_pack_sdk_state(x$bundle)
  opts <- options(scworkbench.promotion_transaction_test_hook=function(event,...)
    if(event=='after_payload_move_before_database_commit')stop('PATH_APPLY_ROLLBACK'))
  failed <- tryCatch(wb_session_promote_current(x$bundle,current,
    outputs=list(wb_ref_run(r$run$run_id,'path_scores'))),error=identity,finally=options(opts))
  stopifnot(inherits(failed,'error'),grepl('PATH_APPLY_ROLLBACK',conditionMessage(failed),fixed=TRUE),
    identical(before,wb_operation_pack_sdk_state(x$bundle)))
  kept <- wb_session_promote_current(x$bundle,current,outputs=list(wb_ref_run(r$run$run_id,'path_scores')))
  stopifnot(nrow(kept$promoted)==2L)
  TRUE
}

test_space_path_apply_owned_payload_integrity <- function() {
  x <- .path_apply_case(); current <- wb_session_new()
  on.exit(.path_apply_close(x,current)); args <- .path_apply_args(x)
  # Physical edits are confined to this disposable owned clone. Production
  # callbacks use only issued readers and writers.
  rows <- DBI::dbGetQuery(x$bundle$con,'SELECT space_id,path FROM space_payloads')
  paths <- file.path(x$root,rows$path[match(c(args$reference_space,args$query_space),rows$space_id)])
  model_path <- list.files(file.path(x$root,'artifact_models'),pattern='^model[.]pt$',recursive=TRUE,full.names=TRUE)
  stopifnot(length(model_path)==1L)
  stopifnot(length(paths)==2L,all(file.exists(paths)),file.exists(model_path))
  for(path in c(paths,model_path))local({
    stopifnot(!nzchar(Sys.readlink(path)))
    backup <- tempfile();stopifnot(file.copy(path,backup));mtime <- file.info(path)$mtime
    on.exit({file.copy(backup,path,overwrite=TRUE);Sys.setFileTime(path,mtime);unlink(backup)})
    con <- file(path,'ab');writeBin(as.raw(c(1,2,3,4)),con);close(con)
    failed <- wb_operation_pack_sdk_run(x$bundle,'scwbtrajectory::space_path_apply',args,session=current)
    stopifnot(!failed$ok,failed$unchanged,failed$staging_unchanged)
  })
  local({
    held <- paste0(model_path,'.held');stopifnot(file.rename(model_path,held))
    on.exit(stopifnot(file.rename(held,model_path)))
    failed <- wb_operation_pack_sdk_run(x$bundle,'scwbtrajectory::space_path_apply',args,session=current)
    stopifnot(!failed$ok,failed$unchanged,failed$staging_unchanged)
  })
  local({
    row <- DBI::dbGetQuery(x$bundle$con,'SELECT rowid,value FROM artifact_space_path_rows WHERE artifact_id=? LIMIT 1',params=list(x$state$path_artifact_id))
    stopifnot(nrow(row)==1L)
    on.exit(DBI::dbExecute(x$bundle$con,'UPDATE artifact_space_path_rows SET value=? WHERE rowid=?',params=list(row$value,row$rowid)))
    DBI::dbExecute(x$bundle$con,'UPDATE artifact_space_path_rows SET value=value+1 WHERE rowid=?',params=list(row$rowid))
    failed <- wb_operation_pack_sdk_run(x$bundle,'scwbtrajectory::space_path_apply',args,session=current)
    stopifnot(!failed$ok,failed$unchanged,failed$staging_unchanged)
  })
  r <- wb_session_run_op(current,x$bundle,'scwbtrajectory::space_path_apply',inputs=args)
  current <- r$session
  stopifnot(r$run$outputs$fit_summary$table$cells_scored==8L)
  TRUE
}
