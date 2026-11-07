# Install tests/fixtures/output-provenance before this focused native contract.
# This check retains its root when requested so a separate R process can retry.
test_trajectory_stable_composite_identity_contract <- function(root = NULL, expect_exact = FALSE) {
  library(scworkbench)
  wb_operation_pack_load('scwbOutputProvenanceFixture');wb_operation_pack_load('scwbTrajectory')
  if(is.null(root)){root<-tempfile('stable-composite-');on.exit(unlink(root,recursive=TRUE),add=TRUE)}
  dir.create(root);b<-wb_init_bundle(file.path(root,'source.bundle'))
  wb_define_cells(b,letters[1:5]);wb_attach_matrix(b,'counts',matrix(as.integer(c(1,5,2,1,3,2,4,1,5,0)),2L,
    dimnames=list(c('g1','g2'),letters[1:5])),feature_type='gene')
  wb_cell_set_add(b,'left',letters[1:3]);wb_cell_set_add(b,'right',letters[3:5])
  stopifnot(wb_finalize_recipient_bundle(b)$ready);wb_close_bundle(b)
  fs::dir_copy(b$dir,file.path(root,'blank.bundle'));b<-wb_open_bundle(b$dir)
  emit<-function(set,id){
    r<-wb_session_run_op(wb_session_new(),b,'provenancefixture::emit',inputs=list(matrix='counts',cell_set=set,fit_id=id,min_cells=1L))
    p<-wb_session_promote_current(b,r$session,outputs=names(r$run$outputs));wb_session_discard(r$session)
    ids<-setNames(as.list(p$promoted$artifact_id),p$promoted$output)
    list(ref=function(name)wb_ref_artifact(ids[[name]],name),run=r$run$run_id)
  }
  left<-emit('set:left','logical_left_fit');right<-emit('set:right','logical_right_fit')
  specs<-function(source,id,order)list(segment_id=id,order=order,lineage='L',source_kind='fitted_model',
    source_engine='slingshot',pseudotime=source$ref('pseudotime'),lineage_weights=source$ref('lineage_weights'))
  segments<-list(specs(left,'left',1L),specs(right,'right',2L))
  paths<-list(list(segment_id='left',order=1L,lineage='L',path=left$ref('curves')),
    list(segment_id='right',order=2L,lineage='L',path=right$ref('curves')))
  args<-list(trajectory_segment_join=list(segments=segments,min_cells=1L),
    trajectory_segment_path_join=list(paths=paths,min_cells=1L,endpoint_qc_action='none'))
  ns<-asNamespace('scworkbench');registry<-get('.wb_operation_pack_registry',ns)
  pack<-registry$packs[['scwbtrajectory']];original<-pack$registration$runners;seen<-list()
  on.exit({pack$registration$runners<-original;registry$packs[['scwbtrajectory']]<-pack},add=TRUE)
  for(operation in names(args))local({
    name<-paste0('scwbtrajectory::',operation);callback<-original[[name]]
    pack$registration$runners[[name]]<<-function(readers,writers,params,context){
      stopifnot(is.character(params$composite_id),length(params$composite_id)==1L,nzchar(params$composite_id))
      seen[[length(seen)+1L]]<<-list(operation=name,pid=Sys.getpid(),name=params$composite_id)
      callback(readers,writers,params,context)
    }
  })
  registry$packs[['scwbtrajectory']]<-pack
  hashes<-function(outputs)vapply(outputs,function(v)get('.wb_prov_payload_identity',ns)(NULL,v)$content_sha256,character(1))
  baseline<-list();plans<-list()
  for(operation in names(args)){
    default<-if(operation=='trajectory_segment_join')'composite_L1' else 'composite_path'
    run<-function(extra=list())wb_session_run_op(wb_session_new(),b,paste0('scwbtrajectory::',operation),inputs=c(args[[operation]],extra))
    r<-run();baseline[[operation]]<-hashes(r$run$outputs)
    stopifnot(identical(r$run$params$composite_id,default));wb_session_discard(r$session)
    r<-run(list(composite_id=NULL));stopifnot(identical(r$run$params$composite_id,default),identical(hashes(r$run$outputs),baseline[[operation]]));wb_session_discard(r$session)
    r<-run(list(composite_id='requested_scientific_label'));stopifnot(r$run$params$composite_id=='requested_scientific_label')
    metas<-lapply(r$run$outputs,function(v)v$meta$trajectory_composite_id)
    stopifnot('requested_scientific_label'%in%unlist(metas));wb_session_discard(r$session)
    r<-run()
    if(operation=='trajectory_segment_join')stopifnot(identical(r$run$outputs$composite_pseudotime_unit_segment$value,c(0,.5,1,1.5,2)))
    p<-wb_session_promote_current(b,r$session,outputs=names(r$run$outputs));wb_session_discard(r$session)
    terminal<-if(operation=='trajectory_segment_join')'composite_manifest' else 'path_manifest'
    id<-p$promoted$artifact_id[p$promoted$output==terminal]
    plans[[operation]]<-wb_target_reproduction_plan(b,paste0('artifact:',id))
  }
  foreign<-emit('set:left','different_actual_fit')
  bad<-args$trajectory_segment_join;bad$segments[[1L]]$lineage_weights<-foreign$ref('lineage_weights')
  error<-tryCatch(wb_session_run_op(wb_session_new(),b,'scwbtrajectory::trajectory_segment_join',inputs=bad),error=identity)
  stopifnot(inherits(error,'error'));cat('EXPECTED_PARENT_REJECTION',conditionMessage(error),'\n')
  stopifnot(grepl('fit famil|different trajectory',conditionMessage(error),ignore.case=TRUE))
  saveRDS(list(args=args,hashes=baseline,pid=Sys.getpid(),seen=seen),file.path(root,'repeat-inputs.rds'))
  saveRDS(plans,file.path(root,'plans.rds'));wb_close_bundle(b)
  replay_results<-list()
  for(operation in names(plans)){
    destination<-file.path(root,paste0(operation,'-replay.bundle'));fs::dir_copy(file.path(root,'blank.bundle'),destination)
    result<-tryCatch(wb_target_execute_plan(plans[[operation]],destination),error=identity)
    if(expect_exact)stopifnot(!inherits(result,'error'),result$status=='promoted_and_verified')
    replay_results[[operation]]<-if(inherits(result,'error'))list(status='PENDING_ANNOTATION_CLEANUP_OR_OWNER_REVIEW',message=conditionMessage(result)) else result
    if(inherits(result,'error'))cat('RECORDED_PENDING_REPLAY_RESULT',operation,conditionMessage(result),'\n')
  }
  jsonlite::write_json(replay_results,file.path(root,'REPLAY_RESULTS.json'),pretty=TRUE,auto_unbox=TRUE)
  jsonlite::write_json(list(status='STABLE_DEFAULT_RECORDED_BEFORE_CALLBACK_PASS',pid=Sys.getpid(),wrong_parent_fit_rejected=TRUE,full_exact_required=expect_exact,seen=seen),file.path(root,'RESULT.json'),pretty=TRUE,auto_unbox=TRUE)
  cat('STABLE_COMPOSITE_DEFAULT_NULL_CUSTOM_SCIENCE_AND_PARENT_GUARDS_PASS\n');TRUE
}
