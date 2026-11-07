# Fixed twelve-cell native input. Smoothing, bootstrap and permutations are off;
# these expectations use bin arithmetic only, with no statistical model fit.
test_trajectory_clean_dynamics_provenance_contract <- function(root = NULL) {
  library(scworkbench);wb_operation_pack_load('scwbTrajectory');wb_operation_pack_load('scwbOutputProvenanceFixture')
  if(is.null(root)){root<-tempfile('clean-dynamics-');on.exit(unlink(root,recursive=TRUE),add=TRUE)}
  dir.create(root);b<-wb_init_bundle(file.path(root,'source.bundle'));cells<-sprintf('c%02d',1:12)
  wb_define_cells(b,cells);wb_attach_matrix(b,'counts',matrix(as.integer(rbind(1:12,12:1)),2L,
    dimnames=list(c('g1','g2'),cells)),feature_type='gene')
  wb_feature_set_import_list(b,'counts',sets=list(rise='g1',fall='g2'),namespace='fixed',origin='imported',is_readonly=FALSE)
  stopifnot(wb_finalize_recipient_bundle(b)$ready);wb_close_bundle(b)
  fs::dir_copy(b$dir,file.path(root,'blank.bundle'));b<-wb_open_bundle(b$dir)
  emit<-function(){
    x<-wb_session_run_op(wb_session_new(),b,'provenancefixture::emit',inputs=list(matrix='counts',min_cells=1L))
    p<-wb_session_promote_current(b,x$session,outputs=names(x$run$outputs));wb_session_discard(x$session)
    id<-setNames(as.list(p$promoted$artifact_id),p$promoted$output)
    list(ref=function(name)wb_ref_artifact(id[[name]],name),run=x$run$run_id)
  }
  first<-emit();second<-emit();ns<-asNamespace('scworkbench')
  hashes<-function(outputs)vapply(outputs,function(v)get('.wb_prov_payload_identity',ns)(NULL,v)$content_sha256,character(1))
  common<-list(pseudotime_key='L',n_bins=6L,min_cells_per_bin=1L,min_bins_observed=2L,smooth_method='none',bootstrap_n=0L,min_cells=1L)
  args<-function(kind,producer){
    x<-c(list(pseudotime=producer$ref('pseudotime'),membership=producer$ref('membership')),common)
    if(kind=='signal')c(list(signal=first$ref('signal')),x) else c(list(matrix='counts',namespace='fixed',min_set_size=1L,n_permutations=0L,chunk_size=2L),x)
  }
  plans<-list();results<-list()
  for(kind in c('signal','geneset')){
    op<-paste0('scwbtrajectory::trajectory_',kind,'_dynamics_explicit')
    a<-wb_session_run_op(wb_session_new(),b,op,inputs=args(kind,first))
    c<-wb_session_run_op(wb_session_new(),b,op,inputs=args(kind,second))
    stopifnot(identical(hashes(a$run$outputs),hashes(c$run$outputs)))
    for(value in a$run$outputs)stopifnot(!any(c('pseudotime_artifact_id','membership_artifact_id')%in%names(value$meta)))
    stopifnot(!any(c('pseudotime_artifact_id','membership_artifact_id')%in%names(a$run$outputs$fit_summary$table)))
    curves<-a$run$outputs[[if(kind=='signal')'signal_table' else 'signature_table']]$table
    key<-if(kind=='signal')'signal_key' else 'feature_set'
    up<-if(kind=='signal')'g1' else 'rise';down<-if(kind=='signal')'g2' else 'fall'
    print(curves[,c(key,'bin','pseudotime','value','n_cells')])
    saveRDS(a$run$outputs,file.path(root,paste0(kind,'-observed-outputs.rds')))
    stopifnot(identical(as.double(curves$value[curves[[key]]==up]),c(1.5,3.5,5.5,7.5,9.5,11.5)),
      identical(as.double(curves$value[curves[[key]]==down]),c(11.5,9.5,7.5,5.5,3.5,1.5)),
      all(curves$lineage_id=='L'),all(a$run$outputs$fit_summary$table$pseudotime_source_kind=='cell_vector_family'))
    wb_session_discard(c$session)
    # A completed staged pseudotime/membership must yield the same canonical
    # science; native input/run provenance carries its genuine occurrence.
    stage<-wb_session_run_op(wb_session_new(),b,'provenancefixture::emit',inputs=list(matrix='counts',min_cells=1L))
    staged_args<-args(kind,first);staged_args$pseudotime<-wb_ref_run(stage$run$run_id,'pseudotime');staged_args$membership<-wb_ref_run(stage$run$run_id,'membership')
    staged<-wb_session_run_op(stage$session,b,op,inputs=staged_args)
    stopifnot(identical(hashes(a$run$outputs),hashes(staged$run$outputs)))
    wb_session_discard(staged$session)
    bad<-args(kind,first);bad$pseudotime_key<-'missing_lineage'
    error<-tryCatch(wb_session_run_op(wb_session_new(),b,op,inputs=bad),error=identity)
    stopifnot(inherits(error,'error'))
    p<-wb_session_promote_current(b,a$session,outputs=names(a$run$outputs));wb_session_discard(a$session)
    artifact<-p$promoted$artifact_id[p$promoted$output=='fit_summary']
    plans[[kind]]<-wb_target_reproduction_plan(b,paste0('artifact:',artifact))
    results[[kind]]<-list(equal_different_occurrences=TRUE,equal_staged_retained=TRUE,known_bin_values=TRUE)
  }
  saveRDS(plans,file.path(root,'plans.rds'));stopifnot(wb_finalize_recipient_bundle(b)$ready);wb_close_bundle(b)
  for(kind in names(plans)){
    path<-file.path(root,paste0(kind,'-replay.bundle'));fs::dir_copy(file.path(root,'blank.bundle'),path)
    replay<-wb_target_execute_plan(plans[[kind]],path)
    stopifnot(replay$status=='promoted_and_verified',all(replay$verification$replay_equivalence_policy=='exact_canonical_value'))
    jsonlite::write_json(replay,file.path(root,paste0(kind,'_REPLAY.json')),pretty=TRUE,auto_unbox=TRUE)
    cat('CLEAN_DYNAMICS_EXACT_REPLAY_PASS',kind,'\n')
  }
  jsonlite::write_json(list(status='CLEAN_DYNAMICS_NATIVE_PARITY_AND_EXACT_REPLAY_PASS',scientific_fits=0,results=results),
    file.path(root,'RESULT.json'),pretty=TRUE,auto_unbox=TRUE)
  cat('CLEAN_DYNAMICS_SOURCE_AUTHORITY_AND_KNOWN_BIN_VALUES_PASS\n');TRUE
}
