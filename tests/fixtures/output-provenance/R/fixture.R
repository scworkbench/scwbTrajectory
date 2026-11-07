.emit <- function(readers, writers, params, context) {
  x <- readers$chunks(cells = context$effective_cells)
  scores <- t(as.matrix(x$values));cells <- as.character(x$cell_id)
  p <- as.double(scores[, 1L]);p <- if(diff(range(p)) == 0) rep(0,length(p)) else (p-min(p))/diff(range(p))
  meta <- list(trajectory_fit_id=params$fit_id,engine="slingshot")
  writers$write_terminal_primitive("signal",scworkbench::wb_prim_cell_vector_family(
    rep(x$feature_id,each=length(cells)),rep(cells,ncol(scores)),as.double(scores)))
  writers$write_terminal_primitive("pseudotime",scworkbench::wb_prim_cell_vector_family(
    rep("L",length(cells)),cells,p,meta=meta))
  writers$write_terminal_primitive("lineage_weights",scworkbench::wb_prim_cell_vector_family(
    rep("L",length(cells)),cells,rep(1,length(cells)),meta=meta))
  writers$write_path_2d_family("curves",scworkbench::wb_prim_path_2d_family(
    rep("L",length(cells)),seq_along(cells),scores[,1L],scores[,2L],meta=meta))
  writers$write_terminal_primitive("summary",scworkbench::wb_prim_obs_table(
    data.frame(n_cells=length(cells)),"provenance_fixture_summary","generic"))
}
register_operation_pack <- function() scworkbench::wb_operation_pack_register(
  system.file("scworkbench","operation-pack.json",package="scwbOutputProvenanceFixture"),
  list(`provenancefixture::emit`=.emit))
