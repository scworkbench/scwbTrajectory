test_typed_selection_contract <- function() {
  trajectory_activate_pack()
  choose <- getFromNamespace(".trajectory_cp_select", "scwbTrajectory")
  extract <- getFromNamespace(".trajectory_family_member", "scwbTrajectory")
  reject <- function(expr, expected) {
    error <- tryCatch(force(expr), error = identity)
    stopifnot(inherits(error, "error"), grepl(expected, conditionMessage(error), fixed = TRUE))
  }
  tab <- data.frame(feature_id = c("b", "a", "other"), rank = c(2L, 1L, 3L),
    selected = c(TRUE, TRUE, FALSE))
  select <- function(x = tab, params = list(), type = "feature_selection_table") {
    choose(list(selection = function() wb_prim_feature_table(x, type),
      feature_sets = function() list()), params, c("b", "a"))
  }
  stopifnot(identical(select(), c("a", "b")))
  reject(select(params = list(features = "a")), "cannot be combined")
  reject(select(params = list(feature_set = "genes")), "cannot be combined")
  reject(select(type = "other"), "table_type")
  reject(select(tab[-1]), "requires feature_id")
  reject(select(transform(tab, rank = c(1L, 1L, 3L))), "permutation")
  reject(select(transform(tab, feature_id = c("a", "a", "c"))), "unique")
  reject(select(transform(tab, selected = TRUE)), "absent from matrix")
  reject(select(transform(tab, selected = FALSE)), "at least one")
  reject(select(transform(tab, selected = c(TRUE, FALSE, NA))), "complete logical")
  reject(select(transform(tab, selected = 1L)), "complete logical")
  sets <- function() list(sets = list(list(feature_set = "S",
    memberships = list(list(feature_id = "b"), list(feature_id = "a")))))
  legacy <- function(...) choose(list(feature_sets = sets), list(...), c("a","b","c"))
  stopifnot(identical(legacy(features = "c"), "c"),
    identical(legacy(feature_set = "S"), c("b","a")),
    identical(legacy(feature_set = "S", features = c("c","a")), "a"),
    identical(legacy(), c("a","b","c")))

  family <- wb_prim_cell_vector_family(c("A","B","A","B","B"),
    c("id-2","id-2","id-1","id-1","id-3"), c(.25, 100, NA, 10, 4))
  member <- extract(family, "A")
  stopifnot(identical(member$cell_id, c("id-2","id-1")),
    identical(as.numeric(member$value), c(.25, NA_real_)),
    identical(member$meta$family_key, "A"))
  for (key in list(NULL, "", " ", NA_character_, c("A", "B")))
    reject(extract(family, key), "exactly one")
  reject(extract(family, "a"), "Unknown family key")
  family$cell_id[3] <- "id-2"
  reject(extract(family, "A"), "unique cell ID")
  family$value_type <- "categorical"
  reject(extract(family, "B"), "continuous")
  TRUE
}

test_trajectory_discovery_contract <- function() {
  x <- trajectory_fixture()
  on.exit(trajectory_close(x), add = TRUE)
  interface <- function(name) wb_op_interface(paste0("scwbtrajectory::trajectory_", name))
  order <- interface("order")
  stopifnot(identical(order$inputs$pseudotime$vector_selection$role, "pseudotime"),
    identical(order$inputs$weights$vector_selection$role, "lineage_weights"))
  for (name in c("branch_compare", "signature_smooth", "geneset_dynamics",
      "geneset_dynamics_explicit", "single_changepoint_regions", "preranked_gsea",
      "geneset_scores"))
    stopifnot(identical(interface(name)$inputs$matrix$matrix_contract$layers, "any"))

  check_values <- function(name, slots, expected) {
    inputs <- interface(name)$inputs
    for (slot in slots) {
      contract <- inputs[[slot]]$vector_contract
      stopifnot(identical(contract$role, "any"),
        identical(unlist(contract$value_kinds, use.names = FALSE), expected))
    }
  }
  for (name in c("geneset_dynamics", "geneset_dynamics_explicit", "geneset_scores"))
    check_values(name, "depth", "continuous")
  for (name in c("vector_smooth", "signal_dynamics", "signal_dynamics_explicit",
      "signal_intervals", "signal_regions"))
    check_values(name, "signal", "continuous")
  for (name in c("signal_intervals", "signal_regions", "preranked_gsea")) {
    check_values(name, c("depth", "covariates"), "continuous")
    check_values(name, "sample_id", c("categorical", "continuous"))
  }
  check_values("occupancy", c("group_id", "sample_id"), "categorical")

  scored <- trajectory_execute_one(x, "space_path_score")
  on.exit(wb_session_discard(scored$session), add = TRUE, after = FALSE)
  path <- wb_ref_run(scored$run$run_id, "path_scores")
  check <- function(result, op, slot, ...) wb_client_compatibility(x$bundle,
    paste0("scwbtrajectory::trajectory_", op), slot, list(...), result$session)
  stopifnot(identical(check(scored, "order", "pseudotime", path = path)$selected, "path"),
    identical(check(scored, "order", "weights", path = path)$status, "incompatible"))
  ordered <- wb_session_run_op(scored$session, x$bundle, "scwbtrajectory::trajectory_order",
    inputs = list(pseudotime = path, key = "p_progress"))
  ref <- function(name) wb_ref_run(ordered$run$run_id, name)
  # A tie-broken rank is not native time. Assignment status also contains
  # nonempty unassigned labels, which membership readers would include.
  stopifnot(identical(check(ordered, "pseudotime_from_cell_vector", "pseudotime",
      time = ref("pseudotime"), rank = ref("relative_rank"))$selected, "time"),
    identical(check(ordered, "signal_regions", "membership",
      status = ref("membership"))$status, "incompatible"))
  TRUE
}
