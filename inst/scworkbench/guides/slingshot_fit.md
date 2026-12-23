# Trajectory Fit-Family Contract

Trajectory lineage labels are scoped to one trajectory fit. A label such as
`L1` is not globally meaningful and must not be used to combine artifacts from
different fits.

## Fit the reviewed cells with scwbClient

Start with a character vector `reviewed_ids` of approved cell IDs after
exclusions. This example uses a bundle at `path`, cluster labels in the
metadata column `group`, a reviewed starting cluster `A`, fitting coordinates
in `latent` and a two-dimensional display in `plot`. Use `cell_ids` for the
vector of barcodes. Reserve `cell_set` for one registered set name.

```r
wb <- scwbClient::scwb_open(path, packs = "scwbTrajectory")
op <- wb$ops$scwbtrajectory
group <- wb$ops$core$metadata_cell_vector(
  source_column = "group", vector_name = "condition",
  value_type = "categorical"
)$vector
fit <- op$slingshot_fit(
  fit_space = "latent", clusters = group, start.clus = "A",
  model_id_out = "lineage", cell_ids = reviewed_ids, seed = 4L
)
stopifnot(setequal(fit$lineage_weights$cells(), reviewed_ids),
          all(fit$pseudotime$cells() %in% reviewed_ids))
fit$pseudotime$keys()
paths <- op$slingshot_lineages(model = fit$model)
print(paths$lineages$data())
```

Read each lineage in increasing `position`. Cluster labels retain their
original spelling. Shared clusters occur in every relevant path. Sorting
clusters by median pseudotime can give a different sequence. If matching
reviewed endpoints, inspect the first and last cluster of each native
lineage and proceed only when the intended path is unambiguous. Keep
the `lineages` table with the fit for the next analyst (`wb$keep(fit, paths)`
after completing downstream calculations).

## Record the fit settings

With `seed = 4L`, the invocation records the integer for replay and sets R's
Mersenne-Twister, Inversion and Rejection generators around the Slingshot call.
Omit `seed` to use the current R random state as before. A separate
`set.seed()` call leaves no seed in the operation parameters. Keep the same
software versions, cell order, cluster labels and endpoints for reproduction.

The pack filters cells before fitting and supplies `clusterLabels` and
`reducedDim = "space"`. Both `start.clus` and `end.clus` default to `NULL`.
The pack defaults to `stretch = 2`, `reweight = TRUE`, `shrink = 1` and
`maxit = 10L`. If supplied, `omega` or `omega_distance` sets Slingshot's
`omega`. The pack forwards `omega_scale` only when supplied.
Other settings such as `extend`, `reassign`, `thresh`, `smoother`,
`shrink.method` and `allow.breaks` follow the installed backend. Inspect the
values Slingshot saved with `slingParams()` below.

## Project the fitted curves and order one lineage

The display may cover more cells than the fit. Projection matches the
fitted cells by ID. Choose the reviewed lineage from the printed keys.
This example requires a single lineage. With multiple lineages, review
the projected curves and set `key` to the exact approved lineage instead
of running the single-lineage check. Passing the same fit to both ordering
inputs selects its pseudotime and lineage weights by role. Repeat
`cell_ids` so cells excluded from fitting stay out of the order table.

```r
projection <- op$slingshot_project(model = fit$model, plot_space = "plot")
keys <- fit$pseudotime$keys()
stopifnot(length(keys) == 1L)
key <- keys[[1L]]
ordered <- op$trajectory_order(
  pseudotime = fit, weights = fit, key = key, cell_ids = reviewed_ids
)
stopifnot(setequal(ordered$order$data()$cell_id, reviewed_ids))
projection$curves$data()
ordered$summary$data()
```

No intermediate `keep()` is needed. To save all these results, review the
plan and publish once before closing. The three fit outputs form one
retention group, and the five ordering outputs form another. Request the
projected curves separately. Saving ends the staging session, so use the
returned references after publication and save their keys for reopening.

```r
wb$plan_keep(fit, group = group, curves = projection$curves,
  order = ordered$order, time = ordered$pseudotime,
  membership = ordered$membership, rank = ordered$relative_rank,
  summary = ordered$summary)
saved <- wb$keep(fit, group = group, curves = projection$curves,
  order = ordered$order, time = ordered$pseudotime,
  membership = ordered$membership, rank = ordered$relative_rank,
  summary = ordered$summary)
saved_keys <- wb$keys(saved)
wb$close()
```

## Inspect the authenticated native model after reopening

Use the saved result keys from the preceding example. Only load a model if
you trust the producer, bundle and R packages. Authentication checks the
stored bytes and provenance. Deserializing untrusted R objects can be unsafe.
Keep the model reference for downstream operations. Inspect its native object
without refitting or modifying the bundle.

```r
wb <- scwbClient::scwb_open(path, read_only = TRUE, packs = "scwbTrajectory")
fit <- wb$reopen(saved_keys)
controls <- fit$model$parameters()
stopifnot(controls$seed == 4L, length(controls$seed) == 1L)
native <- wb$load(fit$model)$model_obj
stopifnot(inherits(native, "SingleCellExperiment"))
times <- slingshot::slingPseudotime(native, na = TRUE)
weights <- slingshot::slingCurveWeights(native, as.probs = FALSE)
paths <- slingshot::slingLineages(native)
labels <- slingshot::slingClusterLabels(native)
coordinates <- slingshot::slingReducedDim(native)
stopifnot(identical(rownames(times), reviewed_ids),
          identical(rownames(weights), reviewed_ids),
          identical(rownames(labels), reviewed_ids),
          identical(rownames(coordinates), reviewed_ids),
          length(paths) == ncol(times), ncol(weights) == ncol(times))
print(controls)
print(slingshot::slingParams(native))
wb$close()
```

Here the fit used every reviewed cell. After additional exclusions compare the
rows with the filtered fitting axis. Native column `i` corresponds to pack
key `paste0("L", i)` within this fit. Preserve missing pseudotimes and the
original curve weights. For an older fit without a recorded seed, omit the
seed assertion. Record the Slingshot version in the fitting environment.

## Fit Identity

Trajectory-producing ops should record a `trajectory_fit_id` on run params and
trajectory-derived primitives/artifacts. For Slingshot this identity binds:

- `model_ref`
- `pseudotime` (`cell_vector_family`)
- `lineage_weights` (`cell_vector_family`)
- projected `curves` (`path_2d_family`)

New Slingshot fits are produced by the explicitly activated scwbTrajectory
operation pack. Its `scwbtrajectory::slingshot_fit` operation derives the fit
identity from the fitted SlingshotDataSet representation. The same identity is
propagated by `scwbtrajectory::slingshot_project` and
`scwbtrajectory::slingshot_lineage_weights`. Historical core runs remain
inspectable without activating the pack; they are not reinterpreted as pack
runs.

## Compatibility Rule

Trajectory-derived artifacts are compatible only when they share:

- the same `trajectory_fit_id`
- the same trajectory engine when recorded
- the same lineage keys when both artifacts expose keys
- compatible cell universes when both artifacts expose cell IDs

Shared lineage labels alone are not sufficient. `L1` from fit X and `L1` from
fit Y must be treated as different biological/geometric objects unless a future
explicit mapping operation records equivalence.

## Validation API

Use:

```r
wb_trajectory_fit_info(bundle, artifact_or_primitive)
wb_trajectory_assert_fit_compatible(bundle, pseudotime, lineage_weights, model, curves)
```

By default, missing `trajectory_fit_id` is conservative and invalid for
cross-artifact trajectory operations. `allow_legacy = TRUE` exists only for
explicit review of old artifacts and emits a warning.

## Safe Slingshot Weight Backfill

Do not backfill accepted lineage weights by refitting. Use the existing accepted
Slingshot `model_ref`:

```r
wb_session_run_op(
  session,
  bundle,
  "scwbtrajectory::slingshot_lineage_weights",
  inputs = list(model = wb_ref_artifact(model_artifact_id, "model"))
)
```

This extracts `slingshot::slingCurveWeights()` from the accepted model payload,
preserving the original `trajectory_fit_id` and lineage mapping.
