# scwbTrajectory

[Start here with scwbClient](https://github.com/scworkbench/scwbClient/blob/candidate/release-01/START-HERE.md) · Open a synthetic investigation and compare two analyses.


## Start with scwbClient

Open an existing bundle and inspect a method. The example uses its own synthetic data.

```r
wb <- scwbClient::scwb_open(path, packs = "scwbTrajectory")
wb$guide("slingshot_fit")
wb$example("slingshot_fit")
wb$close()
```

## Pack reference

This explicitly activated R operation pack declares 39 methods at version
0.1.14 under `scworkbench.operation_pack.current`. Installation is inert. Load it
with `wb$activate("scwbTrajectory")`, then inspect each
`scwbtrajectory::` interface before execution. The distribution manifest and installation receipt identify the exact
qualified source; method counts and package versions alone do not establish
replay or numerical equivalence.

For `trajectory_order`, choose a fitted pseudotime family or the progress
key of a scored path. Slingshot also needs lineage weights from the same
fit with the same key. Discovery checks the role of each family. Review
the key separately because path scores also include distances and indices.

The ordered `pseudotime` output preserves native time for assigned cells.
`relative_rank` breaks ties by cell ID. The `membership` output records
assignment status on the full axis. Filter for `assigned` explicitly before
using it to select cells, since `unassigned` is also a nonempty label.

Trajectory statistics accept numeric matrix layers. Choose the scale for
the analysis. Signals, covariates and sequencing depth use continuous
values. Check that the chosen depth measures sequencing depth for the
intended cells. Signal regions, intervals and preranked GSEA treat both
numeric and categorical sample IDs as labels. Occupancy requires
categorical group and sample IDs.

The available methods include the following.

- `trajectory_branch_compare`, `trajectory_route_smooth`, `space_path_score`,
  `space_path_apply`, `space_path_project_2d`, and `space_path_define`;
- `trajectory_segment_from_artifacts`, `trajectory_space_path_segment`,
  `trajectory_segment_join`, and `trajectory_segment_path_join`;
- `trajectory_de`, `trajectory_smooth`, `trajectory_signature_smooth`,
  `trajectory_geneset_dynamics`, `trajectory_vector_smooth`,
  `trajectory_signal_dynamics`, `trajectory_geneset_dynamics_explicit`, and
  `trajectory_signal_dynamics_explicit`;
- `slingshot`, `slingshot_fit`, `slingshot_lineages`, `slingshot_lineage_weights`,
  `slingshot_project`, `monocle3_fit`, `monocle3_project`, `palantir_fit`,
  `palantir_project`, `cell_vector_family_member`, and
  `trajectory_single_changepoint_regions`, `trajectory_density_intervals`, and
  `trajectory_transition_compare`. See the [transition guide](inst/scworkbench/guides/trajectory_transitions.md).

The new signal and enrichment operations are described in
[Trajectory signal and enrichment](inst/scworkbench/TRAJECTORY_SIGNAL_AND_ENRICHMENT.md).
Core supplies scoped readers,
logical input axes, and writers. Callbacks receive no bundle/database handle or
committed model path. Matrix methods scan the complete ordered feature axis in
bounded partitions and apply their original scientific feature selection.

Fitted, display, query, and segment axes have separate scientific roles. Fit
writers declare the fitted subset before cell-indexed siblings; sparse families
and relation writers declare their actual ordered layouts. Segment writers
submit their derived ordered cells through the issued writer. Named checkpoint
axes, optional display/endpoints, and retained artifact collections are declared
scientific dependencies. Their native lifecycle and producer facts participate
in ordinary source validation and provenance. Scientific closures publish
atomically through the existing core owners. The retained invocation records
contain actual source/output references and completion facts.

`trajectory_geneset_dynamics` and `trajectory_signal_dynamics` require a model;
the separate `_explicit` methods require typed pseudotime and its key. The
S2 model extractor accepts authenticated `SlingshotDataSet`, Slingshot-fitted
`SingleCellExperiment`, or `cell_data_set` models. `slingshot_fit` therefore feeds
`trajectory_smooth` directly; `slingshot_project` emits display curves and is
optional for plotting. Exact fitted cell order is checked before extracting
pseudotime. The pack provides `scwbtrajectory::slingshot_adopt` through the generic intake interface. The pack also owns `wb_list_trajectory_models()` and `wb_trajectory_lineage_weights()`.

On staged or reopened Slingshot models, `model$metadata()` returns the
character `trajectory_fit_id` and integer `n_lineages`. Pack adoption also
records the double `coordinate_tolerance` and character `native_fit_sha256`.
The latter corresponds to the legacy `source_object_sha256` computed by
`digest::digest(fit, algo = "sha256", serialize = TRUE)` on the native
SlingshotDataSet. Use `model$source_ref()$sha256` for the registered
source file checksum and `model$cells()` for fitted IDs in order.
A local fit has no registered capture. Inspect retained artifact provenance
with `model$certificate()` and use `wb$replay_adoption(receipt)` to check
the external capture without fitting again.

Use `slingshot_lineages(model = fit$model)` to read the ordered cluster
paths from a fitted model. The `lineages` observation table links each
one-based position and exact cluster identifier to the same lineage key
as the pseudotime and weight families. Inspect the paths before choosing
a branch for `trajectory_order`. See the [worked example](inst/examples/native_lineages.R).

`slingshot_fit` requires `model_id_out`, a distinct operational identifier for
each independent fit (for example `endpoint_fit` and `root_only_fit`). The
identifier is recorded with invocation parameters and preserved for replay.
Supply `seed = 4L` to record a scoped R seed for replay. Omission uses the caller's
random state. See the [fit guide](inst/scworkbench/guides/slingshot_fit.md)
for backend defaults and authenticated native-model inspection.
The source space remains `in_space_id`/`fit_space_id`. Scientific sibling
families use versioned `trajfit_slingshot_v2_` identifiers: SHA-256 of Slingshot's
existing `SlingshotDataSet` scientific representation under a v2 domain. This
retains fitted coordinates, cluster labels, adjacency, ordered lineages, curves
(including pseudotime and weights), and fitting parameters. The full native SCE
is still stored and authenticated byte for byte; incidental SCE/igraph identity
does not determine scientific family equivalence. Equivalent results can have
different model bytes. Changed numerical results remain unequal; stochastic
fits are not promised identical results. Cell and lineage names/orders are
significant; labels or lineage permutations are not canonicalized away.
Historical `trajfit_slingshot_` IDs used serialized model bytes and remain a
separate version. Existing artifacts are not rewritten. New consumers of an
older retained model compute v2 families; do not mix those with historical v1
siblings. Use the original pinned pack for historical family associations/replay. Select
the desired model with `fit$model` for staged chaining
or `wb$get(model_key)` after promotion. Use retained
cluster-vector references (for example from `metadata_cell_vector`) when the
fit must support public provenance replay. Existing
retained models remain readable, but old invocations without `model_id_out`
require their original pinned pack for exact replay.

Both Slingshot fit routes accept optional `omega` (logical), `omega_distance`
(numeric), and `omega_scale`. To reproduce Bdev's automatic outgroup rule,
use `omega = TRUE, omega_scale = 5`. For a fixed outgroup distance, supply
`omega_distance`. Omitted controls use Slingshot's native defaults.

`trajectory_pseudotime_from_cell_vector` copies the finite values of a
promoted continuous scalar pseudotime artifact into an explicitly named lineage.
It retains the scalar producer and publishes input, finite, and missing counts.

`trajectory_occupancy` computes descriptive equal-width pseudotime bin counts
and within-group or within-sample fractions. The selected acceptance ledger
defines the complete query axis, including withheld queries. Pass the retained
`continuous_acceptance` table and `numeric_outputs` family from ReferenceMap,
selecting the corresponding output key. The pseudotime family can omit
withheld cells, but must include every accepted cell (explicit missing values
are allowed). Group and sample labels must cover the entire query axis.

### Retained selections for changepoints

Use one explicit, case-sensitive family key and the retained ranked table.
In this client example, `family_key`, `ranking_key` and `matrix_key` are saved
result keys. Choose the scientific lineage first. Replace `"L1"` with its exact
key and supply the analysis cells in the desired order.

```r
tr <- wb$ops$scwbtrajectory
member <- tr$cell_vector_family_member(family = wb$get(family_key), key = "L1")
time_key <- wb$keep(time = member$vector)$time$key
events <- tr$trajectory_single_changepoint_regions(
  matrix = wb$get(matrix_key), pseudotime = wb$get(time_key),
  selection = wb$get(ranking_key), cell_ids = cells)
```

The vector preserves the member's continuous values, including explicit NA,
in effective cell order. Other keys contribute no cells or values. Use core
with round-trip continuous vector support for full-precision values. The
operation rejects conversion that would create rounding errors.

The optional `selection` input takes a `feature_table` of type
`feature_selection_table`. It must have unique nonempty character `feature_id`,
complete logical `selected` with at least one true row, and unique `rank`
values from one through the row count. The per-feature results follow
increasing selected rank. Every selected ID must exist in the target matrix.
The ranking is a reference and does not restrict cells. Its source matrix
may differ from the analysis matrix, for example when normalizing counts.

Omit both `features` and `feature_set` when supplying `selection`. Without it,
the previous rules apply. Both legacy selectors together request their
intersection, while omitting both selects all features. Only a typed ranking
reference carries the original selecting run into the changepoint ancestry.

For a directional region, pass for example
`region_windows = list(list(region_id = "early", direction = "up", rank_start = 0L, rank_end = 10L))`.
This covers the first ten analysed cells. Ranks start at zero and exclude the
end rank. Each pair of region ID and direction must be unique. Omission covers
the entire analysed axis once for `up` and once for `down`. Both directions
follow `pseudotime_direction` (ascending by default, optionally descending).
Ties use ascending cell ID in either order. The retained `trend_regions` rows
give each resolved interval and its source. `run_summary` records the analysed
cell count, ordering and rank convention. The supplied windows remain in the
run's replay inputs.

Run `Rscript tools/test_retained_selection.R` in the full-stack environment
with scwbClient, scwbRNA and scwbATAC installed. The test reopens the bundle
between producers and checks the dependency graph. Run
`Rscript tools/test_lineage_member.R` for the Slingshot precision check.

### Parallel and restartable changepoints

For a large ranked peak selection, choose a private, persistent scratch directory
outside the bundle. This example uses two worker processes and reports progress.

```r
options(scwbTrajectory.changepoint_checkpoint_dir = "checkpoints/l1-events")
events <- tr$trajectory_single_changepoint_regions(
  matrix = wb$get(matrix_key), pseudotime = wb$get(time_key),
  selection = wb$get(ranking_key), cell_ids = cells,
  chunk_size = 1024L, workers = 2L, checkpoint = TRUE, progress = TRUE)
```

Inspect `events$run_summary$data()` for the analysed and dropped cell counts.
A missing pseudotime excludes that cell from the fit. Its slot in
`events$trend_density` stays missing on the requested axis. Explicitly
restricting the input to assigned cells changes that output axis. Keep
`feature_single_changepoints`, `trend_regions`, `trend_density` and
`run_summary` together. For scans made before 0.1.14 with missing times
on the selected axis, recompute from the inputs even if the run succeeded.

The defaults are serial (`workers = 1L`), with checkpointing and progress off.
Choose 1–61 processes within your CPU and memory allocation. Every nonempty
matrix partition starts a Python request, using at most one worker per selected
feature. Allow memory for the dense selected block, JSON and worker processes.
For small batches process startup can outweigh the savings. Limit threaded
math libraries separately if needed, for example with `OPENBLAS_NUM_THREADS=1`.
`chunk_size` counts matrix rows before selection. Progress messages count
selected features, including dropped records, and identify the probe, feature
scan, global aggregation and output writes. The client heartbeat can also show these
phases between raw matrix reader counts.

To resume, repeat the call with the same directory, inputs, fit settings and
chunk size. You can change `workers` and `progress`. Each completed nonempty
partition saves one checksummed file by atomic rename. Interrupted temporary
files are ignored. The pack always probes Python and reads the matrix again.
It keys reuse on the matrix ID, ordered cells and times, selection, fit policies,
chunk size, pack and bridge versions, probed runtime and exact selected batch
values. Changed batches and corrupt files are recomputed. The global pass
always runs once over all records using the current density settings, threshold
and region windows. The run summary records requested `workers` and
`checkpoint` settings. Reuse counts appear only in live progress. Without a
configured directory the same call recomputes all batches, including during
replay. A configured directory must be writable.

The directory can also be set via `SCWB_TRAJECTORY_CHECKPOINT_DIR`. The R
option takes precedence. Configure it again on a new host. Checkpoints contain
feature identifiers and fitted records. Use trusted storage with atomic renames.
Checksums detect damage and do not authenticate the writer. Remove the directory
when finished or after local changes to dependencies without a version change.
There is no automatic eviction. Remove unused batches and leftover temporary
files after confirming the job and its workers have stopped. Worker errors
can take time to surface while other tasks finish. Abruptly killing a parent
process can leave workers running and temporary bridge files containing matrix
values. Use private temporary storage and manage the entire job together.

### Palantir

Palantir uses the existing private R-to-Python route. `palantir_project` requires
`pickle_execution_trust = "operator_verified_source_v1"`; a matching digest
establishes byte integrity and does not make an untrusted pickle safe to execute.
The private process receives the selected scientific inputs and a checked local
model copy. Configure its interpreter with `SCWORKBENCH_PYBENCH_PYTHON`.

Single change-point computation uses Python `ruptures`. Its interpreter is
`getOption("scwbTrajectory.changepoint_python")`, then
`SCWORKBENCH_CHANGEPPOINT_PYTHON`, then `python3`. The published run summary
reports the actual interpreter and scientific library versions; it does not
silently install or substitute dependencies. Boundary rank `b` precedes the cell
at zero-based rank `b`, and density is aligned to that rank. Region gating uses
the density of its own direction. Missing expression follows the existing
`non_finite_policy`: `drop` records it unanalysed; `error` rejects it.

The original historical numerical fixtures remain evidence with their original
tolerances. A different runtime or selected axis can fail those comparisons;
current-source qualification must report that failure separately from any
same-input comparison with the unchanged original scientific callback.

`space_path_apply` scores selected projected cells against an unchanged stored
linear path. Supply `path`, its original `reference_space`, `query_space`, the
exact fitted PeakVI `model`, and the genuine completed `projection_summary`.
Core authenticates the path producer's original consumed-space content, the
current complete reference content and ordered dimensions, and the completed
PeakVI model/projection association. The historical native input fact records
full content identity; the current descriptor and dimension-order identities
are reported as current facts, rather than invented historical certificates.

The query and reference must expose the same ordered `latent_1` through
`latent_n` coordinates. Display embeddings, renamed dimensions, and the special
two-dimensional `dim1`/`dim2` getter aliases are not accepted. Selection controls
the ordered query cohort; `chunk_size` bounds coordinate reads. The shared
orthogonal linear-segment scorer supplies progress, distance, nearest segment,
and nearest anchor, with optional `score_prefix`. It clamps endpoint projections
and resolves equal distances to the first stored segment or anchor.

The operation emits `path_scores` and `fit_summary` (table type
`space_path_apply_summary`). The summary describes scoring, with actual source
run/output and retained artifact IDs where available. A staged path has no
retained artifact ID yet. Witness metadata accompanies both outputs. The
operation does not alter the path ID, curve, model, or spaces, and performs no
model inference, fitting, or query reprojection. `space_path_score` retains its
existing requirement that the scoring space ID equal the stored path space ID.

Run `Rscript tests/run_contract_tests.R` for the finite current declaration,
projection, segment/atomic-retry, native checkpoint dependencies and original
summary-equation gate. The migration
qualification evidence separately records all 26 public examples, real model
runtimes, historical failures, same-input original-source comparisons, negative
controls and producer-hidden recipients. Historical ABI/prototype test functions
and frozen numerical fixtures remain available in the source as historical
references; the current gate does not claim they pass under the new declaration.
The checked-in declaration is authoritative. `tools/validate_manifest.R` validates
and explicitly loads the installed pair; the retired ABI manifest generators
must not regenerate this current declaration.

Composite identities in 0.1.3 are stable logical labels. The public segment and
path joins resolve omitted or NULL `composite_id` to `composite_L1` and
`composite_path`, respectively, through the existing invocation parameter
validator before execution. Explicit names are preserved in run parameters and
replay. Supply different names when independent composites need distinct labels;
these defaults do not claim unique registry or model identities. Parent fit
compatibility still uses actual authenticated inputs and `trajectory_fit_id`,
never a shared composite label. Outputs retain their composite association;
clock/process-generated labels are no longer emitted. Historical outputs are
unchanged.

The two collection joins opt into core 0.1.7 completed-producer collections.
Declared slots can consume exact completed session outputs or current retained
artifacts through the same authenticated collection owner. Item order, allowed
slot kinds, parent-fit compatibility, derived axes and publication audits remain
strict. Staged inputs carry real producer/receipt facts and no fabricated artifact
or snapshot identity. This opt-in does not change retained-only declarations in
other operation packs.

The 0.1.3 scientific output contract also removes occurrence-only artifact columns
from fitted/bridge segment manifests and both collection manifests. Segment IDs,
order, lineage, content-derived `trajectory_fit_id`, parent fit IDs, normalization,
boundaries and composite labels remain. Core collection witnesses, input/DAG facts
and native provenance retain actual selected producers. Explicit signal/geneset
dynamics curve/dynamics metadata and fit-summary rows omit pseudotime/membership
artifact IDs while keeping source kind, pseudotime keys, lineage and membership
semantics. Shared model-mode diagnostics omit those same formerly empty columns.
Authenticated ancestry readers and all arithmetic/settings remain unchanged;
private method parameters are not scientific payloads. Historical outputs and
receipts are not rewritten and require their original contract for comparison.

Run `Rscript tests/run_slingshot_focused_repairs.R` for the focused 0.1.4
Slingshot fit/smoothing, distinct-fit lifecycle, strict replay, scientific
reference, and authentication checks. This bounded gate requires Slingshot.

## Executable operation examples

* [branches.R](inst/examples/branches.R) — Compare branches and calculate a probability-weighted trend along one route.
* [paths.R](inst/examples/paths.R) — Join separately ordered segments across a bridge and assemble display geometry separately. The tiny checkpoints intentionally exercise the small-set warning.
* [lineages.R](inst/examples/lineages.R) — Fit Slingshot, retain its model, display curves and summarize feature, gene-set and signal changes.
* [signals.R](inst/examples/signals.R) — Retain a continuous vector, analyze occupancy, estimate dynamic signals, test intervals, find breakpoints and run preranked enrichment. Requires fgsea and the changepoint Python backend.
* [models.R](inst/examples/models.R) — Fit and project Monocle3 and Palantir models. Requires the corresponding R and Python backends.
* [transfer.R](inst/examples/transfer.R) — Train a small PeakVI model and score projected cells against a retained reference path. Also requires scwbLatent and its Python environment.

Each script creates a temporary bundle. The small datasets and computation
budgets demonstrate the interfaces. Choose settings appropriate to the
scientific question before analyzing real data.

After installing the pack and its dependencies, run an example from the
repository root in a fresh process.

```sh
Rscript --vanilla inst/examples/branches.R
```

The [operation index](inst/scworkbench/examples.tsv) links every operation
to its installed example. With this pack active, use
`wb$guide("scwbtrajectory::trajectory_branch_compare")` in scwbClient to see the call template,
argument guidance and installed script path.

### Display geometry on a bridge

`trajectory_space_path_segment` obtains progression and distance from
`path_scores`. For endpoint checks, pass the projected curve as `display_path`
or `path`. If both are present the selected ordered curves must agree. Supply
`display_lineage` for curves with multiple keys. Geometry affects endpoint checks
only. The [path example](inst/examples/paths.R) also shows how to join display
curves independently from the cell ordering.

## Installed walkthroughs

Use the qualified name with `wb$guide(operation, format = "list")$walkthrough` to locate the installed copy.

- [`scwbtrajectory::slingshot_fit`](inst/scworkbench/guides/slingshot_fit.md)
- [`scwbtrajectory::trajectory_segment_from_artifacts`](inst/scworkbench/guides/trajectory_segment_from_artifacts.md)
- [`scwbtrajectory::trajectory_segment_join`](inst/scworkbench/guides/trajectory_segment_join.md)
