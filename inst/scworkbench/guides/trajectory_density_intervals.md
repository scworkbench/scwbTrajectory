# Extract directional density intervals

Use the [synthetic example](../../examples/transitions.R) to follow the two
operations from one retained changepoint fit through two cutoffs.

## Resume a large fit

For `trajectory_single_changepoint_regions`, set
`options(scwbTrajectory.changepoint_checkpoint_dir = "checkpoints/l1-events")`
to a trusted, private location outside the bundle. Pass `workers = 2L`,
`checkpoint = TRUE` and `progress = TRUE` to fit selected features in parallel.
Use fewer processes for small batches or limited RAM. The default is serial
with no checkpoint files or extra messages.

After an interruption repeat the fit with the same inputs, fit settings and
`chunk_size`. The worker count can change. Each matrix block is read again to
validate selected values. Live progress reports reused features. Without a
configured directory the fit recomputes every batch, including during replay.
The global density calculation always runs
once. Keep the four final outputs together. Delete the private checkpoint files
afterwards as they contain feature IDs and fit results.

## Extract intervals

Supply the reviewed `trajectory_order` table and the `trend_density` and
`feature_single_changepoints` outputs of the same fit to
`scwbtrajectory::trajectory_density_intervals`. Preserve the full fitted
population. Supply the two scan outputs as staged or retained references.
Matching axes alone cannot establish that both outputs used the same
smoothing window. Reuse that pair to extract as many cutoffs as needed.
For retained scans the two references must identify one producer in the
same snapshot. Staged scans use matching digests of the method, axis and
results because the density family has no retained artifact yet. Retain
older staged scans before extracting intervals if they lack this digest.

The runner matches exact cell IDs, sorts assigned cells by rank
and checks both cells around each analysed boundary. New fits also retain
a digest of ordered cell IDs and times. Older fits allow only partial order
verification at observed boundaries.

Choose `threshold` in the stored density units. For example, 2 at scale 20
means a scaled value of 2. There is no second multiplication or division.
The runner scans up and down separately, ignoring the combined channel.
It retains each maximal run at or above the cutoff, even if no analysed
feature falls in it. Zero qualifying runs produce typed empty tables.

Each run spans zero-based ranks `[start0, end0_exclusive)`. Endpoint times
refer to the first and last included cells. The earliest maximum supplies
the peak rank. A boundary at b follows b cells and uses the density at rank0
b in the feature's own direction. Only qualified rows enter `membership`.
The `features` table retains the original fit reason and significance columns.
Use `qualified` and `qualification_reason` for the newly supplied threshold.
