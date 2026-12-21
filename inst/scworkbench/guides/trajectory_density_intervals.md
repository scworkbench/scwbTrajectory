# Extract directional density intervals

Use the [synthetic example](../../examples/transitions.R) to follow the two
operations from one retained changepoint fit through two cutoffs.

## Extract intervals

Supply the reviewed `trajectory_order` table and the `trend_density` and
`feature_single_changepoints` outputs of the same fit to
`scwbtrajectory::trajectory_density_intervals`. Preserve the full fitted
population. The runner matches exact cell IDs, sorts assigned cells by rank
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
