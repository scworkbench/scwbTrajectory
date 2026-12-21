# Directional density intervals and transition comparison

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

## Compare two extractions

Pass each side's order, intervals, features and membership to
`scwbtrajectory::trajectory_transition_compare`. Use `axis = "rank"` for
identical ordered cell IDs. Use `axis = "relative"` for reviewed, comparably
oriented populations with different cells. Each side uses its own full
assigned count N. Bounds become `[start0/N, end0_exclusive/N)` and boundaries
become b/N. This convention covers the entire unit interval. The order
table's point coordinate rank0/(N−1) is separate. Comparing relative
positions assumes that matched fractions have a meaningful interpretation.

Feature rows cover the union of selected IDs. Shifts are right minus left.
Direction changes require two analysed boundaries. Qualification changes
require two selected features. Missing counterparts remain missing. Links
include every positive overlap, including opposite directions, with a
`same_direction` flag. Touching endpoints produce no link. More than one
link from a left interval indicates a split, and more than one to a right
interval indicates a merge. Unmatched intervals remain visible. Inspect
`member_intersections` by link ID for the shared feature IDs. The summary
counts unique qualified IDs across all runs. Features can qualify on both
sides and move to non-overlapping intervals.
