# Compare two extractions

Use the [synthetic example](../../examples/transitions.R) to compare two density cutoffs.

For each side, take the three tables (`intervals`, `features` and
`membership`) from a single staged or retained extraction. Reopen them
together even when a repeated extraction produced identical values. The
two sides can use different extractions, thresholds and scans.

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
include every positive overlap within each direction. Inspect feature rows
for direction changes. Unmatched intervals have zero overlap and zero shared members. Touching endpoints produce no link. More than one
link from a left interval indicates a split, and more than one to a right
interval indicates a merge. Unmatched intervals remain visible. Inspect
`member_intersections` by link ID for the shared feature IDs. The summary
counts unique qualified IDs across all runs. Features can qualify on both
sides and move to non-overlapping intervals.
