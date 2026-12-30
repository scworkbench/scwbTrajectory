# scwbTrajectory 0.1.14

- Keep cell identifiers paired with their pseudotimes when a changepoint
  scan excludes missing times. Earlier scans with missing times on the
  selected axis may have failed late or reported incorrect finite times.
  Recompute affected scans and dependent intervals.

- Require one completed scan for density and changepoints, and one
  extraction per comparison side for intervals, features and membership.
  Staged and retained references are supported. Each comparison side
  can still use a different run.

# scwbTrajectory 0.1.13

- Record an optional R seed for Slingshot fit replay. The installed guide
  covers trusted native-model inspection and backend defaults. Search intent
  includes Slingshot algorithms and ruptures Window.
- Add optional parallel workers, restartable feature batches and phase messages
  to `trajectory_single_changepoint_regions`. The default remains serial.
  The run summary records requested workers and checkpoint settings.
  Reuse counts appear only in live progress for consistent replay.

# scwbTrajectory 0.1.12

- Rank one reviewed lineage or path, preserving unassigned cells and exact tie diagnostics.
- Extract directional density intervals from retained changepoints and compare two interval results by rank or relative position.
- Record density scale and fitted axis identity on new directional density families.

# scwbTrajectory 0.1.11

- Pass a ranked feature table directly as `selection` to single changepoint
  detection. Retained references preserve the selecting operation.
- Select an explicit continuous family key with `cell_vector_family_member`
  and retain the resulting vector for scalar consumers.

# scwbTrajectory 0.1.9

- Port gene-set scores, depth diagnostics, signal intervals and their
  signal-regions alias, preranked GSEA, scalar pseudotime adaptation,
  and support-aware descriptive occupancy to the current SDK.
- Enable optional gene-level depth adjustment in both gene-set dynamics
  operations. Existing calls continue to use raw scores by default.
- Expose Slingshot's automatic outgroup control as `omega` and its fixed
  distance as `omega_distance`. Both fit routes also accept `omega_scale`.
- Require fgsea 1.34.2 for the preranked GSEA operation.

# scwbTrajectory 0.1.6

- Add `space_path_apply` for selected query cells projected by the exact retained
  PeakVI model into the original fitted coordinate frame. Core-issued completed
  producer witnesses bind the stored path to its original consumed reference
  content and bind the query to its genuine model/projection summary.
- Reuse unchanged linear path scoring arithmetic and emit the existing compact
  cell-vector-family kind plus a source-bearing scoring summary. The stored path,
  model, and spaces remain unchanged; applying the path performs no inference,
  fitting, or projection. Existing `space_path_score` frame-ID checks remain.
- Require scworkbench 0.1.12 for scoped consumed-space binding and authenticated
  computed axes on compact rectangular families.
