# Order one reviewed route

> Tip: Use the exact family key and full reviewed cell IDs. Keep the same reviewed axis when comparing two routes.

For a retained Slingshot fit, inspect its paths and choose the lineage that meets the review criteria. If none qualifies, record that decision and stop. Never pick the first lineage by default.

```r
o <- wb$ops$scwbtrajectory$trajectory_order(
  pseudotime = fit$pseudotime, weights = fit$lineage_weights,
  key = reviewed_key, cell_ids = reviewed_ids)
kept <- wb$keep(order = o$order, time = o$pseudotime,
  status = o$membership, position = o$relative_rank, summary = o$summary)
```

For a scored path use its path_scores family and progress key, omitting weights for unit weighting. Missing times or zero weights leave cells unassigned. Ranks start at one. Ties use full IDs in byte order. Relative ranks span zero to one, with a singleton at zero.

Use the assigned membership to select the cells for feature selection and changepoint fitting. Pass the original order to trajectory_density_intervals. Compare the full relative_rank vectors to see which cells entered or left.
