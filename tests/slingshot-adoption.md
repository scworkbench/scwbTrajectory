# Slingshot adoption candidate

This isolated candidate adds `scwbtrajectory::slingshot_adopt`. Use a trusted Seurat object or RDS with a native `SlingshotDataSet` in `misc[["slingshot"]]` or a uniquely named list of these fits there. The target must be an entire retained two-dimensional reduction with the same ordered cells and maximum absolute coordinate difference at most 1e-8. Multiple matches require selection. The summary and model retain the source-dependent legacy trajectory ID. The unchanged native lineage reader computes its scientific v2 ID from the retained native model.

```r
wb$activate("scwbTrajectory")
report <- wb$import_seurat(path)
```

From the package root after installation, run `Rscript tests/run_slingshot_adoption.R --conversion-only` for direct comparison to core's legacy adopter. The recording writers and prepared reader are unit-test doubles. Run without the flag for the installed activation, retained-model and replay gate. These comparisons require the legacy adopter to remain available.

## SDK requirements observed against d1aeb920

* Run `source("tests/helper_trajectory_fixture.R"); trajectory_activate_pack()` to reproduce the fitted-axis admission failure. The mandatory model closure includes pseudotime, weights, curves and a summary. Only pseudotime and weights have a fitted-cell axis. The SDK currently demands identical lists of fitted-axis and closure siblings.
* The runner requires the authenticated capture ID and SHA-256 through `readers$prepared()$source_id` and `readers$prepared()$source_sha256`. At this revision the prepared reader exposes only the primary path and entry reader. The conversion test removes the SHA-256 to demonstrate refusal. A digest supplied by the source object would be untrusted.

The production adapter calls only the public SDK and pack-local functions. Keep the candidate isolated until the installed gate and release checks pass.
