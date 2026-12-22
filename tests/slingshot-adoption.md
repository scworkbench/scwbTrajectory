# Slingshot adoption

Activate the installed scwbTrajectory pack before importing Seurat data.

```r
wb$activate("scwbTrajectory")
report <- wb$import_seurat(path)
wb$adoption_receipts()
```

The adapter accepts a trusted Seurat object or its RDS. Store a native
`SlingshotDataSet` or a uniquely named list of fits in `misc[["slingshot"]]`.
The complete ordered cell axis must agree with the two-dimensional reduction.
The maximum absolute coordinate difference is 1e-8. When several fits or
spaces match, use `wb$plan_adoption(report$source_ref)` and pass the chosen
selection to `wb$adopt()`. Standalone native RDS intake, changing the
tolerance and fitting only part of the target axis are outside this adapter.

The model, pseudotime, weights, curves and summary publish together. Core
seals the fitted axis for the two cell-indexed companions and retains the
capture identity separately from the native fit digest.

## Migration checks

Install pre-removal core commit 6932af64 into a separate library and point
`SCWB_LEGACY_LIB` to it. Run the following from the pack root with the new
core, client and pack installed.

```sh
Rscript tests/run_slingshot_adoption.R
Rscript tests/run_slingshot_adoption.R --branch
```

Only the reference subprocess loads the original implementation. Both
processes use the same source identity and native fit. The tests trace
Slingshot to reject refitting during adoption and replay.
