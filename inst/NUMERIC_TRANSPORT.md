# Private changepoint numeric transport v2: isolated adoption

This composition adopts only the independently reviewed changepoint transport
from candidate `11a6f74` on accepted Trajectory `096304e`. Palantir and every
unrelated implementation remain byte-identical to that accepted baseline.
No new PyBench peer is required for this changepoint-only route.

The R producer and embedded Python consumer both use
`scwbtrajectory.changepoint_core.v2`. Responses must match the request protocol;
the changepoint probe also checks the executed script SHA256. Old v1 requests
are refused. Historical bundles/results are not migrated or replayed.

R emits array-protected atomic numeric vectors with jsonlite
`digits=17, always_decimal=TRUE`, avoiding per-value R/jsonlite dispatch.
Finite binary64 inputs, including adjacent doubles, subnormals, DBL_MAX and
negative zero, survive the actual Python float64 decoder bit-for-bit. Double
negative zero has a `-0.0` token; integer controls retain JSON integer types.
Empty/singleton/multiple value arrays retain their shape.

This deliberately changes v1's lossy decimal tokens: more precise inputs can
change thresholds or method outputs and must be compared with exact-value
references, not looser tolerances. Reviewed binary-input results are invariant;
adjacent-double steps and thresholds have explicit intentional differences.
The existing `na="null"` missing/nonfinite error/drop policy is unchanged.

No numerical algorithm, axis mapping, partition schedule, scientific control,
core canonical identity, persistence codec, Palantir code or dependency changes
are included. The extracted precision fixture exercises only the reviewed
changepoint branch; the unrelated Palantir decoder test is excluded.
