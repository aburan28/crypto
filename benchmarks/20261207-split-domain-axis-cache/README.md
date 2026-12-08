# Rust tensor loop-order cache-model diagnostic

This unreviewed model is outside admitted performance results. Across eight
correlated S4 grids, the reordered loop recorded fewer instructions but more
simulated L1 data misses in every case. Candidate/baseline modeled L1 miss
ratios ranged from 1.068 to 24.998, and baseline repeats matched. The model
omits L3 and processor timing effects; it does not establish a hardware or
wall-time regression. `[pcc:unverified]`

The [report](report.pdf), [study and raw profiles](../../research/summation_split_axis_cache_20261207/)
and [benchmark record](../records/20261207T2336Z-split-domain-axis-cache.json)
document inputs, controls, geometry and limitations.
