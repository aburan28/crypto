# Rust tensor loop-order diagnostic

This unreviewed diagnostic is outside admitted performance results. The
baseline, candidate and baseline repeat recorded 76,207,508, 69,416,834 and
76,207,508 function-inclusive Callgrind instructions across 220 calls per
arm on 20 fixed S4 systems. Full bases matched; the candidate recorded 8.911%
fewer instructions on this panel. The source copies were compiled as sibling
modules and used shared prebuilt helpers. The host was contended, so no
wall-time comparison follows. `[pcc:unverified]`

The [report](report.pdf), [study and raw run](../../research/summation_split_axis_20261207/)
and [benchmark record](../records/20261207T2305Z-split-domain-axis-ir.json)
document the inputs, controls, commands and limitations. The candidate is
experimental and remains subject to a clean source build and review.
