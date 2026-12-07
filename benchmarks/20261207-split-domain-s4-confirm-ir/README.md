# Native split-domain S4 instruction-count diagnostic

This diagnostic is outside the admitted performance results: it has no
independent replay certificate or matched end-to-end reference. The Rust
baseline and candidate returned identical complete bases on the 20 frozen
confirmation systems. The baseline, candidate and repeated baseline recorded
100,754,454, 73,631,571 and 100,754,454 function-inclusive Callgrind `Ir`,
respectively, over 220 calls per arm. This is 26.92% fewer recorded candidate
instructions on this panel, not a wall-time or end-to-end speedup.
`[pcc:unverified]`

The [report](report.pdf) describes the controls, workload, compilation
boundary and limitations. The [study protocol](../../research/summation_split_groebner_20261207/README.md)
and [raw run](../../research/summation_split_groebner_20261207/reports/run-20261207T2207Z-callgrind-confirmation/)
contain the fixed inputs, Rust verifier, logs and source files. The
[benchmark record](../records/20261207T2207Z-split-domain-s4-confirm-ir.json)
records commands and artifact hashes. The host was contended, so the raw
CSV clock fields must not be used for a timing comparison.
