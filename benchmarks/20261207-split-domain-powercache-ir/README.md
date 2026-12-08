# Rust interpolation power-cache diagnostic

This unreviewed diagnostic is outside admitted performance results. The
baseline, candidate and baseline repeat recorded 74,884,376, 75,636,314 and
74,884,376 function-inclusive Callgrind instructions, respectively, across
220 calls per arm on 20 fixed S4 systems. Full basis outputs matched, but the
candidate recorded 1.004% more instructions on this panel and was not
integrated. Compilation boundaries differ and the host was contended; no
wall-time comparison follows. `[pcc:unverified]`

The [report](report.pdf), [study and raw run](../../research/summation_split_powercache_20261207/)
and [benchmark record](../records/20261207T2252Z-split-domain-powercache-ir.json)
document inputs, controls, commands and limitations.
