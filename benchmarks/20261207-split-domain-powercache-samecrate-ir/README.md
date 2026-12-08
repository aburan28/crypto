# Rust power-cache same-crate diagnostic

This unreviewed post-hoc control is outside admitted performance results. The
baseline, candidate and baseline repeat recorded 74,656,775, 75,533,673 and
74,656,775 function-inclusive Callgrind instructions over 220 calls per arm
on 20 previously inspected S4 systems. Both versions were compiled as sibling
modules with shared helpers; the candidate recorded 1.175% more instructions.
Full bases matched. The host was contended, so no wall-time comparison follows.
`[pcc:unverified]`

The [report](report.pdf), [study and raw run](../../research/summation_split_powercache_20261207/)
and [benchmark record](../records/20261207T2258Z-split-domain-powercache-samecrate-ir.json)
document the inputs, controls, commands and limitations.
