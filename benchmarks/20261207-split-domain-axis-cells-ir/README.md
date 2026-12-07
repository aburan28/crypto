# Rust tensor loop-order per-case diagnostic

This unreviewed post-hoc diagnostic is outside admitted performance results.
The candidate recorded fewer function-inclusive Callgrind instructions in
all 20 previously inspected S4 cases, with reductions from 0.533% to 17.958%.
Each repeated baseline matched. One input per field/width cell does not define
a workload distribution, and the contended host prevents a wall-time claim.
`[pcc:unverified]`

The [report](report.pdf), [study and raw profiles](../../research/summation_split_axis_cells_20261207/)
and [benchmark record](../records/20261207T2326Z-split-domain-axis-cells-ir.json)
document the inputs, controls, commands and limitations.
