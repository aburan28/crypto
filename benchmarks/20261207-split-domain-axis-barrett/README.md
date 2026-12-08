# Rust tensor reciprocal reduction diagnostic

The [report](report.pdf), [chart](chart.svg), and [150 dpi render](chart.png)
show a post-hoc instruction and cache-model comparison on 28 previously
inspected S4 cases. On the 20 small cases, reciprocal reduction used fewer
instructions on 12 smaller-field cases and more on eight larger-field cases.
Instruction counts do not price division versus multiplication, and actual
wall-time performance is unmeasured. The candidate was not integrated.
[pcc:unverified]

The [study](../../research/summation_split_axis_barrett_20261207/) holds the
Rust sources, full raw profiles, producer verifier, mutation control and
benchmark record.
