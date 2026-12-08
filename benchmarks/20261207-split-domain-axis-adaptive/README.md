# Conditional Rust tensor-loop diagnostic

The [report](report.pdf), [chart](chart.svg), and [150 dpi render](chart.png)
show a post-hoc cache-model and instruction comparison on 28 previously
inspected S4 cases. Conditional blocking reduced simulated L1 misses on five
of eight larger cases versus the reordered loop, but used more instructions on
all 20 small cases. This producer-written simulation is not a hardware timing
result and the candidate was not integrated. [pcc:unverified]

The [study](../../research/summation_split_axis_adaptive_20261207/) holds the
Rust sources, full raw profiles, producer verifier, mutation control and
benchmark record.
