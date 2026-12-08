# Rust prefix-local tensor power table diagnostic

The [report](report.pdf), [chart](chart.svg), and [150 dpi render](chart.png)
show a post-hoc cache-model and instruction comparison on 28 previously
inspected S4 cases. The bounded power-table candidate reduced modeled L1 misses
in seven of eight larger cases versus the reordered loop, but used more
instructions on all 20 small cases. It was not integrated on this producer
simulation; actual wall-time performance is unmeasured. [pcc:unverified]

The [study](../../research/summation_split_axis_powertable_20261207/) holds the
Rust sources, full raw profiles, producer verifier, mutation control and
benchmark record.
