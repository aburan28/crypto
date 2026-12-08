# Rust tensor-loop blocking diagnostic

The [report](report.pdf), [chart](chart.svg), and [150 dpi render](chart.png)
show a post-hoc cache-model and instruction-count comparison on 28 previously
inspected S4 cases. The blocked loop reduced modeled L1 misses versus the
reordered loop on all eight larger cases, but increased instructions on eight
of 20 small cases. It is not integrated on this evidence. [pcc:unverified]

The [study](../../research/summation_split_axis_blocked_20261207/) contains
the preregistered inputs, Rust sources, full raw profiles, producer verifier,
mutation control, and benchmark records. These are simulation and instruction
counts on a contended host, not hardware measurements or wall-time evidence.
