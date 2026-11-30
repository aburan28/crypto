# Cyclic pair-support zero-test decoder: exact controlled result

Date: 2026-11-30  
Protocol: [`PROTOCOL.md`](PROTOCOL.md)  
Disposition: **`DENSE_STRUCTURE_STOP`**  
Evidence status: `[pcc:unverified]`

## Result

The square-free pair-support polynomial gives an exact four-summand zero
test, but the tested target matrices do not retain bounded cyclic
displacement rank or sparse two-dimensional Fourier support.

Across three prime fields, four cyclic sizes, two target arms and four sign
blocks, the run produced 96 exact geometry matrices.  All 811 reported zeros
matched the point-keyed pair table and replayed as four factor-base points
summing to the target.  There were zero semantic mismatches and zero replay
failures.  Both full runs are byte-identical and the independent verifier
passes.

The measured geometry medians are:

| target | `d` | min displacement rank | rank / `d` | Fourier support | support / `d^2` |
|---|---:|---:|---:|---:|---:|
| fresh | 8 | 6.0 | 0.7500 | 64 | 1.0000 |
| fresh | 16 | 12.0 | 0.7500 | 256 | 1.0000 |
| fresh | 32 | 26.0 | 0.8125 | 1,024 | 1.0000 |
| fresh | 64 | 50.5 | 0.7891 | 4,096 | 1.0000 |
| planted | 8 | 6.0 | 0.7500 | 64 | 1.0000 |
| planted | 16 | 12.0 | 0.7500 | 256 | 1.0000 |
| planted | 32 | 26.0 | 0.8125 | 1,024 | 1.0000 |
| planted | 64 | 50.5 | 0.7891 | 4,096 | 1.0000 |

The fitted `log2` slopes are 1.0335 for minimum displacement rank and exactly
2.0000 for Fourier support in both target arms.  Thus the rank grows roughly
linearly in `d`, while every tested Fourier coefficient is nonzero.

## Controls

At `d=64`, the shuffled control has median minimum displacement rank 64 and
full Fourier support 4,096.  The geometry retains a modest rank reduction to
50.5, but that is nowhere near the frozen bound of 8.  Across the decision
cells, shuffled/geometry median ratios are 1.3521 for displacement rank and
0.9998 for Fourier support.

The positive cyclic-Hankel control has Hankel displacement rank zero in every
cell.  Its median Fourier support at `d=64` is 63.5 for fresh targets and 64
for planted targets, at most the required `d`.  All matrix ranks agree under
the two pivot orders and every forward/inverse NTT round trip is exact.

The frozen stop thresholds are met in all four target/size decision cells:

| cell | median min-rank / `d` | median support / `d^2` |
|---|---:|---:|
| fresh, `d=32` | 0.8125 | 1.0000 |
| fresh, `d=64` | 0.7891 | 1.0000 |
| planted, `d=32` | 0.8125 | 1.0000 |
| planted, `d=64` | 0.7891 | 1.0000 |

Each is above the preregistered 0.50 stop boundary.  This decides the named
representation, not every coordinate factor base or decomposition algorithm.

## Exact scope

What the experiment establishes:

- `H_X(x(R-P_i-P_j))=0` was an exact zero test on every executed cell when
  paired with the separately handled infinity bit and invalid-row mask;
- the natural cyclic ordering of `g*mu_d` did not give bounded displacement
  rank or `O(d)` Fourier support for that exact zero-test matrix;
- target planting did not change the rank/support conclusion;
- the instrument detected both its low-displacement positive control and its
  entry-shuffled negative control.

What it does not establish:

- no lower bound for all compact indexes, tensor factorizations, coordinate
  changes or algebraic decomposers;
- no asymptotic statement about a growing prime-order curve family;
- no relation-collection, sparse-linear-algebra or end-to-end ECDLP runtime;
- no subexponential algorithm and no `r^(2/5)` claim.

## Reproduction and receipts

```text
g++ -std=c++20 -O3 -Wall -Wextra -Werror -pedantic \
  cyclic_zero_test.cpp -o evidence/cyclic-zero-test
bash run.sh
```

The first attempted implementation used Rust, but this execution environment
had no `rustc`; no experimental cell ran in that attempt.  The first C++
wrapper then stopped before execution because `/usr/bin/time` was absent and
left an empty raw file.  Commit `50c0245ee0` changed only the wrapper to Bash
`time -p`; the mathematical source remained unchanged.  The two admitted
runs then completed in 0.92 and 1.10 seconds on this workspace.  These are
diagnostic L0 wall times, not comparative performance measurements.

```text
source:
1c78d30689b5a2ada7e08a51470ee7b8ed1a806c72c53d92cd7a765e8b8896b8

raw A = raw B:
3cc620ec332c24e06123a33b1ed3750722aece062de4a655d961e7a9d74c1359

summary:
f505f9bc1ecf60f7defb6ad4c713fa6095756670a77eab10fe9b2dfd1c35c5d0

verifier:
8c6b2e4d76418646332434e74131d4dc043b864b2b2244105e70027c8067b7c2
```

The verifier reports `PASS`, 12 metadata cells checked, 811 witnesses
checked, and the same `DENSE_STRUCTURE_STOP` decision.

## Next construction

Full matrix/Fourier rank does not rule out a low **bitwise tensor-train** rank.
The Kummer tower presents an exponent in `t=log2(d)` binary levels; interleave
the bits of `(i,j)` into `t` radix-four digits and measure exact unfolding
ranks across every tower cut.  A bounded bond dimension would support a
hierarchical contraction that is invisible to ordinary matrix and Fourier
rank.  A separately frozen follow-up must compare natural, Gray-coded,
entry-shuffled and rank-one tensor controls and must stop if the central bond
rank grows as `Theta(d)`.
