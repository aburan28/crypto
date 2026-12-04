# Dickson pair-norm residue census

Date: 2026-11-30

Protocol: [`PROTOCOL.md`](PROTOCOL.md)

Illustrated proof/cost note: [`ALGEBRA_NOTE.pdf`](ALGEBRA_NOTE.pdf)

Disposition: **`PAIR_NORM_DENSE_STOP`**

Evidence status: `[pcc:unverified]`

## Result

Multiplicatively eliminating the complete first Dickson-pair fibre did not
leave a compact cyclic-character residue in the tested second-pair state.
Every one of the 24 frozen geometry cells has full ordinary rank `n` and full
two-dimensional Fourier support `n^2`.

| target | `n` | fields | rank range | Fourier-support range | support / `n^2` |
|---|---:|---:|---:|---:|---:|
| fresh | 8 | 3 | 8--8 | 64--64 | 1.000 |
| fresh | 16 | 3 | 16--16 | 256--256 | 1.000 |
| fresh | 32 | 3 | 32--32 | 1,024--1,024 | 1.000 |
| fresh | 64 | 3 | 64--64 | 4,096--4,096 | 1.000 |
| planted | 8 | 3 | 8--8 | 64--64 | 1.000 |
| planted | 16 | 3 | 16--16 | 256--256 | 1.000 |
| planted | 32 | 3 | 32--32 | 1,024--1,024 | 1.000 |
| planted | 64 | 3 | 64--64 | 4,096--4,096 | 1.000 |

For every field and target arm, the least-squares `log2` slope of Fourier
support over `n=8,16,32,64` is exactly 2.0. At the decision sizes `n=32,64`,
rank divided by `n` and support divided by `n^2` are both exactly 1.0. These
values pass every threshold in the frozen dense-stop rule.

This closes the direct representation

```text
G_r(B) = product over A in Pair(D_n) of Phi_r(A,B)
```

as a bounded-rank or sparse cyclic-character state on this panel. It does not
prove that every nonlinear elimination, target-specific locator or coordinate
transfer needs quadratic state. [pcc:unverified]

## Exactness and controls

The candidate verified the Dickson recurrence, root distinctness, nonzero
quadratic charts and direct-zero equivalence. The two complete 24-row outputs
are byte-identical. The independently structured Python checker then:
[pcc:unverified]

- rebuilt all upper-triangular positions for `n<=32` and 128 frozen positions
  per `n=64` cell, for 4,968 independently evaluated matrix positions;
- used the closed quadratic resultant for `S4`, generic polynomial reduction
  for `Phi`, and 1,152 generic Sylvester-determinant cross-checks;
- recomputed full matrix ranks in two pivot orders, displacement ranks,
  two-dimensional NTT support and inverse round trips;
- reconstructed fresh targets, reconstructed and replayed every planted
  four-point source, and checked its named `Phi` zero;
- reconstructed the shuffled and exact rank-one character controls; and
- rejected mutations to the field label, size, curve coefficient, seed, row
  count and frozen decision, each with nonzero exit status.

The shuffled controls are also full rank with full Fourier support. Every
character positive control has rank one and Fourier support one, so the
instrument detects the intended compact case.

Planted cells contain at least the named algebraic zero. At `n=8,16,32`, each
field has six unordered distinct-pair zeros. At `n=64`, the counts are 87, 6
and 6 in F0, F1 and F2. Extra zeros, including fresh-arm zeros in F0, are
zeros on the full algebraic Dickson fibre and are not labeled rational
four-point decompositions unless retained curve points replay them.

## Cost accounting

The materialized norm uses exactly

```text
n(n+1)/2 * n(n-1)/2 = (n^4 - n^2)/4
```

`Phi` evaluations per target cell. At `n=64` this is 4,193,280 evaluations.
The direct implementation records 4,195,360 field inversions per cell and
between 221,812,544 and 343,477,984 field multiplications across the three
fields. These are implementation operation counts, not asymptotic evidence
or a comparative benchmark. The implementation deliberately materializes the
whole matrix to measure the state it is testing.

## Receipts and preserved failure

```text
bash run.sh
```

The admitted candidate runs took 10.68 and 10.43 seconds on this workspace;
wall time is diagnostic only. The verifier reports `PASS`, 24 rows, 4,968
rebuilt matrix positions, 1,152 Sylvester checks and the same
`PAIR_NORM_DENSE_STOP` decision.

```text
candidate source:
6e9b1da45f6f40d65f7be030f535ce47d3959fc5b91c76305c017d60fa352724

raw A = raw B:
6754f2fe8342cf32b4fae7dd9f242451f2dcc8777bc10fad29726ab52f8780d4

summary:
1a197bc881661af3396a177c304df66a28c60b53684acbd31ceead4d555a7ac5

verifier:
9fc0a1d8dfb4bbdaf4bb73ff57970378f51f7ef50c21df8df6a507cfcdbbef6c
```

The first independent-checker pass rejected all 1,152 Sylvester comparisons
because its adapter passed the first quadratic high-to-low to a generic
low-to-high polynomial routine. The closed-resultant reconstruction still
matched every candidate entry. Only that adapter was reversed; the complete
checker then passed. This was a verifier implementation failure, not a
scientific cell failure.

Each raw file is 277,242 bytes, above the repository's 64 KiB data-file gate.
The artifact upload was attempted with the pinned AWS CLI but this workspace
has no AWS credentials. Git therefore retains the exact source, regeneration
command, raw hash/size receipt, summaries and mutation rejection receipts,
but not the raw bytes. Running `run.sh` regenerates and checks the two files.

## Claim boundary and next mechanism

The exact product identity uses only that a field has no zero divisors:
`G_r(B)=0` if and only if some factor `Phi_r(A,B)=0`. That proves correctness
of the zero predicate on the enumerated algebraic fibre. [pcc:unverified]
It does not provide
a subquadratic evaluator, witness recovery without scanning `A`, rational-lift
yield, relation rank or an end-to-end ECDLP algorithm. No Lean algorithm proof
is warranted at this stage.

The next experiment must change mechanism. The frozen successor should test a
target-specific elliptic-normal secant locator with an explicit coordinate
query map and witness-recovery path, against a matched random-linear-system
control. It must not merely reorder or refactor these same norm values.
