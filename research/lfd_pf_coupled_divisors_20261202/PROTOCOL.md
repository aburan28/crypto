# Matched coupled-divisor pilot protocol

The authoritative preregistration is [`protocol.json`](protocol.json), schema
`experiment.protocol/v1`. Validate it with:

```bash
python3 ../crypto-autoresearcher/tools/experiment_protocol.py validate \
  research/lfd_pf_coupled_divisors_20261202/protocol.json
```

## Scope and prior observations

The earlier structural result in `results/structural.json` established five
degrees of freedom for the degree-two presentation and one for degree one. It
did not price a sliced solve. Development-only planted-target smoke calls were
then used to set a common finite resource envelope. Those calls are disclosed
in the machine protocol as partially in-sample calibration and cannot support
the comparative claim. All decisive natural-target streams are fresh after
freeze.

## Frozen panel

Every curve is `y^2=x^3-3x+b`. The runner recomputes the exact order and its
primality, fixes the oriented smallest-x factor base before targets, and records
the base coordinates and SHA-256.

| p | b values | N values | base size |
|---:|:--|:--|---:|
| 127 | 5, 23, 57 | 127, 127, 109 | 3 |
| 769 | 4, 9, 45 | 739, 719, 809 | 4 |
| 12289 | 15, 21, 28 | 12329, 12491, 12373 | 7 |

There are eight natural and eight planted positive-control targets per curve.
The planted owner tuple and the transient natural-target scalar never enter
system construction, slicing, solver order, or witness recovery.

## Arms and budgets

Every target uses the same native Rust F4 visitor, grevlex order, finite-domain
selector policy, one thread, degree cap 8, 100,000 pairs, 250,000 symbolic
monomials, a conservative 100,000,000-entry matrix admission cap, and a 250 ms
deadline per attempt.

The arms are chained S3, balanced S3, direct normalized pole-six function,
degree-one internal divisors with poles `(4,3,4,3)`, degree two, and degree two
with explicit shared-minor remainders. Degree one and both degree-two arms get
at most three independently seeded, fully charged slice attempts. A byte-
identical chained-S3 A/A replicate is interleaved on every natural target.

The degree-two builder uses four degree-two Mumford pairs `(u,v)`, explicit
`v^2-F=w*u` equations, eight oriented `a+bv=q*u` incidences, exact pole
normalization, and five target-blind affine slices. The minors arm adds
`u_U|D12`, `u_V|D14`, `u_W|D23`, and `u_Z|D34`. The expanded Pluecker identity
must contribute zero nonzero equations.

## Accounting and decision

One raw JSONL row is flushed after every fresh child process, including every
timeout, cap, retry, verifier rejection, child error, and duplicate. Each row
contains construction/solve/recovery/replay time, native field counters,
per-attempt `ru_maxrss`, actual processed degree, and every Macaulay
`(rows,columns,nonzeros)` event.

Relations contain factor-base and target coefficients, are canonicalized only
after signed curve replay, and are ranked over the prime subgroup order `N`,
never over `p`. Natural targets alone enter the primary statistic. Total cost
per independent relation charges setup plus every attempt and retry; a timeout
costs at least the full deadline.

A candidate passes only if its cost/rank ratio to the fastest complete matched
baseline is at most 0.80 and the Bonferroni family-wise one-sided paired-
bootstrap 95% upper bound is below 0.80 at each of the three sizes. Counted field work
must agree in direction; zero rank, censoring, invalid relations, adverse
timeout/memory behavior, or sub-L2 wall evidence cannot support a pass. S59
and confirmation require a new frozen protocol and are forbidden unless this
pilot clears every gate.

## Frozen commands

The exact run and analysis argv are recorded in `protocol.json`. The runner is
`examples/lfd_pf_coupled_divisors.rs`; it also exports the byte-identical
systems in msolve grammar. msolve, Magma, and Singular were absent during
development, so external fastest-solver qualification remains an explicit
obligation rather than an inferred comparison.
