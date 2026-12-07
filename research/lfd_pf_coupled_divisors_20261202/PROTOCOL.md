# Amended matched coupled-divisor pilot protocol

The authoritative preregistration is [`protocol.json`](protocol.json), schema
`experiment.protocol/v1`. Validate it with:

```bash
python3 ../crypto-autoresearcher/tools/experiment_protocol.py validate \
  research/lfd_pf_coupled_divisors_20261202/protocol.json
```

## Scope and pre-data amendment

The earlier structural result in `results/structural.json` established five
degrees of freedom for the degree-two presentation and one for degree one. It
did not price a sliced solve. Development-only planted-target smoke calls were
used to set a common finite resource envelope. They are disclosed as
partially in-sample calibration and cannot support the comparative claim.

Version 1 was frozen before any natural target ran. A pre-execution audit then
found repeated-support orientation ambiguity, overlapping timing intervals,
incomplete raw replay, a presence-only external-solver check, and an
unschedulable L2 request. Version 2 prospectively repairs those defects under
amendment `pre-data-l2-floor-and-memory-fit-20261202`. No outcome informed the
amendment. All decisive natural-target streams remain fresh after the v2
freeze.

## Frozen panel

Every curve is `y^2=x^3-3x+b`. The runner recomputes the exact order and its
primality, fixes the oriented smallest-x factor base before targets, and records
the base coordinates and SHA-256.

| p | b values | N values | base size |
|---:|:--|:--|---:|
| 127 | 5, 23, 57 | 127, 127, 109 | 5 |
| 769 | 4, 9, 45 | 739, 719, 809 | 5 |
| 12289 | 15, 21, 28 | 12329, 12491, 12373 | 7 |

There are eight natural and eight planted positive-control targets per curve.
The planted owner tuple and the transient natural-target scalar never enter
system construction, slicing, solver order, or witness recovery.

## Arms, algebra, and support policy

Every target uses the same native Rust F4 visitor, grevlex order, finite-domain
selector policy, one scientific thread, degree cap 8, 100,000 pairs, 250,000
symbolic monomials, a conservative 100,000,000-entry matrix admission cap, and
a 250 ms deadline per attempt.

The matched arms are chained S3, balanced S3, a direct normalized pole-six
function, degree-one internal divisors with poles `(4,3,4,3)`, degree two, and
degree two with explicit shared-minor remainders. Degree one and both
degree-two arms get at most three independently seeded, fully charged slice
attempts. A byte-identical chained-S3 A/A replicate is interleaved on every
natural target.

The degree-two builder uses four degree-two Mumford pairs `(u,v)`, explicit
`v^2-F=w*u` equations, eight oriented `a+bv=q*u` incidences, exact pole
normalization, and five target-blind affine slices. The minors arm adds
`u_U|D12`, `u_V|D14`, `u_W|D23`, and `u_Z|D34`. The expanded Pluecker
identity must contribute zero nonzero equations.

Witnesses are admitted only on the prospectively declared open-support locus:
the target and five boundary x-coordinates are distinct; each internal `u` is
squarefree; internal supports are pairwise coprime and disjoint from every
boundary support. This avoids treating an unoriented norm multiplicity as
cancellation at a named point. Every rejected witness and retry remains in the
cost ledger. No claim is made for the excluded collision locus.

## Accounting, replay, and decision

One raw JSONL row is flushed after every fresh child process, including every
timeout, cap, retry, verifier rejection, child error, and duplicate. Each row
contains construction, solve, witness-recovery/replay time, native field
counters, per-attempt `ru_maxrss`, actual processed degree, and every Macaulay
`(rows,columns,nonzeros)` event.

For an attempt, charged wall time is:

`preprocessing allocation + max(full child wall, construction + max(solver, timeout cap when timed out) + verification)`.

Thus startup, repeated child curve/base setup, serialization, failures, and
glue are charged once without double-counting nested intervals. Relations
contain factor-base and target coefficients, are canonicalized only after
signed curve replay, and are ranked over the prime subgroup order `N`, never
over `p`. An independent raw verifier reconstructs every curve, factor base,
target, schedule, slice, ideal shape, retry decision, relation, duplicate, and
rank update.

A candidate passes only if its natural-target charged-cost/rank ratio to the
fastest complete matched baseline is at most 0.80 and the Bonferroni
family-wise one-sided paired-bootstrap 95% upper bound is below 0.80 at each of
the three sizes. Counted field work must agree in direction; zero rank,
censoring, an invalid relation, worse timeout/resource/memory behavior, missing
L2 admission, or a missing same-input external-solver receipt cannot support a
positive engineering claim. S59 and confirmation require a new frozen
protocol and are forbidden unless this pilot clears every gate.

## Source custody and fixed execution

The freeze uses two published commits. The protocol pins the first commit,
which contains the exact Rust instrument. A later metadata commit contains the
frozen protocol, workflow, and deployment amendment. The build checks out both
exact revisions, compiles a locked static `x86_64-unknown-linux-musl` binary
with Rust 1.99.1 and no default features, embeds the instrument commit, hashes
both source closures, and publishes only a digest-pinned image.

The single measured execution is one zero-retry
`isolab.eks.command-request/v1` Job on `cpu-l2-spot`: four exclusive CPUs,
16 GiB requests equal to limits, `m8a.2xlarge`, isolation profile L2, and an
1,800-second Job deadline. The scientific process is pinned to one allowed
CPU. OIDC checkpoint, budget and pool admission occur before launch. Off-worker
analysis accepts wall evidence only through a receipt binding source,
protocol, binary, image, request, manifest, Job/Pod UIDs, raw bytes, resources,
isolation labels, zero retries, and exit status.

## Commands and external control

The exact run, verification, and analysis argument vectors are recorded in
`protocol.json`; the runner is `examples/lfd_pf_coupled_divisors.rs`. It also
exports byte-identical systems in msolve grammar. msolve, Magma, and Singular
were absent during development. Executable presence has no standing: a
positive fastest-solver gate requires a source/protocol/binary/raw-bound
same-input msolve transcript and receipt.
