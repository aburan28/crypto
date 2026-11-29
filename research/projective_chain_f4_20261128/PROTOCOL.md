# Cold projective S3 chain F4 sweep — frozen protocol

Date: 2026-11-29. Draft PR #5485. Freeze this file before the first sweep
record. Standing: producer diagnostic [pcc:unverified].

## Question and sources

Measure the native F4 system made by splitting `S_(m+1)` into normalized
projective `S3` links for `m>=4`. Compare the affine chain on the same targets,
including a forced cancellation that puts one intermediate at infinity. Count
actual solver work, extraction, per-attempt construction, exact verdicts and
useful row rank. Input equation degree and finite root propagation are not F4
cost evidence or an asymptotic bound.

Sources: `research/notes/index-calculus/RESEARCH_PKM_TOWER_ORACLE.md`,
`research/projective_chain_sweep_20261128/PROTOCOL.md` and its finite-root
results, `research/retained_chain_ic_20261109/PROTOCOL.md` (its driver reused
the base across targets and requested unimplemented layouts/charts), Semaev
ePrint 2004/031, and Petit–Kosters–Messeng PKC 2016 §§3–4. The existing
`pkm-semaev` F4 oracle and its exact signed lift are reused. No novelty,
first-fall-degree, or smoothness assumption is made.

## Frozen cells

- Prime-order public toy curves: `(p,a,b,r)=(769,2,5,751)` and
  `(12289,2,28,12373)`. Verify primality, group order and generator order
  before a cell. The generator is the least `x` with a nonzero square-root
  ordinate, choosing the root returned by the native curve implementation.
- Kummer base `prime-kummer:t=T,g=1`, `t in {2,3}`. Retain empty bases.
- `m in {4,5,6,7}`. Compare `mode=projective` and `mode=chain`, both with
  `engine=f4,descent=1,grid_crossover=0,degree=5,max_nnz=1000000`.
- Two target kinds per cell. `cancel`: choose the first base point `P` and
  target `[m-2]P`, with witness `P,-P,P,...,P`. `scalar`: target
  `[(20261129 mod (r-1))+1]G`. If the base is empty, record it and do not
  replace the target or cell. There are 64 planned arm attempts.
- Rank panel: on `(769,t=3,m=4)`, projective mode only, scalar targets
  `[k]G` for `k=1..32`, each in a separate process. These 32 attempts are
  additional to the 64 comparison attempts. Count independent base-column
  rows over `F_r` and check each row against its known scalar, reporting the
  rank among actual accepted rows. Do not extrapolate to full relation rank.
- Seed manifest: deterministic enumeration v1; no random stream, reroll or
  outcome-based parameter replacement.

## Cold boundary and truth

One process handles one arm and one target. It constructs the base and oracle
from scratch, then solves and extracts once. No table, prepared system, factor
base, learned basis, or outcome crosses processes. Report construction,
specialization, solver and extraction counters separately, plus process wall,
peak RSS and exit status. A process has one CPU, 4 GiB memory and a 30-second
wall deadline. No retries. Save every output, timeout and nonzero exit.
The Rust process reads Linux `VmHWM` at exit; a forcibly terminated process
has no trustworthy peak RSS and retains that field as unavailable.

For each process, an independent group-law dynamic program enumerates all
reachable curve points for `m` signed base leaves. It is reference work, not
credited to the F4 arm. An exact signed returned witness must sum to the target.
An uncensored solver verdict must match the reference. Budget, productive
degree, matrix width/NNZ, memory and wall limits are censored, not negative
verdicts. The affine arm may miss a true relation through infinity; retain that
as a chart miss, not as an F4 speedup. Preserve every raw row and source SHA.

The local host is a diagnostic venue. Its wall times are not an admitted
comparison. Before an EKS measurement, check the live shared budget and Spot
capacity, pin the source revision/binary, run matched A/A and isolated arms,
then apply the repository's independent PCC review. If those gates are
unavailable, retain local counters and state the blocked measurement scope.
