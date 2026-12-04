# Exact PKM hybrid-slice degree-four study — frozen protocol

**Study ID:** `pkm-solving-degree-four-20261204-v1`  
**Frozen:** 2026-12-04 before implementing or executing the study driver.  
**Status:** unrun. Empirical statements will remain `[pcc:unverified]` until
independent replay.

## Question

Can exact hybrid specialization of the upper Vélu-isogeny levels reduce the
ordinary productive F4 solving degree of the landed positive `m=2`, `t=5`
PKM systems from 5 to 4, while preserving the complete relation pipeline and
charging every branch?

A degree-four result requires actual positive F4 systems with maximum ordinary
productive degree 4. The exact scan may remove negative targets, but those
refusals do not count toward the degree result. Weighted degree, a lower degree
bound that leaves degree-five pairs unresolved, grid recovery after an
undecided F4 call, or a parent solve at degree 5 followed by degree-four
children also does not pass.

## Sources checked before selecting the mechanism

The shared research KB was attempted first with `scripts/research-kb status`,
but this environment has neither the KB executable nor exposed KB MCP tools.
Repository evidence and primary sources are therefore the recorded fallback.

- Petit, Kosters, and Messeng, *Algebraic approaches for the Elliptic Curve
  Discrete Logarithm Problem over prime fields*, PKC 2016, especially
  Sections 3.1–3.4 and Table 5:
  <https://people.maths.ox.ac.uk/petit/files/16PKC_primeECDLP.pdf>. The paper
  defines factor bases through compositions of low-degree maps and reports
  corrected Gröbner degrees of 4 only for its smallest prime-isogeny row, then
  5 across the next isogeny sizes. It leaves the general complexity open.
- Di Muzio and Semaev, *On the solving degree and complexity of Gröbner Basis
  computation over finite fields*, 2026:
  <https://arxiv.org/abs/2611.32456>. The paper distinguishes leading-form
  degree-of-regularity bounds from lower-degree relations created by
  cancellation. This study does not assume those relations exist in PKM; it
  measures the productive degree after exact specialization.
- Semaev, *Summation polynomials and the discrete logarithm problem on elliptic
  curves*, 2004: <https://eprint.iacr.org/2004/031.pdf>. Its `S_3` relation is
  the quartic equation retained in every arm.
- `research/pkm_groebner_speedup_20261126/REPORT.md`: the landed selected
  degree-32 fixture and ordinary solving-degree reduction from 6 to 5.
- `research/pkm_groebner_prescreen_20261203/{PROTOCOL,REPORT}.md`: the exact
  negative-target filter, source-pinned three-seed panel, and the explicit
  boundary that positive systems still have degree 5.
- `src/cryptanalysis/ic_framework/pkm_semaev.rs`: the existing exact
  isogeny-group partition, independent branch solver (`guess=G,inherit=0`),
  solution extraction, and exhaustive small-curve parity controls.

## Mechanism

For `guess=G`, the existing isogeny path applies the first `t-G` Vélu maps to
every factor-base abscissa and partitions the first summand into the resulting
`2^G` fibers. Each fiber is represented by a shorter tower ending at its fixed
image. Solving every branch and taking their union is exact because the fibers
partition the original first-summand carrier.

The frozen ladder is `G = 0,1,2,3,4`. All candidate arms set `inherit=0` so
each branch is processed independently. This prevents the implementation from
first constructing the degree-five parent basis and then reporting only a
child degree. `G=4` creates sixteen branches and leaves a height-one tower for
the first summand; the second summand remains unchanged. Whether this is
enough to reach ordinary degree 4 is the experiment, not an assumption.

## Frozen fixtures and arms

All arms use:

- public synthetic 13-bit instance from `prime_instance_for`;
- factor base `prime-isogeny:t=5,seed=5,aux=ordinary`;
- planted scalar `2261`, supplied only to the pipeline verifier;
- targets `walk`, `max_trials=1000`, incremental Gaussian elimination;
- solver-call budget 5 seconds, degree bound 8, four Rayon threads;
- exact negative filter `prescreen=scan` in every arm; and
- oracle base
  `pkm-semaev:m=2,engine=f4,degree=8,mode=chain,trace=0,prescreen=scan`.

The reference appends `guess=0`. Candidate `G` appends
`guess=G,inherit=0`. The only candidate difference is the exact branch
partition and the resulting independently processed systems.

Development uses seed `20261185` and runs the deterministic order
`G=0,1,2,3,4,4,3,2,1,0`. This duplicated palindrome checks repeatability;
it is not a wall-noise qualification. If no candidate reaches degree 4 with
all gates below, stop and retain the complete ladder.

If one or more candidates pass, select the smallest passing `G` (fixed rule,
not discretion) and confirm it against `G=0` on seeds `20261221` and
`20261276`, two balanced pairs per seed in the order
`reference,candidate,candidate,reference`. Seed `20261185` remains the
development fixture and is not promoted to independent confirmation.

The seed contract is `seed-manifest.json`. No seed, failed arm, timeout,
positive target, or outlier may be replaced.

## Required instrumentation

For every invocation record:

- instance identity, factor-base abscissae, recovered scalar, and final scalar
  check;
- system variables, equations, and equation-degree vector;
- scan calls/rejections/positives;
- exact number of guess branches and F4 branch calls;
- F4 calls, productive solving-degree maximum, pairs above the bound,
  timeouts/oversize calls, multiply-adds, maximum rows/columns/nonzeros;
- full phase GAE and cold wall, with wall explicitly diagnostic; and
- source commit, dirty state, toolchain, command, and executable SHA-256.

The driver must fail closed if a candidate uses inherited parent solving,
falls back from an undecided system to grid extraction, omits a branch, or
does not expose enough counters to establish those facts.

## Correctness and degree-four gates

Every arm must:

1. retain the same instance and 18 factor-base abscissae;
2. recover scalar 2261 and check it by group multiplication;
3. have no cost qualification, timeout, oversize call, unresolved
   above-bound pair, or undecided-grid fallback;
4. report `prescreen_calls = prescreen_rejected + prescreen_positive` and
   positive F4 work;
5. cover exactly `2^G` branches for each positive target in the independent
   candidate path, except that a branch search may stop only after an exact
   carrier witness has been extracted and checked; and
6. agree semantically with the reference on the final scalar, relation-matrix
   rank, and accepted target/relation counts. If branch order changes relation
   order, compare canonical relation rows rather than insertion order.

A candidate passes the degree gate only when every completed positive F4
branch reports ordinary productive solving degree at most 4, at least one
productive degree-4 step occurs, and the aggregate solver maximum is exactly
4 in both development repeats and every confirmation invocation.

Branching cost, setup, scan, F4, extraction, matrix, and verification remain
fully charged. A degree-four pass may still be slower; any cost ratio is
reported separately and cannot be called a cost reduction without its own
qualified protocol.

## Stop and retention rules

- Stop one invocation at 300 seconds or 8 GiB RSS and retain partial output.
- Do not raise the degree, branch, time, memory, or trial bounds after seeing
  an outcome.
- Do not add a second-summand split, alternate monomial order, trace learning,
  or lower-degree generator within this frozen study. Those require a new
  protocol after this ladder is closed.
- Preserve source, binary, raw JSON, stdout/stderr, failed/censored runs, and a
  replay command. Report a bounded failure as such; it is not proof that no
  degree-four PKM presentation exists.
