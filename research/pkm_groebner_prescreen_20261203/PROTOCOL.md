# Exact `m=2` PKM prescreen — frozen protocol

**Study ID:** `pkm-groebner-prescreen-20261203-v1`  
**Frozen:** 2026-12-03 before implementation measurements or benchmark runs.  
**Status:** development passed on source-pinned run 47032483190; frozen
confirmation passed on source-pinned run 47040307996. See `REPORT.md`.
Empirical statements remain `[pcc:unverified]` until independent replay.

## Question and mechanism

For `m=2`, each target asks whether some unordered pair of factor-base
abscissae satisfies `S₃(x₁,x₂,x_R)=0`.  With `x₁=v` fixed, this is a
quadratic in `x₂`; the existing native `engine=scan` enumerates `v ∈ V`,
extracts all field roots, and hash-tests them in `V`.

The candidate adds `prescreen=scan` to the F4 engine.  It runs that exact scan
first and:

1. returns `None` without F4 iff the scan solution set is empty;
2. otherwise runs the unchanged F4 system, extraction, lift, relation, matrix,
   recovery, and verification path; and
3. never supplies a scan root to F4 or changes F4's equations, ordering, degree
   bound, trace policy, or extracted relation order.

This is an exact negative-target filter, not a new Gröbner algorithm.  The
hypothesis is that empty targets dominate the landed degree-32 pipeline, so
removing only their F4 refutations drastically lowers complete cost while the
positive systems retain ordinary solving degree 5.

## Sources checked before choosing the mechanism

- Petit, Kosters, Messeng, *Algebraic approaches for the Elliptic Curve
  Discrete Logarithm Problem over prime fields*, PKC 2016, especially §2.4
  and §3.1–3.4:
  <https://people.maths.ox.ac.uk/petit/files/16PKC_primeECDLP.pdf>.  The paper
  explicitly identifies the systems as structured, permits dedicated tools,
  and defines the low-degree composed system used here.
- Semaev, *Summation polynomials and the discrete logarithm problem on elliptic
  curves*, 2004, Theorem 1: <https://eprint.iacr.org/2004/031.pdf>.  Its
  displayed `S₃` is quadratic in each coordinate, which makes the prescreen
  exact rather than probabilistic.
- Faugère, *A new efficient algorithm for computing Gröbner bases (F4)*,
  1999: <https://wstein.org/129-05/refs/faugere_f4.pdf>.  F4 performs symbolic
  preprocessing and simultaneous sparse linear-algebra reduction; an exact
  emptiness decision avoids that complete work rather than optimizing only a
  matrix kernel.
- `research/pkm_groebner_speedup_20261126/{PROTOCOL,REPORT}.md`: the landed
  current reference, exact shape/degree gates, three source-pinned fixtures,
  and full phase accounting.
- `research/pkm_adaptive_sweep_20261123/RESULT_F4_DEGREE32_16BIT_SLOPE_RESGCD_20261125.md`:
  native scan has zero cross-check disagreements and grows as `Θ(|V|)`; the
  record also shows that replacing F4 entirely is a different solver result.
- `research/rootfinder_qualify_20261128/REPORT.md`: the current native root
  extractor has only L0 external qualification and must not be described as
  fastest against FLINT or Magma.
- Current `src/cryptanalysis/ic_framework/pkm_semaev.rs`: `scan`,
  `solve_s3_for_middle`, F4 accounting, extraction, and exhaustive small-curve
  controls.

The mandated research KB was attempted with status plus four distinct
queries, but `scripts/research-kb` reported no executable and no KB MCP tools
are exposed in this runtime.  The repository records and primary sources above
are the fallback.  The referenced `isolab-eks` skill is also absent from this
workspace; local execution, if needed, is development-only unless an admitted
EKS route becomes available.

## Frozen implementation contract

- Public option: `engine=f4,prescreen=scan`; default behavior remains unchanged.
- Admission: `m=2`, F4 engine, non-shared target, and a membership form whose
  prepared `V` is a base-curve abscissa set.  Unsupported combinations fail
  closed during `prepare`.
- The scan returns the full unordered abscissa solution set in canonical grid
  order.  The filter uses only whether that set is empty.
- Counters must expose prescreen calls, rejected targets, positive targets,
  field multiplications, membership lookups, and wall nanoseconds.
- F4 solver totals retain F4 multiply-adds and actual F4-call count.  The
  solver wall used for GAE includes every prescreen, including rejected
  targets.  The mixed candidate must remain host-measured; no pinned F4 unit
  may silently omit prescreen overhead.
- Exhaustive small-curve tests compare plain F4, prescreened F4, scan, and the
  exact decomposable-point set for every admitted nonidentity target.  Every
  returned relation is re-added on the curve.

## Frozen development and confirmation cells

Reference and candidate both use the degree-32 Vélu arm:

- factor base: `prime-isogeny:t=5,seed=5,aux=ordinary`;
- oracle reference: `pkm-semaev:m=2,engine=f4,degree=8,mode=chain,trace=0`;
- oracle candidate: the same string plus `prescreen=scan`;
- target source `walk`, `max_trials=1000`, solver budget 5 seconds,
  `incremental-gauss`, planted scalar 2261;
- one release binary, `RAYON_NUM_THREADS=4`, no competing process in the
  admitted CPU set;
- balanced order per pair: reference / candidate / candidate / reference.

Development is seed `20261185`, one balanced pair.  If and only if correctness
passes and the candidate uses at most half the reference F4 multiply-adds,
run confirmation on all three previously frozen equal-18 seeds `20261185`,
`20261221`, `20261276`, two balanced pairs each.  Intentional seed reuse makes
this a regression panel, not a fresh random-instance claim.  No fixture, target,
failed run, or observed outlier may be replaced.

The complete public seed contract is `seed-manifest.json`, SHA-256
`d2b7dd59ace86d968782d09e9e73a235ff3c1a05aefaa3f0ea1908cdfa3f6b34`.
`prime_instance_for`
and target-walk randomness remain the source-defined deterministic streams keyed
by each listed u64 seed.  Both arms receive the same instance, planted target,
factor base, target order, resource limits, and thread count.  The only arm
difference is `prescreen=scan`.

## Metrics, correctness gates, and decision rule

Primary metric: candidate/reference summed `total_gae` on the confirmation
panel.  It must include factor-base construction, oracle setup, prescreen work,
all failed targets, F4, relation/matrix work, linear algebra, and final
verification.  Because this generated curve has no pinned mixed solver unit,
GAE is host-measured.  Summed cold wall is secondary and requires admitted
isolation plus five interleaved A/B rounds and an A/A control before any wall
claim.

Deterministic audit metrics: actual F4 calls, F4 multiply-adds, prescreen
multiplies/lookups, relation count, target count, system shape, and ordinary
positive-system solving degree.

Every run must:

1. recover and verify scalar 2261;
2. retain 18 abscissae, 10 variables, 11 equations, and degree vector
   `[4,2,2,2,2,2,2,2,2,2,2]`;
3. return the same relation/matrix outcome and scalar in paired arms;
4. report ordinary F4 solving degree 5 on every fixture with a positive F4
   call; and
5. reconcile phase charges exactly to `total_gae` with no cost qualification.

Call the prescreen a **drastic complete-pipeline qualifier** only if every
fixture satisfies candidate/reference `total_gae <= 0.5` and the combined
ratio is at most `0.25`, with actual F4 calls and F4 multiply-adds both lower.
Otherwise retain it as a negative or constant-factor result.  A passing result
is scoped to exact `m=2` negative filtering on this preselected 13-bit panel;
it is not a lower F4 solving degree, larger-field result, asymptotic change,
fastest-external result, or rho crossover.

## Stop, resource, and retention rules

- Stop a process at 240 seconds or 8 GiB RSS; retain timeout/oversize output.
- Stop before confirmation if development correctness or the 0.5 counted-work
  qualifier fails.  Do not tune after observing it.
- Preserve build identity, executable hash, raw JSON, stdout/stderr, host and
  isolation metadata, exact commands, phase arithmetic, and a semantic replay.
- Do not measure wall as a claim on this shared cloud host.  An admitted EKS
  run must first commit and push exact source, protocol, manifest, and launch
  command and satisfy the repository checkpoint/publication gate.
