# Amadori experiment run and cube-root chase — 2026-12-14

**Status:** local Rust experiment run report; all numbers below are
`[pcc:unverified]`. No timing, wall-clock, speed, exponent, sub-rho, security,
benchmark, leaderboard or PCC claim is made. This run executes exact toy
arithmetic and deterministic operation counters only, not a timed benchmark;
no EKS/cloud resource was used.

**Tracking PR:** isogeny-labs/crypto#8319 (branch
`opencode/amadori-exp-20261214`, base commit `065e064b74`).
**Protocols executed:** the frozen designs merged in PR #8298
(`EXP-AMO-L1/L2/L3/L4-PROTOCOL.md`, `EXPERIMENTS.md`,
`SEED_MANIFEST.json`); protocol/seed hashes matched the pre-run manifests
(`EXPERIMENTS.md` `06cc48c7…e484`, `SEED_MANIFEST.json` `284a1847…ba73`).

**Host:** macOS 27.2 arm64 (`Darwin 27.2.0`, rustc/cargo 1.93.1), isolated
scratch directories under `/Volumes/SSD990-2/amadori-runs/`; every crate is
standard-library-only and built with `CARGO_TARGET_DIR` on the same volume.
No repository was edited by the executing subagents; this PR imports their
sources and raw records.

## 1. Summary of outcomes

| Experiment | What ran | Outcome under the frozen rules | Main caveat |
|:--|:--|:--|:--|
| **L2** `L(4O)` divisor parity | Toy `T101/T211/T1009`, 3 seeds, 16-point bases, exhaustive oracle + coefficient-membership L2 arm | Exact parity **9/9 cells**, 0 omissions/extras; all 6 controls pass | Enumeration membership check, not F4/Split4/Expanded4 cost comparison; duplicate-x vertical pair is outside V and needs a separate boundary handler |
| **L4** split-`S_3` pair-root join | Toy parity `T101/T211/T1009` (3 seeds) + 16/20/24-bit ladder (`T16/T20/P24a`, balanced + unequal + rho, 3 seeds) | Toy parity **36/36 cases**, 1152/1152 pair roots, 0 mismatch; ladder recovered all 9/9 scalars per arm | Native Split4/Expanded4 not run; single rho variant; one T16 group-op ratio below1 (0.72x) and one at1.00x, field mul+sq above1x everywhere; three-point slopes descriptive only |
| **L3** additive-closure alias quotient | Full census `T101/T211/T1009`, 3 closure reps/cell, 30 null bases/rep | T211 upper CI 0.35 and T1009 0.14 (negative/obstructed); T101 inconclusive (upper CI 1.125); controls pass | A charging rule was changed after the first run and both ledgers are reported; under the first charging T101 also met the ≤1.05 kill; no held-out/a-sweep positive gate run |
| **L1** anchored `m=3` APS | Toy parity `T101/T211/T1009`, 3 seeds, anchored + standard APS arms and exhaustive oracles | Exact parity **0 failures** (9 anchored + 9 standard cases); all 5 controls pass including planted `B+1=0`; T1009 log 701 recovered on all cases | Ladder, rho, stage-2 `m=4` not run; standard arm is a standalone `S_3`-quadratic solver, not repository native APS; one task control was changed before the final run (documented) |
| **Cube-root chase** | Ambiguity audit of “frized” + run PR #7867 native crate `@9b2a0ab6` | 10/10 tests, 129/129 panel, 9/9 e2e recoveries including `m=6` at `p=37`, fresh output byte-identical; independent fixture checks match | Term “frized” is not established; best referents are the frozen-protocol m=6 prime-field cube-root campaign and Bernstein–Lange 2012/458; crate itself states no general cube-root solution; small README/CLI drift |

No positive promotion is triggered by any run. All claims and numbers remain
`[pcc:unverified]`.

## 2. L1 — anchored-target APS (`L1/`)

Source: `L1/src/`, `L1/RESULTS.md`, raw records in `L1/results/raw/`,
summary `L1/results/summary.json`, pre-run manifest
`L1/results/SOURCE_MANIFEST.{tsv,json}` (crate aggregate
`944353b4…2d8ff1`).

- Fixtures validated: `T101` p=101/r=107, `T211` p=211/r=227, `T1009`
  p=1009/r=1013; curve counts match r, `[r]G=O`, public logs 37/73 recovered;
  T1009 evaluator-only log 701 found by brute force and matched.
- Anchored base sizes `d1=d2=ceil(sqrt(r)/2) = (6,6),(8,8),(16,16)`; standard
  APS comparator sizes 9,12,21 in three balanced parts; seeds 0,1,2; attempts
  up to cap 64 (no cap reached; no timeout).
- Exact root and relation sets match the independent exhaustive affine oracle
  in every case (0 parity failures). Every informative recovery equals the
  evaluator log. All controls pass: planted informative, planted
  `B+1=0` (retained as degenerate, not informative), no-relation empty set,
  label permutation, sign/global-negation dedup. Natural anchored bases
  produced no `B+1=0` tuple; the branch is exercised by the planted control.
  The standard arm produced one natural `B=0` tuple (`T101` rep1 attempt0).
- Deterministic toy counters are recorded per case in `summary.json`; setup
  sampling dominates anchored toy cases, and standard APS on T1009 makes a
  quadratic solve for every pair. No ratio, slope or timing claim is made.
- Deviations: no ladder/rho/stage2; standalone standard solver; Fp2 roots
  discarded (cannot match a base x in Fp); SplitMix64 follows the manifest's
  literal pre-increment state-read order; two control phases are outside the
  frozen manifest; one label-permutation control base was changed before the
  final run after a first-run empty-root failure, and the final manifest was
  regenerated and re-run (full details in `L1/RESULTS.md` §Deviations).

## 3. L2 — Riemann–Roch `L(4O)` parity (`L2/`)

Source: `L2/src/`, `L2/RESULTS.md`, raw record `L2/out/l2_raw.json` (sha256
`9d415f86…d195d`), `L2/commands.sh`, pre-run hashes
`L2/out/SHA256SUMS_pre_run.txt`.

- Fixtures validated; T1009 log 701 brute-forced locally for checks only.
- Seeds 0,1,2; 16 labeled points split 4×4; all 9 cells completed. The
  independent oracle enumerated all `C(16,4)=1820` subsets × 8 signs and
  checked recovery `[d]G=Q`.
- L2 arm: for each subset tested whether a monic quartic is a scalar multiple
  of `q(x)^2-(x^3+a*x+b)` with `q=alpha x²+s x+t`, `alpha≠0`; enumeration
  based exact membership check, not F4 and not a cost comparison. It accepted
  `2 × oracle canonical patterns` in every cell, with zero omitted, zero extra
  and zero cross-part mismatches. All 9 cells passed parity.
- Boundary treatment: `alpha=0` explicit `(s,t)` enumeration on T101/T211 and
  structural check on T1009 (0 accepts); `B=0` trivial label relations retained
  and classified uninformative; vertical duplicate-abscissa control C3 oracle
  finds two masks while L2 accepts none — the expected vertical-chart boundary
  outside the distinct-x base; 2-torsion control C5 passes; all other controls
  pass.
- Raw JSON and stdout are deterministic (two final runs byte-identical).
  Deviations: no Split4/Expanded4 native comparison; in-process replay only;
  no timing/memory measurement.

## 4. L4 — split-`S_3` pair-root join (`L4/`)

Source: `L4/src/`, `L4/RESULTS.md`, raw `L4/results/validate.json`,
`stage1_toy.json`, `stage2_ladder.json`, hashes
`L4/results/shasum_cross_check.txt`, manifest `L4/results/manifest.json`.

- Fixtures T101/T211/T1009/T16/T20/P24a pass primality, curve equation,
  generator order and full point count; S3 root identity checked on all point
  pairs on toys and sampled pairs on ladder.
- **Stage 1:** 3 fixtures × 3 seeds × (main + 3 controls) = 36/36 cases pass;
  1152/1152 pair-level root parity; join vs exhaustive affine oracle and vs
  exact resultant common-root test has 0 mismatches; 344 accepted relations
  (335 informative, all recovering evaluator d; 9 zero-label); planted
  informative, zero-label and near-miss controls pass. Synthetic pair controls
  cover Fp two-root and irreducible Fp2-root cases; discriminant-zero control
  is on an explicitly labelled auxiliary curve because fixture curves have odd
  prime order (no 2-torsion).
- **Stage 2:** 3 rungs × 3 seeds × four arms (balanced, unequal 4:2:1:1,
  rho) all completed within the 64-attempt cap and recovered evaluator scalar
  (9/9 per profile). Base sizes `s=24,36,88`. Table entries per side:
  balanced 72/162/968; unequal 18/32/242 (side 34). Field mul+sq ratio vs
  matched rho is above 1.0x in every cell for both profiles. Group-op ratio is
  below 1.0x in one balanced T16 cell (0.72x) and about 1.0x in another
  (1.00x); other cells >1. The kill rule (below1 on three consecutive sizes)
  is not triggered; single-target cells and one untuned rho variant limit the
  reading. Descriptive log-log slopes over three rungs are in
  `L4/RESULTS.md` §4 (not a fit claim).
- Deviations: native Split4/Expanded4 not run (standalone oracle/resultant
  comparators used); `rho-partition` and `rho-start` stream phases are
  extensions to the manifest; a first rho design had a length-2 trap and was
  discarded before final records; evaluator scalars are in
  `stage2_ladder.json` rather than a separate file (solver receives only
  coordinates); in-process replay only; no independent second implementation.

## 5. L3 — additive-closure alias quotient (`L3/`)

Source: `L3/src/`, `L3/RESULTS.md`, raw files `L3/results/raw/*.json`,
derived `summary.json`/`summary_table.md`, hashes
`L3/results/SHA256SUMS.txt`.

- All controls pass at all three fixtures: exhaustive group law, planted alias
  rejected, planted non-alias accepted with recovery, `B=0` branch retained,
  sign dedup, label permutation. Fixture validation matches above (T1009 log
  701 evaluator-only).
- Closure sizes: T101 a=3 -> s=7,7,7; T211 a=4 -> 14,14,12 (one point
  collision, retained); T1009 a=6 -> 41,41,41. Thirty size-matched null bases
  per replicate per cell (90 per cell). Alias span over `Z_r^s` built from chosen
  expression trees plus alternative expressions, rank cross-checked by two
  reduction routes; quotient rank bounded by `s - rank_alias` (3–5 at T1009).
- Per-cell non-alias informative yield ratios (literal protocol `W_work`):
  T101 1.100 CI [0.000, 1.125]; T211 0.185 CI [0.000, 0.346]; T1009 0.081 CI
  [0.079, 0.139]. T211 and T1009 meet the upper-CI ≤1.05 negative/obstructed
  condition; T101 is inconclusive (small s and zero-yield null bases make its
  median unstable). No cell meets the positive gate; no held-out cell or
  `a`-sweep was run.
- **Charging-change caveat (must be cited):** the first full run charged a
  second-route full Gauss-Jordan rank cross-check to the closure arm (about
  9.6M of its 10.9M work at T1009); after seeing that outcome the runner moved
  the cross-check to a separate verification ledger and re-ran. Both ledgers
  are in `L3/RESULTS.md` §6: under the first charging, ratios were 0.797
  [0,0.814], 0.064 [0,0.161], 0.0115 [0.0083,0.0164], i.e. the ≤1.05 kill
  appeared at all three cells. The final numbers are therefore reported with
  this freeze-rule violation; treat L3 as exploratory and do not silently use
  either ledger as a frozen decision.
- Other deviations: bootstrap method and RNG seed are runner choices; T1009
  log is evaluator-only; stdout wording fixed after an initial placeholder;
  repo HEAD at execution was `d1d8ae68` vs declared protocol base `4cab50fa`.

## 6. Cube-root chase (`CUBEROOT/`)

Files: `CUBEROOT/AUDIT.md`, `CUBEROOT/RESULTS.md`, logs under
`CUBEROOT/logs/`, fresh-run JSON/output under `CUBEROOT/fresh-runs/`.

- **Term ambiguity:** “frized” has zero hits in repository text, PR titles,
  branches, local notes and public searches. Ranked candidate referents:
  1. “frozen” (edit distance2): the frozen-protocol m=6 prime-field cube-root
     ECDLP campaign (`#7708`, `#7867`, workspace `#354`, PR #7809 route);
  2. Bernstein–Lange, *Computing small discrete logarithms faster*, ePrint
     2012/458 — the only published cube-root-exponent DLP algorithm
     (`1.77·l^{1/3}` online, `l^{1/3}` advice, `1.24·l^{2/3}` precompute)
     [pcc:unverified];
  3. Kaarelson `fast-ecdlp` (v2, Lean4, fixed-m6 `p^{1/3+o(1)}` asymptotic,
     crossover astronomical) — the object mirrored and executed by PR #7867;
  4. “Frieze” ruled out (only random-matrix literature); “Fried” = Fried–
     Gaudry–Heninger–Thomé hidden-SNFS trapdoor (not cube-root); ePrint
     2026/392 = Fp2 cube-root extraction torus (not ECDLP).
- **Bounded execution:** extracted PR #7867 native crate at commit
  `9b2a0ab65437b92fa8f3a1de4efa776d02cdaa8c` (`git archive`, offline zero-dep)
  and ran release tests and binaries: 10/10 tests pass, HARD CHECKS PASS
  (~1s), 129/129 panel cases, 9/9 end-to-end recoveries including `m=6` at
  p=37 (rank 4/4, attempts5), 50/50 general panel, 8/8 mirror vectors, fresh
  `raw-result.json`/`run-output` byte-identical to committed branch artifacts
  (sha256 `ff0fb55e…`/`e7830067…`); independent Python re-derivation of the
  e2e fixture curves confirms prime-order non-anomalous curves and matching
  counts; `lexleast` CLI matches pinned vector #7.
- **Drift found:** README-literal `cargo run --release` fails on cargo 1.93.1
  (two bins, no default-run; need `--bin prime-field-cube-root-leads`);
  `lexleast` panics on off-curve input instead of clean error. Crate itself
  records: m=6 only on smallest curve, general chain still enumerates
  `B^{m-1}` candidates, no wall/rho/asymptotic claim, “not a cube-root
  solution”.
- **Not run:** Bernstein–Lange toy fallback was not triggered because the
  preferred executable candidate built and ran; upstream Lean was not rebuilt;
  external mirror binary not recompiled (pinned vectors pass); no matched-rho
  or cold-cost comparison attempted. If “frized” is intended as Bernstein–
  Lange, that toy experiment remains the next discriminating action.

## 7. Claim limits and next steps

- All exactness results are toy-scale (`p ≤ 1009` for parity; ladder up to
  24-bit subgroup order on three registry curves) and do not establish
  asymptotic exponents, sub-rho cost, or any deployed-curve weakness.
- No timing or benchmark record was produced; deterministic counters are
  native operation counts only and are not converted to wall/GAE units.
- Recommended next actions:
  1. Re-run L3 under a newly frozen protocol with the verification ledger
     decision fixed before outcomes, and a held-out cell / `a` sweep.
  2. Run L4 native Split4/Expanded4 comparators in the main crate and a
     tuned matched negation rho panel (including fresh sizes); retain the T16
     group-op edge as an open diagnostic.
  3. Run the L1/L4 ladder protocols on a host per repository timing rules if
     cost ratios/slopes are to be claimed; current run is correctness/counters.
  4. If Bernstein–Lange is the intended cube-root referent, run the toy
     precompute/online table experiment; if the frozen m=6 campaign is
     intended, continue the unsigned proof-audit lane on workspace #354.
