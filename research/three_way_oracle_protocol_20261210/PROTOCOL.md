# Protocol: the three-way oracle comparison on a frozen toy-instance set

Study ID: `crypto-three-way-oracle-protocol-20261210`
Protocol version: v1 (frozen 2026-12-10, before any arm run)
Branch: `research/three-way-oracle-protocol-20261210`, PR #7638.
Policy: `isogeny-labs/experiment-seeds/v1` (`docs/experiment-seeds.md`).
Conductor task: T-139 (sub-lane of the parent prime-field program; shares
`docs/ACTIVE.md` and `docs/session-logs/2026-12-10.md` with T-135,
append-only, block recorded in the session log).

## 1. Question and scope

The pinned goal (`docs/ACTIVE.md`, pinned 2026-11-30): find a
decomposition engine that, for a factor base `V` of size `B = r^(1/5)` on
an ordinary prime-field curve, answers a residual faster than generic
k-SUM by a factor of `r^(1/5)`, with every cost charged (m = 4: decide
`R in S2 + S2` in polylog time including refusals; m = 5: one
decomposition in time `B`; m = 6: in time `B^2`). Rounds 1–2
(`research/fp_ic_p25_20261129/leads/`) found no mechanism.

Three structural routes are converging on this one primitive, in separate
repositories, never compared on shared instances:

1. **Structural-smoothness oracles** — the two-puncture UFD Miller-unit
   valuation `Φ_G: U → Z/rZ` (class group and unit structure verified,
   `/home/adamburan/runs/elliptic_two_puncture_class_group_20261209/`,
   norm identity verified on 10,201 eligible ordered pairs on one toy
   curve and 1,024 sampled pairs on one 28-bit curve,
   `/home/adamburan/runs/elliptic_unit_native_norm_20261209/`;
   smoothness UNestablished —
   `/home/adamburan/runs/ecdlp_smoothness_lead_assessment_20261209/`);
   generalized-Jacobian Rosenlicht sections `τ_d` (o(r^{1−d/2})
   cardinality obstruction); Deuring/Frobenius-kernel lattices
   (unverified); Conjugation-NFS on T₂(F_p)
   (isogeny-labs/abelian-smoothness-prime-20261207).
2. **Descent / elliptic-quotient oracles** — the weak-elliptic-class
   cover route (Joux–Vitse/GHS genus-3 covers over F_{p^6};
   `src/cryptanalysis/jv_cover.rs`, `src/cryptanalysis/jv_sieve.rs`;
   frozen references in
   `research/notes/index-calculus/RESEARCH_COVER_DECOMPOSITION_LEDGER.md`
   and `experiments/3*_jv_cover_*`), 2-isogeny square-class filters,
   Richelot/elliptic-quotient walks (crypto #7619: the first step dies on
   no F_p-rational quadratic splitting at toy primes,
   `research/hecdlp_richelot_split_walk_20261209/`).
3. **Generic k-SUM / table oracles (incumbent)** —
   `src/cryptanalysis/ec_ic_graph.rs` (`CompactPairGraph`,
   `graph_ic_compact_dlp`, `graph_ic_dlp_walks`), bounded signed-two-sum
   variants, pair tables; frontier record
   `research/prime_compact_table_20261209/` (44-bit ceiling; prefetch arm
   best frontier candidate config).

This protocol freezes the shared fixture set and the comparison rules,
then runs the first discriminating measurements where infrastructure
already exists. It is a measurement protocol, not a claim: every number
it lands is `[pcc:unverified]` until an independent verifier checks it.
No PCC-* ids are minted by this study.

**What the comparison can and cannot show.** The three routes attack
different groups from the same prime `p`: arm 3 and the arm-1 control
attack `E(F_p)` (subgroup order `r ≈ p`); arm 2's runnable
instantiation attacks the cover group `E(F_{p^6})` (subgroup order
`ℓ ≈ p^6/4 < 2^63`) through the genus-3 cover. The shared comparison is
therefore **oracle efficiency**: charged cost per verified relation in
one unit, with each arm's matched rho reference on its own group, at
matched primes. It is not an end-to-end DLP comparison on one group —
no end-to-end comparison on a shared group is possible today, because
arm 2's group is fixed by the cover construction and arm 1 has no
runnable oracle yet. Both facts are recorded per arm (§7, §9).

## 2. Frozen fixture set

**Primes: p ∈ {503, 1009, 1511} (development) and p = 1777
(held-out size).** Justification:

- All four are inside the cover ledger's measured band (p ≤ 1823, the
  harness's 64-bit limit: `ℓ < 2^63`), so arm 2 has frozen references
  and fresh reruns at every size. The task's candidate bands are
  p ∈ {1009, 1511} (explicitly suggested) plus the ledger's crossover
  size 503 and held-out size 1777; three development sizes satisfy the
  "≥3 sizes" falsification target of §8.
- The standard panel (`docs/ic/STANDARD_PANEL.md`) prime rungs
  (P24a–P40a, p ≈ 2^24–2^40) are **not admissible at local scale for
  this protocol**: arm 2's harness needs `ℓ ≈ p^6/4 < 2^63`, i.e.
  p ≤ 1823; P24a alone puts `ℓ ≈ 2^142`. The panel is binary/Koblitz
  for the rungs below that; the prime rungs exist but only at sizes arm
  2 cannot reach. Off-panel results state why (panel rule); this study
  says so here.
- The workspace #471/#482 probe sizes (p = 65537, 786433) are above
  arm 2's band and are not used; they remain the Conjugation-NFS probe
  sizes of the structural-smoothness route, cited there.

**Curve construction (frozen rule, deterministic, no RNG):** for each
prime `p`, `a = p − 3` (the "a = −3" ladder rule of
`research/prime_compact_table_20261209/PROTOCOL.md` §3; fallback
`a + 1 mod p`, ≤ 64 steps, recorded), `b` scanned from 1 upward, at most
4096 steps, taking the first `b` passing the full hygiene filter
(`src/bin/three_way_oracle_fixtures.rs`).

**Hygiene filter (workspace #471 pattern, all hard):** p ≥ 5 prime;
Δ = 4a³ + 27b² ≢ 0 (mod p); j ∉ {0, 1728} (j = 0 iff a ≡ 0; j = 1728
iff b ≡ 0); #E = r prime (cofactor 1); t = p + 1 − r ≢ 0 (mod p) (not
supersingular); #E ≠ p (not anomalous); MOV ord_r(p) > 200. The
"isogenous to j ∈ {0, 1728}" condition is satisfied by construction and
recorded as an argument: on a prime-order curve every F_p-isogeny out of
E has trivial or full kernel, hence only the trivial isogeny to itself.

**Frozen fixtures** (emitted by the tool, hash-pinned in
`fixtures.json`; the tool re-verifies [r]G = O and all hygiene at build
time):

| p | role | a | b | r | t | G | mov ord_r(p) |
|--:|:--|--:|--:|--:|--:|:--|--:|
| 503 | development | 500 | 56 | 479 | 25 | (1, 121) | 239 |
| 1009 | development | 1006 | 8 | 1069 | −59 | (1, 174) | 534 |
| 1511 | development | 1508 | 65 | 1523 | −11 | (1, 606) | 1522 |
| 1777 | holdout size | 1774 | 29 | 1741 | 37 | (1, 456) | 290 |

**Targets.** One target per fixture, one-target cold interval
(AGENTS.md "IC measurement rules"): `d = SplitMix64(fixture_seed) mod
(r−1) + 1`, `Q = [d]G`; `d` is a validation-only sidecar held in
`fixtures.json` (evaluator custody), never solver input. Every recovered
`d` is checked `[d]G = Q` in-process; the sidecar match is recorded per
cell. Development targets carry fixture tag 0x00, holdout targets
0x01 (same curves, fresh seeds — independent holdout randomness).

**Arm-2 cells.** Development cells reuse the cover ledger's frozen
(p, seed) pairs — (503, 1), (503, 2), (1009, 1), (1009, 2), (1511, 1),
(1511, 2) — disclosed corpus reuse of published seeds, so each fresh
rerun is paired with its frozen ledger reference. The holdout cell is a
fresh spec seed at p = 1777 (derivation in `seed-manifest.json`); the
frozen 1777 references (seeds 1, 2) are prior context only.

## 3. Arm interfaces (exact)

Every arm takes **input = (curve, factor base, target)** and emits
**output = relation count, misses, counted cost in the shared unit**
(§5), cold (all setup charged to the one target), with every phase and
every miss/refusal counted.

### Arm 1 — structural smoothness (designed-not-run this round)

- **Instantiation chosen:** the two-puncture UFD Miller-unit valuation
  `Φ_G: U → Z/rZ`, `U = E − {O, G}` — the candidate with the clearest
  verified structure (class group `Cl(R) ≅ E(k)/<G>`; unit group
  `R*/k* ≅ Z` generated by the Miller function with divisor
  `r(G) − r(O)`; norm identity verified natively on 10,201 + 1,024
  pairs). The generalized-Jacobian and Deuring-lattice candidates have
  no runnable construction at all (assessment report §2–3); Conjugation-NFS
  lives in another repository at probe sizes above arm 2's band.
- **Interface:** input `(E/F_p, G, V, Q)` with `V` the factor base; the
  oracle answers "is `Q − Σ V-points` in the smoothness-revealing set"
  via `Φ_G` evaluations; output = relation count, misses (refusals
  included), counted cost.
- **First runnable probe (defined, not run):** the `Φ_G` smoothness
  census on the two norm-verified fixtures — F113 toy (exhaustive: all
  101 eligible points) and `icv1-fp28-t10131-f8b12347` (p = 141633133,
  r = 141623003; 1,024 deterministically sampled pairs, census seed in
  `seed-manifest.json`). Quantities: (i) the B-smooth fraction of the
  unit-value/valuation integers at B = r^(1/5) against a random-integer
  (Dickman) baseline at the same bound; (ii) the evaluation cost of the
  Miller-unit route per candidate relation against scalar recovery.
  The route survives the probe iff the structured smooth fraction is
  ≥ 2× the random baseline at both fixtures (declared margin).
- **Status: designed-not-run.** Blocker (exact): the valuation map and
  the smoothness test are not implemented in this repository; the
  verified base machinery (Miller-unit evaluation, both fixtures, the
  norm identity) is standalone Rust at
  `/home/adamburan/runs/elliptic_unit_native_norm_20261209/` and must be
  ported into a census tool (declared follow-up, standalone rustc
  pattern). Extending the census to the development primes additionally
  requires re-verifying the norm identity on a degree-ℓ kernel over
  those primes first (the identity is verified only at F113 and the
  28-bit fixture).
- **E(F_p)-level note:** at the pinned-primitive level (same curve as
  arm 3) arm 1 currently has no runnable oracle at all — the census is
  a distribution measurement, not yet a relation generator. Recorded as
  the arm's distance to the pinned goal.

### Arm 2 — descent / elliptic quotient (runs today, on the cover group)

- **Instantiation chosen:** the weak-class cover relation generator
  (`src/cryptanalysis/jv_sieve.rs` via `examples/jv_cover.rs --exp
  sieve`): relations are 6-point (ng = 6, m = 9–10 at these sizes)
  decompositions of divisor classes on `Jac_H(F_{p^2})`, transported to
  `E(F_{p^6})`; every relation verified in the group before use; the
  descent test is the F4/sieve Nagao test with the Hilbert stop rule
  (the committed default since 2026-11-21).
- **Interface:** input `(spec(p, seed), factor base F = {(Q) − ∞ :
  x(Q) ∈ F_p}, target)`; output = relation count, misses (incomplete
  ideals, timed-out descents), counted cost (the `jv_bitops` per-phase
  emission, `JV_SIEVE_EMIT` sidecar).
- **Status: runs today.** Reruns the six frozen development cells with
  the emit sidecar on, one thread, plus the holdout cell. The 2-isogeny
  square-class filter as a relation generator does not exist in this
  repository (the square-class modules are walk/discriminant tooling);
  the Richelot walk is a recorded toy-scale negative (#7619). Both are
  recorded as absent instantiations, not rerun.
- **Group caveat (standing):** arm 2's relations live on the cover
  group; its cost per relation is comparable to arm 3's only as oracle
  efficiency (§1), never as an end-to-end DLP cost on `E(F_p)`.

### Arm 3 — generic k-SUM / table (incumbent; runs today at p = 1511, structurally blocked at p = 503/1009)

- **Instantiation chosen:** the incumbent hash pair graph,
  `graph_ic_dlp_walks` (`src/cryptanalysis/ec_ic_graph.rs`), walks = 2
  (the incumbent default), factor base = the engine's small-canonical-x
  rule, `B = 64` frozen at every size (admissible as a base:
  `B < (p−1)/2` for all frozen primes; the pair table is 2,080 entries).
  The prefetch compact arm (`graph_ic_compact_pf_dlp`, best frontier
  candidate of `research/prime_compact_table_20261209/`) runs as a
  **secondary development cell** at the same seeds, labelled; it never
  replaces the incumbent row.
- **Interface:** input `(E/F_p, V (B = 64 small-x points), Q)`; output
  = relation count (independent/dependent rows), misses (trials without
  a hit; sign mismatches), counted cost (frozen decomposition ledger,
  §5), recovered `d`, `[d]G = Q` verification.
- **Frozen config:** `B = 64`, `max_trials = 10^7`, `restart_every =
  2^14`, walks = 2, engine seed = fixture seed XOR 0x1c1c1c1c (paired
  stream across cells at one fixture, declared).
- **Status: runs today at p = 1511; structurally blocked at p = 503 and
  p = 1009 (v1.1 amendment, §10).** The pinned-goal regime `B = r^(1/5)`
  (B ∈ {3, 4, 4, 4} at these primes) is **not runnable meaningfully**
  with the 2-sum engine: the pair table has ≤ 10 entries and the m = 5
  covering structure of the pinned goal needs the 5-sum instrument of
  the k-SUM round (`research/ksum-oracle-round-20261209/` lineage), a
  separate engine. Recorded as the scaling follow-up; the toy cells
  measure oracle efficiency, not the asymptotic regime.

## 4. Matched rho reference (per curve, per §12)

- **Counted reference on `E(F_p)` (arms 1, 3):** `rho.negation` —
  `pollard_rho_brent_seeded`, 3 independent seeded samples per fixture
  (walk seeds `0x9e3779b97f4a7c15 ^ (rep · 0x100000001b3)`, rep ∈
  {0,1,2}), median reported, `[d]G = Q` checked in-process; the r-adding
  table setup (16 entries × ~2·⌈log₂ r⌉+1 add-equivalents) and the
  per-step canonicalisation are listed as unpriced counters and priced
  at w GAE per §5a, same way on every arm.
- **Wall reference on `E(F_p)`:** `rho.prime_fast` —
  `prime_fast::rho_parallel`, `RhoConfig::tuned(r)`, threads = 1,
  negation = true, seed = 1 (tuned default); wall seconds and step
  counts emitted; §12 wall ratio `rho.prime_fast` online wall over IC
  online wall, priced under §5a. (The Koblitz strong-rho branch does not
  apply: these are prime curves.)
- **Counted reference on the cover group (arm 2):** the ledger's pooled
  distinguished-point rho reference, `ρ_S = 1.36 ± 0.07` over 72 walks
  to `ℓ = 2^45.8` (ledger §6); the DP table does not fit above
  `ℓ = 2^45.8`, so no fresh DP rho runs at the development sizes — the
  pooled value is the matched reference with its quality level stated.
  At the holdout size 1777 the ledger's measured DP rho (three runs,
  mean S = 1.06, `experiments/38_jv_cover_rho_dp_1777.json`) is cited
  as prior context beside the pooled value.
- No multi-target batches, no cross-target tables, no batch throughput
  (one-target rule).

## 5. Cost ledger and the shared unit

**Shared unit: `bitop/v1`** (`docs/units/BITOPS.md`,
`src/cryptanalysis/bitops.rs`), reported beside **GAE equivalents**
(bitops ÷ gates(group_add) at the same width) and, per §5a, the **band
w ∈ {0, 0.1, 1} GAE** on every unpriced native counter, every arm
included. Wall is a practicality note only (§6), never the metric.

**Arm 2 emission:** the `jv_bitops` per-phase counters via the
`JV_SIEVE_EMIT` sidecar (`examples/jv_cover.rs`), one thread; the
report's own `C_rel`, descent, linear-algebra and `S`/`S+` figures are
recorded beside it.

**Arm 3 emission (frozen decomposition constants, read from the engine
source; exact per-primitive counts for the elimination phase are not
exposed by the engine, so a structural bound is charged and declared):**

| phase | counted from | per-unit price (bitop/v1 primitives) |
|:--|:--|:--|
| factor base | `fb_scanned_x` lifts | 3 FieldMul + 2 FieldAdd + 1 FieldSqrt + 2 WordOp per lift (`rhs` + `lift_x`) |
| pair build | entries (B doubling + rest non-doubling) | doubling: 1 Inv + 10 Mul + 8 Add + 1 HashProbe; non-doubling: 1 Inv + 9 Mul + 6 Add + 1 HashProbe (batched flush loop) |
| relations | `trials` | 15 FieldMul (Jacobian mixed addition, source comment "~15 modular products") + 1 HashProbe per trial; prefetch arm + 1 GroupAdd per hit (sign recomputation) |
| elimination | `independent_rows`, `dependent_rows`, `unknowns` | sparse-row bound: (indep+dep)·3·(ncols+1) + indep·(ncols+1) + ncols²/2 (Mul+Add) + indep Inv — a hit row has ≤ 3 nonzero columns ({i, j, d}), so it reduces only against ≤ 3 basis rows (`Echelon::push`/`solve`) |
| verification | `hits`, `sign_mismatches`, `fb_logs_verified` | 1 GroupAdd per group-checked hit (the collect loop's re-add) + bounded scalar-mul cost per recovered base log + the final `[d]G = Q` check |

**Verified relations** = group-checked hits (`hits − sign_mismatches`):
each hit is one decomposition of the residual, re-added in the group
before it is used, exactly as arm 2 verifies every relation. The
independent-row count (the linear-algebra subset) and the reached rank
are reported beside it.

Declared undercharges (listed, counted nowhere): Montgomery conversions
beyond the declared WordOps; the compact table's linear-probe
multiplicity (1.5–2.3 probes/lookup at load ≈ 0.56, compact-table
study); owner bookkeeping. The elimination bound charges three
full-width reductions per push; the wall cross-check at p = 1511
(201 ns/push measured) implies about half that operation count, so the
bound carries a declared ~2–4× slack on this phase (78% of the toy
total at p = 1511); it is the same bound on every cell, and arm 2's
exact `jv_bitops` counters are not subject to it. The pair-build ledger
(≈ 11.9 K bitop/v1 model units per entry) is consistent with the
measured 38 ns/entry (9 mulmods + 1 inversion + 6 additions per entry
at this host's native rates).

**Primary metric: charged cost per verified relation** = total bitops ÷
verified relations, cold, all phases included, misses charged. Secondary
readings: phase split, `S = total ops / √n` per arm's group, `S/ρ` for
arm 2 (the harness emits it with the pooled reference).

**Ledger template (per cell):** every phase count, misses, setup, unit
conversions, unpriced counters with counts, host manifest, loadavg,
command line, binary SHA-256, fixture/manifest hashes. Template fields
are emitted by `examples/three_way_oracle_arms.rs` (arm 3) and the
`JV_SIEVE_EMIT` sidecar + report JSON (arm 2); a cell that cannot emit
its counters is unrankable at that boundary (§5a) and is recorded as
such, never silently dropped.

## 6. A/A protocol and isolation

Counted operations are deterministic given the frozen seeds: no A/A is
needed for the counts (replay reproduces them bitwise; a replay
disagreement is a bug, recorded, never rerolled). Wall figures are
reported with loadavg before/after and the host manifest; this is a
local, non-isolated development host, no isolation tier is claimed, and
no wall figure carries a ranking. Arm order within a fixture is
interleaved by the runner (incumbent cell, then secondary, then rho
cells, per fixture, in seed order); the scheduling order is recorded.
A difference inside the replay spread (zero for counts) is not a
result.

## 7. Falsification targets and kill criteria (declared before data)

- **Arm 3 (incumbent) kill:** if any development cell fails to recover
  `d` (verification failure or rank shortfall at `max_trials`), the
  incumbent is broken at toy scale — the cell is retained, the arm is
  blocked at that size, and the failure is recorded with its counters.
- **Arm 2 kill:** a fresh rerun of a frozen (p, seed) cell must reproduce
  the ledger reference's relation count and verified count exactly
  (deterministic rerun). Any disagreement is a harness regression: the
  cell is blocked, the disagreement is recorded, and no arm-2 number
  from that cell is cited until explained.
- **Arm 1 kill (probe, when run):** structured smooth fraction < 2× the
  random-integer baseline at either verified fixture ⇒ the Miller-unit
  smoothness lead is killed at toy scale (it survives only with a new
  construction; the 1/d! fixed-degree limit is not Dickman, assessment
  report).
- **Cross-arm ranking target:** arm X is ranked above arm Y at size s
  iff X's charged cost per verified relation is < 1.0× Y's across the
  band (w = 0, 0.1, 1 GAE — all three, §5a) at s; an arm pair whose
  order changes inside the band is **unresolved** at that boundary,
  never a win. The study-level falsification target: at least one arm
  pair is resolvable at ≥ 2 of the 3 development sizes; otherwise the
  round records "no resolvable ordering at toy scale" and the next step
  is the scaling follow-up, not a rerun.
- **Inadmissible:** changing B, seeds, or the unit per arm; skipping
  verification; rerolling censored or failed cells; quoting a stage
  ratio as end-to-end; comparing across the group boundary as if the
  groups were the same (§1).

## 8. Seed manifest

`seed-manifest.json` (this directory) is complete and frozen before any
outcome. Master seed = SHA-256 of the UTF-8 study string
`isogeny-labs/crypto/three-way-oracle-protocol/2026-12-10/v1` =
`4f8711c4c47286963b4fac9ff01cddba4f329f7d6aa4f9064e46098ab18f61bf`.
Per-arm derivations, the PRNG inventory (SplitMix64 source-defined;
SHA-256), the paired-stream declarations, and the holdout seeds
(tag 0x01 targets at the development primes; held-out size 1777) are in
the manifest. The manifest hash is pinned in the freeze commit below.

## 9. What is designed-not-run and blocked (exact)

| item | status | exact blocker |
|:--|:--|:--|
| Arm 1 `Φ_G` smoothness census | designed-not-run | valuation + smoothness test unimplemented; port the verified Miller machinery from `/home/adamburan/runs/elliptic_unit_native_norm_20261209/` (standalone rustc pattern) |
| Arm 1 on the development primes | designed-not-run | norm identity verified only at F113 + 28-bit fixture; re-verify on a degree-ℓ kernel over the development primes first |
| Arm 1 as a relation generator (pinned-primitive level) | blocked | the census measures a distribution; no oracle yet converts it into relations |
| Arm 2 2-isogeny square-class filter | blocked | not built as a relation generator (square-class modules are walk/discriminant tooling) |
| Arm 2 Richelot walk | blocked | recorded toy-scale negative, #7619 (no F_p-rational quadratic splitting) |
| Arm 2 fresh DP rho at development sizes | blocked | DP table does not fit above ℓ = 2^45.8; pooled ledger reference stands |
| Arm 3 at B = r^(1/5) (pinned-goal regime) | designed-not-run | 2-sum engine degenerate (≤ 10 table entries); needs the 5-sum instrument of the k-SUM round |
| End-to-end one-group comparison | blocked | arm 2's group is fixed by the cover construction; arm 1 has no oracle |
| Cloud/EKS scaling of any arm | out of scope this round | task constraint: local toy only |

## 10. v1.1 amendment (2026-12-10, frozen before the holdout run): witness-span admissibility precheck

The development matrix at the frozen `B = 64` config ran before this
amendment and produced two structural failures (p = 503, p = 1009:
"relation collection did not reach full rank" after running to
`max_trials`; the failed cells are retained, never rerolled). Diagnosis
(`examples/three_way_oracle_arms.rs --phase diag`, receipts in
`artifacts/diag_witness_span*.json`):

- **The witness-span obstruction.** Arm 3's maximum reachable rank is
  `1 + rank{e_i + e_j}` over GF(r), where the (i, j) are the keep-last
  witnesses of the pair table (the d column adds at most one dimension).
  At `B = 64`: p = 503 → span 45/64 (max rank 46 < 65); p = 1009 → span
  61/64 (max rank 62 < 65); p = 1511 → span 64/64 (max rank 65 = need);
  p = 1777 → span 64/64. The obstruction is structural, not a trial
  budget: the witness-key count is capped by the number of liftable
  abscissae (239 at p = 503, 526 at p = 1009), and no `B` in the grid
  {96, 128, 160, 192, 224} raises the span (measured;
  `artifacts/diag_witness_span_B*.json`). p = 503 and p = 1009 are
  therefore blocked for arm 3 at every `B` with this factor-base rule.
- **Frozen precheck.** Before any arm-3 cell at a new size or `B`, run
  the witness-span diag; a size is arm-3-admissible iff
  `max_reachable_rank ≥ B + 1`. The diag output is committed with the
  cell receipts. This precheck is outcome-independent (it reads only the
  curve, `B`, and the engine's table rule).
- **Known limitation (recorded, not fixed here).** The collectors drop
  `CollectStats` on the rank-shortfall path (the code comment promises
  to keep them); failed cells therefore carry stage totals and wall
  only, and the diag is the explanation of record. The return-shape
  refactor (six collectors, their tests and two external example call
  sites) is a follow-up, out of this protocol's scope.
- **No pending parameter changes.** The holdout cells run at the frozen
  `B = 64` (admissible at p = 1777 and at the holdout targets on the
  development curves, which fail at the same structural block as their
  development counterparts — recorded, retained).

## Sources checked (KB)

- `research-kb` revision `d47bbc4827ae4884b5df841f6110b2f2`
  (last_refresh 2026-11-20; ready = true; hybrid_current = false —
  lexical). Queries: "decomposition oracle prime field k-SUM factor base
  r^(1/5)"; "three-way oracle comparison structural smoothness descent
  generic table"; "Miller unit valuation smoothness two-puncture UFD";
  "has the three routes been compared on shared instances". Top hits:
  `source:874391bc…` (IDEA-20260731-015), `source:7d268ddb…`
  (IDEA-20260926-20ba8f), `source:a2b53326…`
  (LEAD-TRF-miller-cocycle-nonhom-transfer), and the shared-instance
  query's best hit scored 9.96 — no prior shared-instance three-way
  comparison found in the index; a miss is not proof of absence. The
  in-repo records (§1) are the primary sources for this protocol.
- In-repo prior art read before freezing: the smoothness assessment
  (`/home/adamburan/runs/ecdlp_smoothness_lead_assessment_20261209/`),
  the two-puncture class-group and native-norm reports (same runs tree),
  the cover ledger (§§2–3, 6, 11.5, 16),
  `research/prime_compact_table_20261209/PROTOCOL.md` (seed and B-rule
  patterns), `docs/ic/STANDARD_PANEL.md` (panel admissibility),
  `research/hecdlp_richelot_split_walk_20261209/RESULTS.md` (#7619
  negative), `docs/experiment-seeds.md`.
