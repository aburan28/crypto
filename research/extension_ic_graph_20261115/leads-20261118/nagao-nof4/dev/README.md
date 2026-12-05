# nagao-nof4: the Nagao descent without F4 (dev, not frozen)

Status: **dev, not frozen**. Dev record, 2026-12-03 (item 1 of the pinned goal). Every number here is
[pcc:unverified]. There is no protocol, nonce or frozen build. A forked agent produced it in scratch only and
committed nothing.

## Outcome in one paragraph

No F4-free exact solver found here beats the replay plus the linear stage. Option (a), the parametric
elimination in the trace's order, comes closest: it is a precomputed straight-line program of the replay's
arithmetic, so it costs no more than the replay. While characterising it, I found that the replay does work
whose result is structurally discarded. 28 of the 125 trace pair rows reduce to zero in their step's RREF on the certification residuals (not always: 52 of 7,056 later replays fell short and were redone; REDTEAM F4), and
61 of the 97 RREF pivot rows (those pivoting on lcm columns) are back-substituted and then thrown away. The
prototype removes both exactly. On 12 p1009 targets (arm l1c1) the required det.json fields are byte-equal to
the unpatched arm and to the frozen run. Measured counted ratios: R_nagao 0.806 and R_descent_window 0.848
(per target 0.824 to 0.933) [pcc:unverified]. The saving is algorithmic: these row operations are no longer
executed. It is not an accounting change.

## 1. The system

Source: `cover::nagao_decompose_using` in the l1c1-cost counted build (`jv_cover.rs`, `f4_fp.rs`,
`zero_dim_la_counted.rs`; the hashes are in `dev-sources.sha256`).

- **Setting.** The residual is a reduced degree-3 divisor `(u, v)` on `y² = f_H` over F_{p²} = F_p[θ]/(θ² − w),
  where u is monic of degree 3, v has degree ≤ 2 and f_H has degree 7. The function is `µ y + A` with
  `µ = x + µ₀`, `L = λ₀ + λ₁x` and `A = L·u − µ·v` (the code's `A_k`). Then `(µ² f_H − A²)/u` is the monic
  sextic `q(x) = W·µ² + 2v·µ·L − u·L²`, where `W = (f_H − v²)/u` is monic of degree 4.
- **Variables.** VARS = 6: `(a₀, b₀, a₁, b₁, c₀, d₀)`, the F_p coordinates of `λ₀, λ₁, µ₀ ∈ F_{p²}`.
- **Equations.** `Im q_k = 0` for k = 0..5: six quadrics over F_p with 28 monomials each (`WeilForms::polys`).
  The coefficients of `q_k` are affine-linear in the residual data (u, v, W):
  - µ₀² ↦ W_k
  - µ₀λ₀ ↦ 2v_k
  - µ₀λ₁ ↦ 2v_{k−1}
  - λ₀² ↦ −u_k
  - λ₀λ₁ ↦ −2u_{k−1}
  - λ₁² ↦ −u_{k−2}
  - µ₀ ↦ 2W_{k−1}
  - λ₀ ↦ 2v_{k−1}
  - λ₁ ↦ 2v_{k−2}
  - constant W_{k−2}

  For example `q₅ = 2µ₀ − λ₁² + W₃`, so `Im q₅ = 0` reads `2d₀ − 2a₁b₁ + Im W₃ = 0`. The residual enters
  through 12 F_p coordinates (u₀..u₂, v₀..v₂). W is computed from them in the Weil-forms phase (0.5%).
- **Number of solutions.** Over F̄_p there are generically 2⁶ = 64 solutions (Bézout for six quadrics). The
  grevlex staircase has 64 standard monomials (δ = 64 on 7056 of 7068 profiled residuals, 62 on 12). The
  multiplication matrix M_{x₆} is 64 × 64: 44 shift columns form 20 chains under x₆, and 20 non-trivial
  columns hold about 1234 of 1280 entries nonzero. The F_p-rational solutions number about Poisson(1).
- **F4 replay (C1 trace).** Six steps of degrees 2 to 7 with 125 pair rows, from 6 inputs to 42 polynomials
  (36 new). Before this prototype, the first replay of t0000 does 213,733 cascade row ops (pair rows by
  reducers) and 89,660 RREF row ops. It also does 263k word ops and 47k probes, mostly symbolic preprocessing
  (`stepstat.txt`).
- **Linear stage (`fast_stage`).**
  1. Normal-form table: M_{x₆} and the read functionals NF(1), NF(x_i).
  2. Krylov on M_{x₆}ᵀ from a random w: 2δ − 1 = 127 products, giving 6 sequences of 2δ terms.
  3. Berlekamp–Massey on the x₆ sequence: the minimal polynomial f of degree 64.
  4. Roots in F_p: x^p mod f by 10 squarings modulo a degree-64 polynomial, then gcd(f, x^p − x) and a
     split.
  5. Read-out: each root gives the other five coordinates from the sequences through the Q_j chain, and each
     candidate is checked against the six input quadrics.

## 2. Options and counted estimates

The p1009 prices are mul 1230, add 130 and word 64 bitops, so one multiply-add costs 1360. The baseline per
residual is about 7.1e8 bitops [pcc:unverified]. The full table is in `estimates.json`.

| Option | Per-residual cost (multiply-adds) | Against replay + linear stage |
|---|---|---|
| (a) parametric elimination as the trace SLP | ≤ 3.03e5 (replay arithmetic); 1.98e5 with dead code removed (measured) | the only one that wins |
| (a) symbolic map in the 12 residual coordinates | not attempted; no compact form other than the trace SLP was found | n/a |
| (b) Macaulay at degree 7 (1716 cols, 2772 rows, rank 1652) | ≥ 1e9 | >3000× worse |
| (b) u-resultant / hidden variable | ≥ 5e8 | far worse |
| (b) split λ, λ̄ over F_{p²} (8 × 4 syzygy matrix N(Y), cubic entries) | its 4 × 4 minors are again a system | no smaller formulation |
| (c) dense Hessenberg charpoly of M_{x₆} | 8.7e5 | ≈5× the Krylov 1.6e5 |
| (c) det of the 20 × 20 block-companion polynomial matrix, 65-point evaluation | 2.5e5 | ≈1.5× Krylov |
| (c) Bareiss over F_p[x] on the same matrix | 3e6 | worse |
| (c) block Wiedemann with the 6 read functionals, matrix BM | 9.4e4 products + 5e4..8e4 BM | within ±5% of the linear stage |
| (d) replay dead-code elimination (prototype) | 3.03e5 → 1.98e5 replay row ops | measured below |

These are estimates [pcc:unverified]. research-kb was not reachable: `scripts/research-kb` found no
executable, so no source_ids were recorded. The repository search found no prior F4-free or parametric
attempt on this lane.

## 3. Prototype (`patches/`, applied in this order to the nagao-early-abort dev tree's `f4_fp.rs`)

1. `stepstat.py` prints uncharged per-step statistics (`F4_STEPSTAT=N`).
2. `prune.py`. With `F4_PRUNE=K`, each replay records which trace rows reduce to zero in the step RREF
   (`rref32_deferred` reports its dead source rows) and each step's rank. After K replays that match the trace
   and agree on every mask and rank, later replays skip the dead rows. The pruned rows' leading monomials are
   still marked as lcm columns.
3. `prune_diag.py` adds the stderr diagnostics.
4. `prune_done.py` keeps the pruned rows' leading monomials `done` in symbolic preprocessing, so that no
   reducer is put on them. Otherwise the matrix changes: the first attempt without this lost 3 pivots at
   step 3.
5. `prune_redo.py`. A pruned step short of the recorded rank is redone with all its rows, and that replay is
   not pruned further. Nothing of the step has entered the basis yet, and the wasted attempt stays counted.
   Disagreeing certification replays restart the certification.
6. `backskip.py`. In a replay, back-substitution is skipped for pivot rows whose pivot column is an lcm
   column. F4 discards those rows, and `back` reads only forward rows.

All bookkeeping (mask build and compare, trace-row compare, the done-set compares, the back mask) is charged as
word ops through the same `jv_bitops` hooks. With `F4_PRUNE` unset, the binary's counted output equals the
frozen run's `arm-l1c1.primary.counted` det.json exactly on all 12 targets (`counted` included).

**Why it is exact.** A dead row lies in the span of the rows before it, so dropping it leaves every later
row's reduction and the RREF over the live rows unchanged. The `done` patch keeps the column set and reducers
of the live rows identical. Rank cannot rise under specialisation, so when the certified rank is the generic
rank, a residual whose pruned rows reach that rank has the same row space as the full set, and so the same new
polynomials. A residual short of the rank is redone in full. The remaining assumption is that 3 consecutive
agreeing replays give the generic rank, which is a Schwartz–Zippel-type certificate. A frozen run should state
it, or run a shadow arm that also does the full replay and compares.

## 4. Measured (12 p1009 targets t0000–t0011 of the l1c1-cost run, arm l1c1; `compare.json`)

| Version | R_nagao | R_descent_window | Required fields identical |
|---|---:|---:|---|
| v1: prune, full-F4 fallback | 0.871 | 0.899 | 12/12 (`trace` tally differs) |
| v2: + step redo, re-certification | 0.863 | 0.893 | 12/12 (all fields) |
| v3: + back-substitution skip | **0.806** | **0.848** | 12/12 (all fields) |

All numbers are [pcc:unverified]. Per target (v3), as R_nagao / R_descent_window:

| Target | R_nagao | R_descent_window |
|---|---:|---:|
| t0000 | 0.804 | 0.847 |
| t0001 | 0.805 | 0.824 |
| t0002 | 0.805 | 0.854 |
| t0003 | 0.804 | 0.858 |
| t0004 | 0.804 | 0.865 |
| t0005 | 0.807 | 0.859 |
| t0006 | 0.817 | 0.933 |
| t0007 | 0.810 | 0.902 |
| t0008 | 0.810 | 0.845 |
| t0009 | 0.805 | 0.835 |
| t0010 | 0.809 | 0.853 |
| t0011 | 0.806 | 0.844 |

Targets with few residuals show smaller window savings because the 3 certification replays and the learning
run weigh more.

- **Identity.** chain_at_end, rows, scalar, accepted_at, tau, tau1 and processed are byte-equal to the unpatched
  arm and to the frozen run on all 12. So are verified, full_rows, l1_rows and the trace tally.
- **Base arm** (no trace replay), t0000–t0002: identical, R = 1.0. The patch is inert there.
- **Redo events.** 52 over about 7,080 replays: 22 at step 3, 10 at step 4, 15 at step 5 and 5 at step 6.
  t0006 re-certified twice and then pruned.
- **Per pruned residual (t0000).** Replay row ops fall from 303,393 to 198,230: cascade 213,733 → 156,408 and
  RREF 89,660 → 41,822 (`stepstat.txt`).
- **Thread CPU P/B over the whole arm.** 0.966 (per target 0.86 to 1.21). This was a single run on a
  non-isolated host, so it is indicative only.
- **End to end.** The descent is about 31% of the p1009 total (SUMMARY.md:316; e2e-l1c1/README.md gives 15.9%, which would make it about 2.4%; REDTEAM F8), so a 0.848 descent window is about 4.7% end to
  end. This is an estimate [pcc:unverified].

**Algorithmic or accounting.** All of the saving is algorithmic: rows and back-substitutions are no longer
computed. Nothing is relabelled. The certification replays, the bookkeeping and the redone attempts are
charged in full.

## 5. Recommended frozen-protocol design

- **Build.** The l1c1-cost counted build plus the six patches, without `stepstat.py`, or with it inert. Arm A
  leaves `F4_PRUNE` unset, which must reproduce the frozen counted det. Arm B sets `F4_PRUNE=3`. Same binary.
- **Targets.** Cold, public, fresh p1009 targets, at least 24, plus the ladder primes. Pre-register R_nagao and
  R_descent_window per target, the identity of every det field except `counted`, the redo count, the
  re-certification count, and indicative CPU.
- **Certification.** Pre-register the generic-rank assumption with K = 3. Add a shadow arm on a subset that runs
  the full replay beside the pruned one and asserts identical new polynomials per step.
- **Leaderboard.** If the result holds, it is a descent-phase component result. Record its distance to rho
  through the end-to-end composition as usual.

## 6. Next-best levers (not done)

1. **Cache the symbolic preprocessing per trace step.** About 1.9e7 bitops of words and probes per residual,
   at most 2.6% of Nagao.
2. **Prune pivot rows that feed no kept row** (dependency closure inside the RREF). This is unmeasured, and
   unlike rank it is not checkable per residual.
3. **The cascade**, now 79% of the pruned replay: reorder or share reductions among pair rows of the same
   generator.
4. **Linear stage.** Block Wiedemann with the 6 read functionals is about neutral unless matrix BM costs less
   than 5e4.

## 7. v4: the span check, F9, custody and shadow (2026-12-04)

Every number in this section is [pcc:unverified]. Only the dev targets t0000–t0002 were run: p1009, the
l1c1-cost frozen inputs, as `runarm.sh` stages them. The per-target table is `compare-v4.json` (`summ4.py`).

### 7.1 What v4 adds (`patches/spancheck.py`, `shadow.py`, `backskip_only.py`)

- **F1, the span check.**
  - After a pruned step passes the rank check, k combinations of the skipped pair rows are reduced top-down
    against the pruned step's reducer rows and RREF rows.
  - A monomial outside the pruned matrix is reduced by the reducer symbolic preprocessing would choose.
  - Pair-row leading monomials stay `done`.
  - A nonzero remainder redoes the step with every trace row, as the rank-shortfall redo does.
  - The coefficients come from the logical stream `nof4-spancheck/v1`. It is keyed by `F4_PRUNE_SEED`, the
    replay ordinal, the step, the combination and the row.
  - `F4_PRUNE>0` refuses to run without `F4_PRUNE_CHECK`, and without `F4_PRUNE_SEED` when the check is on.
  - Every check operation is charged at the replay's prices.
  - Why a pruned row in that span leaves the step's new polynomials unchanged, and the error bound: see
    `../PROTOCOL.md` section 5.
- **The back-substitution skip needs no check.** This is confirmed in code. `back(i)` reads only
  `known[i+1..]`, the forward rows, and a skipped row pivots on an lcm column that the new-polynomial filter
  drops.
- **F9.**
  - `rref32_deferred` takes `BACK_KEEP` at entry, so the deadline return leaves no mask behind.
  - `PRUNE_DONE` and `PRUNE_DONE_V` are cleared right after symbolic preprocessing.
- **F1 and F4 logging.** After each redo, a `PRUNE redo-full` line gives the full step's rank.
- **F2.**
  - `runarm.sh` writes `<tag>-<arm>.run.json` for each run: the binary SHA-256, every `F4_*` value, argv,
    and the det, log and hash-file SHA-256.
  - The binary prints its `F4_*` configuration once to the log.
- **Shadow.**
  - `F4_BASIS_HASH` writes one line per replay with an FNV-1a hash of the returned basis.
  - `F4_PRUNE_SHADOW=1` first runs the same replay unpruned and uncounted, and records its hash beside it.
- **Arm C (`F4_BACKSKIP=1`).** The back-substitution skip alone, without row pruning.

### 7.2 Results on t0000–t0002 (2,709 replays; `compare-v4.json`)

Identity:

- Every check below passed on all three targets.
- Arm A (v4 binary, no flag) is byte-identical to the frozen counted det, `counted` included.
- P4 (`F4_PRUNE=3`, k = 6), S4 (P4 with the shadow), C4 and SC4 equal the frozen det in all 27 keys except
  `counted`.
- S4's `counted` equals P4's, and SC4's equals C4's, so the shadow charges nothing.
- The per-replay basis hashes of A4, P4, S4 and C4 are equal at every ordinal.
- Every shadow hash equals its run's hash: 2,674 pruned replays compared basis to basis.
- With the check off, `counted` equals v3's P3 run, so v4 adds no charged work when the check is off.

Pruning and checks:

- 2,674 of the 2,709 replays were pruned. They ran 10,673 span checks, and none failed.
- 17 steps were redone for a rank shortfall. In every redo the full step reached the certified rank, so a
  certified-dead row was live on those residuals. No full step exceeded the certified rank.

| Arm | R_nagao | R_descent_window |
|---|---:|---:|
| P4k0: pruning, check off (equals v3) | 0.8050 | 0.8354 |
| P4k1: k = 1 | 0.8471 | 0.8709 |
| P4k5: k = 5 | 0.9892 | 0.9909 |
| **P4: k = 6 (the bound's k)** | **1.0247** | **1.0208** |
| **C4: back-substitution skip only** | **0.9434** | **0.9522** |

- **Check share.** At k = 6 the check is 21.44% of P4's Nagao cost: (P4 − P4k0) / P4.
  - Per target: t0000 21.51%, t0001 21.43%, t0002 21.40%.
  - The added work is almost all row operations: 66.9M extra multiply-adds on t0000, about 29k per checked
    step.
- **Why the check costs so much.** One random combination of 7 to 9 dense pair rows meets nearly every
  reducer column. Reducing it costs about one pass over the step's reducer block, which has 2.4k to 5.8k
  entries at steps 3 to 6. That is about 0.036 of arm A's Nagao per combination. The pruning saves about
  0.195, so the break-even is k ≈ 5.4.
- **The bound needs k = 6.** With the protocol's cap of 2·10⁶ checks, the union bound of 10⁻⁹ needs k = 6 at
  p = 383, 661 and 1009; k = 5 would do at p1511 alone. So the sound check removes the whole gain.
- **A dual form gives the same floor.** A random functional orthogonal to the step's row space costs the
  same pass over the reducer block per functional.
- **Arm C keeps the part of v3 that needs no certificate**, about 5.7% of Nagao.

### 7.3 Freeze-candidate build and ladder compatibility

- **The build.** `../build/build.sh` assembles the l1c1-cost tree from commits, not from the scratch dev
  tree, and applies the nine patches to the frozen `f4_fp.rs` (`bcb86ec1…`), giving `b924f53a…`.
- **Counted arms on t0000–t0002.** Arm A's counted det is byte-identical to the frozen det. B and C differ
  only in `counted`, with equal basis hashes.
- **Wall on t0000.** HOOKS=0 dets of A, B and C are byte-identical to the frozen wall det.
- **Ladder p383 t0000.**
  - Arm l1c1 with the dev binary ran to completion on 35 residuals.
  - It certified the same mask (97 of 125 rows live, ranks [3, 17, 27, 23, 18, 9]).
  - A and B agreed on every det key but `counted` and on all 34 basis hashes.

### 7.4 Smoke of the draft `run.sh`

A reduced copy of `run.sh` was run in scratch. It differs only in its sizes: held-out t0012–t0013, one
fresh target (pool of 4), ladder index 0 at each prime, shadow on the first of each, and wall on 2 targets
× 2 rounds. The `SOURCES.sha256` check was bypassed, since that file is generated at freeze.

- **First attempt.** It stopped at ladder p383: the frozen l1c1-cost driver refuses every p other than
  1009. `build/build.sh` now also builds `nof4_counted_ladder` through `../ladder/build/patch_ladder.py`
  (`8f53edaf…`), and `run.sh` uses it for ladder rows only.
- **Second attempt.** It ran end to end in about 6 min, build included. Custody, the counted gates (REPRO
  on the held-out targets, IDENT, HASH, REDO, mask), the shadow gates and the wall det gates all passed.
  - 7 targets, 3,960 replays, 3,915 of them pruned, 21 rank redos, 0 span-check redos.
  - Shadow: on all 6 shadowed targets every pruned replay's hash equals the unpruned replay's.
  - 29,888 counted span checks, with a union bound of 6.1·10⁻¹⁴.
- **Ratios** (7 targets; the CIs are not meaningful at this size):

| Metric | Point |
|---|---:|
| R_nagao_B | 1.0245 |
| R_descent_window_B | 1.0192 |
| R_nagao_C | 0.9432 |
| R_descent_window_C | 0.9556 |
| R_e2e, compose, held-out, B / C | 1.0017 / 0.9960 |
| descent share of A, compose, held-out | 0.1125 |

- **Wall.** The A/A ratio was 0.955 with CI [0.927, 1.014] on 2 targets, so the gate reported NOISE and
  B and C are NOT-RESOLVED, as designed.

All of these are [pcc:unverified] and discarded; the frozen run decides.

## Files

| File | Contents |
|---|---|
| `README.md` | this record |
| `patches/*.py` | the six v3 patches, and the three v4 patches (`spancheck`, `shadow`, `backskip_only`) |
| `build.sh` | counted dev build of v3 or v4 from the base tree: flock, -j 2, 600 MB disk guard |
| `runarm.sh` | runs an arm on l1c1-cost targets and writes a `run.json` record per run (v4) |
| `summ.py` | identity and ratios (v3) |
| `summ4.py` | v4 identity, hashes, k sweep, arm C |
| `compare-v4.json` | v4, per target (t0000–t0002) |
| `compare.json` | v3, per target |
| `progression.json` | v1–v3 summaries |
| `stepstat.txt` | per-step statistics |
| `estimates.json` | option cost estimates |
| `dev-sources.sha256` | source and binary hashes |

The cargo target and binaries were deleted after the runs. The per-run det, time and log files (about 2.6 MB) remain in the session scratch `nagao-nof4/runs/`, with the patched source tree.
