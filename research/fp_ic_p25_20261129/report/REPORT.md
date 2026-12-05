# Prime-field ECDLP index calculus toward p^(2/5): what one night established

**Date:** 2026-11-29 · **Directory:** `research/fp_ic_p25_20261129/` · **PRs:** #5555, #5557, #5558, #5560, #5561, #5580, #5584 and the final continuation · **Kind:** research sweep, exponent ledger, and six development checks on a shared 4 vCPU container. Every measured number is `[pcc:unverified]`; nothing here is an admitted run, a leaderboard row or a `benchmarks/README.md` row.

## 1. Answer

No prime-field index calculus in the lab, in the literature reached tonight, or in tonight's experiments runs in O(p^(2/5)). The best measured pipeline (the m = 4 signed pair-spectrum meet-in-the-middle at p = 2^31 − 1) costs **n^(2/3)** counted group additions, measured over six primes, and needs **428×** the counted additions of matched rho on the same public target. The 2/5 exponent is reachable on paper in exactly one way: a decomposition engine that answers one residual in time r^(1/5) cheaper than every known method, the same missing factor of B = r^(1/5) at m = 4, 5 and 6. None of the three sub-problems the owner named supplies it today, and each check below says by how much.

![Distance to rho and to the 2/5 slope](fig_distance.svg)

## 2. The target, stated once

With a factor base of B = r^(1/5) points and sparse linear algebra B^2 = r^(2/5), the whole relation phase must also cost r^(2/5) in time and at most r^(2/5) in space (LEDGER.md §1, corrected in LEDGER_REVIEW.md and checked exactly in X1):

| m | what a 2/5 engine must do per residual | best known (generic k-SUM) | missing factor |
|--:|:--|:--|:--|
| 4 | decide "R ∈ S2 + S2?" in polylog time, refusals included, for r^(2/5) residuals | linear scan of the pair spectrum, D = B^2 per residual (measured θ = 1.00, X34) | B = r^(1/5) |
| 5 | find a 5-term decomposition in time B, for about 4B residuals | B^3 | B^2 per residual, B overall at the optimum |
| 6 | find a 6-term decomposition in time B^2, for about 11 residuals | B^3 | B |

X1 (exact desk computation) shows the per-attempt budgets for e = 2/5 are 0, 1/5, 2/5, 2/5, 2/5 for m = 4..8 when one attempt returns every decomposition of its residual, and that the m = 5 condition to beat rho is a per-attempt cost below r^(1/2); the ledger's stricter m ≥ 6 budgets and its r^(3/10) threshold hold only if each decomposition is paid for separately. The m = 4 budget, polylog per attempt, does not depend on the convention.

## 3. The six checks

| check | sub-problem | what ran | result `[pcc:unverified]` | moves |
|---|---|---|---|---|
| X1 | exponent theory | exact rational minimisation of the cost model, three controls, grid A/A | budgets above; ledger K1/K2 convention-dependent | neither |
| X34 | faster relation collection | new Rust collector on real prime-order curves; B677 reference reproduced on target 0 within 0.04 %; replay 173/173 rows identical | per-query cost exactly linear in the pair spectrum (θ = 1.00); B = 1200 needs **1.22×** fewer additions than the recorded B = 677 at 2^31 − 1; prime-ladder slope **0.667** [0.667, 0.668] over 2^21 to 2^31 | constant (1.22×) |
| X5 | denominator | frozen seed panel rerun with the current IC source; rho A/A identical; replay 17/17 records identical | IC 10,987,751 additions against matched rho median 25,643 (**428×**); wall ratio median 5.4 on a contended host; order holds at 0, 0.1 and 1 GAE per unpriced operation | neither |
| X2 | Gröbner / F4 | `pkm_tower_pilot --engine tower`, m = 4, Kummer against isogeny tower, N = 8, 12, 16 | solving degree equal for both towers: **6 at N = 8, 7 at N = 12** (isogeny multiply-adds 1.11× and 1.04× Kummer's); cost grows about 1,500× from N = 8 to 12; both N = 16 cells killed by memory (Kummer by the host OOM killer at 7 GiB, isogeny at the 12 GiB cap); A/A identical; verdict **INCONCLUSIVE** | none shown |
| X6 | generalized root finding | schoolbook all-roots of `tools/generalized-rootfinder` (field and polynomial modules unmodified), planted roots, d = 32..256 | counted multiplications grow as **d^1.7 to d^1.9**; positive 40/40, negative 8/8, A/A 48/48; FLINT arm not run (absent) | constant headroom only |

## 4. Sub-problem by sub-problem

**Faster relation collection.** The pair-spectrum collector's cost is set by one quantity, the number of pair-spectrum entries probed per residual, and X34 measures it as exactly linear (θ = 1.00 counted; wall grows slightly faster, 1.19, from cache effects). Re-balancing the factor base to B ≈ 1200 at 2^31 − 1 cuts counted additions by 1.22×, matching the model's 1.27× prediction; that is the one verified constant improvement tonight. Mean yield per residual is invariant under factor-base geometry (KN-FIND-007), so Sidon, tower or interval bases cannot change the attempt count. The exponent moves only if θ drops below 1, and every table-lookup design is bounded at θ = 1 by the claimed S·T^2 ≥ r tradeoff (LEDGER.md §4).

**Gröbner / F4.** The only exponent-moving signal within reach tonight was whether the isogeny tower, the one tower family not degenerate at infinity, keeps the F4 solving degree flat as the number of variables N = m·t grows while the Kummer tower's degree rises. On the two points this container could hold, the two towers reach the same solving degree (6 at N = 8, 7 at N = 12), with the isogeny tower needing 1.11× and 1.04× Kummer's multiply-adds, and the cost of both grows by about 1,500× between N = 8 and N = 12. The N = 16 cells exceeded the memory available (the recorded Kummer N = 16 run used 8.1 GiB alone; tonight's shared host killed it at 7 GiB, and the isogeny cell hit the 12 GiB cap), so whether the degree is bounded stays open and the verdict is INCONCLUSIVE. A 2/5 route through F4 needs a bounded degree at polylog cost (ledger P5, P6); nothing measured points that way. One bookkeeping caution from the positive control: the pilot reports a solving degree (4 at m = 2, t = 4) and a degree reached (5), and the lab's older tables quote the latter; comparisons must keep the two apart.

**Generalized root finding.** Root finding inside relation collection is a univariate all-roots step whose degree is fixed by m, so its cost is polylog in r already; X6 measures the lab's schoolbook routine at close to d^2 and leaves a fast-multiplication arm (FLINT is not installed here) as the only lever, a constant. The root-finding route that could move an exponent is small-root (lattice) recovery of summation-polynomial roots of size r^(1/5) per variable; the lab's lattice reach is r^(1/80) at m = 4 (sweep note R4, ledger P8), a factor 16 short in the exponent.

## 5. Distance remaining

- Measured: IC exponent 2/3 (X34 prime ladder) against rho's 1/2 and the target 2/5; distance to rho 1/6, to the target 4/15. In counted operations at 2^31 − 1 the IC pipeline is 428× matched rho (X5), or about 350× after the 1.22× re-balance (derived).
- Missing: one decomposition engine faster than generic k-SUM by a factor r^(1/5) per residual. The Kaarelson preprint's p^(o(1)) engine (sweep note R10) supplies it only beyond log2 log2 p of about 6 × 10^7 by its own table; it has never been run.

## 6. What tonight did not do

No EKS or S3 run (no AWS identity in this container); no validation gate, leaderboard row or `benchmarks/README.md` row; no geometry-change, near-linear-LA-only, Coppersmith S4 or generic k-SUM experiment (each is excluded by the ledger with a reason); nothing on a non-public target. The Prime31 graph crate does not build on current main because its F4-source dependency pins two production files that have since changed; the seed-panel crate was used instead and the gate was left untouched.

## 7. Sources

Sweep notes R1–R10 (`sweep/`), `LEDGER.md`, `LEDGER_REVIEW.md`, `PLAN.md`, `PROTOCOLS_TONIGHT.md`, and each check's `RESULTS.md`. Bench records `benchmarks/records/20261129T0744Z-fp-ic-p25-x5-seed-panel.json` and `…-x34-pair-spectrum-ladder.json`. The research-kb server was unreachable in this runtime; sweeps used direct reads and grep, recorded in each note.

## 8. Open leads, pursued 2026-11-29 afternoon (`../leads/`)

Protocol `leads/LEADS_PROTOCOL.md`, frozen before any lead run; every number `[pcc:unverified]`.

- **(a) F4 degree at N = 16: blocked.** The runner (`leads/a_f4_n16/run_a.sh`, cap 14.5 GiB, 3 h per cell, Kummer then isogeny alone) needs a pushed resume checkpoint before a background run; the checkpoint upload token expired on 2026-11-12 and minting one needs AWS credentials this container lacks. Unblock with `scripts/checkpoint.sh presign-upload --install` where credentials exist.
- **(b) FLINT root finder: 28× faster at d = 256 for p = 2^31 − 1 and 77× for p = 2^61 − 1** (`nmod_poly.roots()`, python-flint 0.9.0) against the schoolbook baseline on the same polynomials; both arms exact on 80/80 planted sets and 16/16 negatives; A/A 48/48. A constant only.
- **(c) Prime31 graph crate pins: left alone.** The copied ranges of `prime_fast.rs` are byte-identical to its pin, but the root-finding range of `glv_invariant_base.rs` was rewritten in #5274 and #5283 (fallible per-operation observer, different multiplication counts), so moving that pin would change what the crate's frozen results measure.
- **(d) Decomposition-engine idea round: no surviving proposal.** Three proposers (structured multiplicative-subgroup base, amortised precomputation, coordinate algebra) each conceded or were refuted by both refuters; the best fully charged exponents stay at 2/3 (structured base) and i/(2i−1) ≥ 1/2 (precomputation). The toy checks found no exploitable structure: Berlekamp–Massey complexity d/2 for the eliminated sequences and no approximately additive hash from coordinates (|z| ≤ 2.41 against a dlog-based positive control at z ≈ 10^5). Details in `leads/d_engine/RESULTS.md`.

## 9. Goal engine search (2026-11-30 and 2026-12-05, `../goal_engine/`)

The owner pinned the missing piece as the goal: a decomposition engine faster than generic k-SUM by r^(1/5) per residual. Round 2 (three Sonnet proposers: endomorphism orbits, covers over F_p, integer structure; `goal_engine/RESULTS.md`) found no mechanism that gains by any power of r. The four follow-ups the proposers named (`goal_engine/followups/RESULTS.md`) are all negative or constant-only: no additive structure in j = 0 orbit labels (|z| ≤ 2.72), the orbit base beats its multiplier control by a pricing-dependent constant 0.64 to 1.40 with equal slopes, no integer structure at m = 5 (and round 2's z = +5 withdrawn as a counting artefact), and the cover blow-up slope 0.96 [0.89, 1.02] to 2^20. Every number `[pcc:unverified]`. Distance to 2/5 unchanged.
