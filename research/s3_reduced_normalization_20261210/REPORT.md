# Reduced-S₃ normalization for the Kummer m=2 tower and re-measured D_sol

**Run date:** 2026-12-10 (UTC)
**Branch:** `research/s3-reduced-normalization-20261210` (worktree
`/home/adamburan/work/wt-s3-normalization-20261210`), tracking PR #7636
(ACTIVE-only, merged) and this study's work PR.
**Base:** `origin/main` at `abcb20f0ed` when the branch was created.
**Standing:** all numbers `[pcc:unverified]`; toy tier (p = 17, K ≤ 16);
local host only (no cloud/EKS this round); no new PCC-* ids (no
coordinate-input evaluator exists); no benchrec record (no benchmark run).
**Companion:** [NOTES.md](NOTES.md) (derivation), [RESULTS.md](RESULTS.md)
(measurement), [LEAN_STATUS.md](LEAN_STATUS.md) (formalization),
[S3_RANK.svg](S3_RANK.svg) (rank curves),
`receipts/` (raw JSON + SHA-256).

## 1. Question and scope

PR #7622 (branch `research/iteration-10-20261209`, frozen) measured
rank-saturation D_sol of the Kummer m=2 tower over F₁₇ on the elimination
form f_elim and reported D_sol = 5 (t=2), 10 (t=3), >12 (t=4), with the
caveat that f_elim may carry extra components beyond the reduced S₃ and that
its naive x-only candidate x₁x₂+x₁x₃+x₂x₃−a failed the numeric zero test.
The task (gap card A4/H_T,
`research/notes/ecdlp-general/RESEARCH_ALGEBRAIC_IC_LOWER_BOUND.md` §7.1):
identify the correct b≠0 normalization, verify it, and re-measure D_sol on
the reduced system on the same grid.

## 2. What was done

1. Read the exact measured object (`toy_macaulay_tower.py` on the lane
   branch) and ran it unmodified in a scratch dir: it reproduces the
   published table.
2. Extracted the frozen instances by replaying the script's RNG (seed
   20261210): t=2 (a=10,b=16,xR=9), t=3 (a=5,b=14,xR=2), t=4 (a=12,b=5,
   xR=3); pinned by reproducing the published buggy rank curves exactly.
3. Built a standalone pure-std Rust crate
   (`src/`: F₁₇ field, affine group law, f_red/f_elim, zero test, correct
   full-RREF mod-p rank, verbatim transcription of the frozen buggy rank,
   pure-std SHA-256, deterministic JSON; 30 tests, all passing).
4. Derived and verified the reduced S₃ normalization
   **f_red = (a−e₂)² − 4·e₁·(e₃+b)** (Vieta elimination of the line
   parameters; NOTES.md §2), the exact identity **f_elim = (x₂−x₁)²·f_red**
   (exhaustive over all 17³ triples × four curves), and the quadratic-in-x₃
   root structure that certifies invalid triples without circularity.
5. Ran the zero test: 220 valid triples per instance (P₃ = −(P₁+P₂) via the
   crate's own group law) give f_red = 0 on 660/660; 220 invalid triples per
   instance give f_red ≠ 0 on 660/660; exhaustive over-all-pairs tests pass.
6. Re-measured the evaluation-rank profile on the identical grid, instances,
   monomials and threshold, with the corrected rank, for both f_red and
   f_elim (RESULTS.md; `receipts/remeasurement.json`).
7. Formalized the bridge identities in `aburan28/crypto-lean`
   (`CryptoLean/Semaev/S3Reduced.lean`, PR #53): the symmetric form equals
   `S3`, the standalone cofactor identity, `f_elim = (x₂−x₁)²·S3`, the Vieta
   elimination both ways, and the existential-sign central identity; built on
   the pinned toolchain with `#print axioms` receipts
   (`lean/axioms_receipt.txt`; scope notes in LEAN_STATUS.md).

## 3. Findings

### 3.1 The normalization is identified and verified

f_red(x₁,x₂,x₃) = (a−e₂)² − 4e₁(e₃+b) — total degree 4, bidegree (2,2) in
(x₁,x₂) with x₃ fixed, matching DERIVED.md D8's "bidegree (2,2) curve" and
D3's tower normal form. It vanishes exactly when some sign choice (±√u_i)
is collinear (realizable as P₁+P₂+P₃ = O over F̄_p). f_elim factors
exactly as (x₂−x₁)²·f_red: the "extra components" suspected in PR #7622 are
exactly the double diagonal, which contributes K grid zeros and caps
f_elim's rank below the script's own threshold at every t.

### 3.2 Why the naive candidate failed

For a collinear triple on y = mx + c, Vieta gives e₂ = a − 2mc, so the
candidate e₂ − a equals −2mc and vanishes only on horizontal lines (m = 0)
or lines through the origin (c = 0): 12/220, 32/220, 40/220 sampled valid
triples per instance, with zero exceptions outside those two line types.
It is not a normalization of any curve model's S₃ — it is the elimination
condition with the −2mc term dropped.

### 3.3 The frozen measurement is broken twice over

(i) The frozen `rank_upto` overcounts at saturation (single-pass reduction
against a non-echelon basis with `argmax` pivots; dependent rows survive and
are counted). (ii) f_elim's diagonal component makes its threshold
(rank = K²) unreachable at every t. Published D_sol 5 and 10 are artifacts;
">12" survives only trivially (rank(12) = 91 < 256 under both algorithms).

### 3.4 Re-measured D_sol (corrected rank, same grid/instances/threshold)

| t | f_elim frozen (buggy) | f_elim corrected | **f_red D_sol (rank = K²)** | f_red D_maxrank | DERIVED d_F ≤ 2t+2 |
|---|------------------------|------------------|------------------------------|-----------------|--------------------|
| 2 | 5 (artifact) | none (max rank 12) | **6** | 6 | 6 |
| 3 | 10 (artifact) | none (max rank 50) | **none** (6 grid zeros) | 12 | 8 |
| 4 | >12 | none (max rank 226) | **none** (14 grid zeros) | 28 | 10 |

At t=3,4 the reduced system is *consistent* (f_red has genuine grid zeros:
xR decomposable as x(P₁+P₂) with x₁,x₂ ∈ μ_K; DERIVED.md D1), so no
rank-K² saturation exists at any degree. The t=3 instance also violates D3's
hypothesis 3xR²+a ≠ 0 (det M = 0).

### 3.5 t-dependent growth (alpha > 0)?

**No, not in the D_sol sense.** The reduced system shows no growing D_sol
sequence (6, none, none), so the corrected measurement does not supply the
growth evidence the frozen table appeared to give; the A4/H_T card stays a
gap. The saturation degree to the algebraic maximum does grow (6, 12, 28),
but it tracks the grid size K, not a degree intrinsic to f, and is not the
gap card's D_sol(tower_t, m).

## 4. Classification

Class **accounting** (correction): the frozen numbers changed because the
instrument (rank function) and the measured object (diagonal component) were
wrong, not because an algorithm changed. No speedup, exponent, solver or
leaderboard claim. The f_elim envelope 5/10/>12 is withdrawn as a D_sol
sequence; the gap card A4/H_T remains open.

## 5. Sources checked

- Lane branch `refs/heads/research/iteration-10-20261209` (head 249d58ed04):
  `research/l1_a4_20261209/A4-START.md`, `toy_macaulay_tower.py`.
- `research/notes/ecdlp-general/RESEARCH_ALGEBRAIC_IC_LOWER_BOUND.md` §7.1;
  `research/prime_fall_degree_20261027/DERIVED.md` D1–D10; PR #7622 body.
- KB (research-kb): status revision `d47bbc4827ae4884b5df841f6110b2f2`,
  last refresh 2026-11-20 (predates the December lane notes, read directly
  from the branch). Queries and hits in NOTES.md §8; the top S₃-normalization
  hit cites Semaev 2015 §2 eq (1) for the short-Weierstrass model (char ≥ 5),
  consistent with the derivation. No competing normalization found.
- Background literature (not re-derived): Semaev's summation polynomials;
  Frese's thesis for the classical S₃.

## 6. Reproduction

```sh
cd research/s3_reduced_normalization_20261210
cargo test --release            # 30 tests
cargo run --release             # regenerates receipts/ (deterministic)
python3 gen_svg.py              # regenerates S3_RANK.svg from the receipt
python3 render_report.py        # regenerates REPORT.pdf
cd receipts && sha256sum -c SHA256SUMS
```

## 7. What this does not claim

- No D_sol for the actual tower system of the gap card (this is the toy
  evaluation-rank proxy of PR #7622, corrected).
- No claim about larger p, larger t, or non-Kummer towers.
- No speedup/exponent/solver claim; no leaderboard, scoreboard, progress or
  benchmark change (no priced row moves).
- The Lean formalization landed as
  [aburan28/crypto-lean#53](https://github.com/aburan28/crypto-lean/pull/53)
  (branch `research/s3-reduced-normalization-20261210`, commit `b2775c6`,
  module `CryptoLean/Semaev/S3Reduced.lean`): six bridge theorems including
  the existential-sign central identity, built on the pinned toolchain
  (leanprover/lean4:v4.35.0, Mathlib rev cfc55fc5…) with `#print axioms`
  receipts at [`lean/axioms_receipt.txt`](lean/axioms_receipt.txt); scope
  notes in [LEAN_STATUS.md](LEAN_STATUS.md). All `[pcc:unverified]` as
  formalization substrate, not measurement.

## 8. Open threads

- The gap card A4/H_T remains open: no proved lower bound on D_sol(tower_t)
  and the toy tower no longer supplies growth evidence.
- The t=3 instance's D3-hypothesis violation (3xR²+a = 0) is a caveat on
  any future ffd statement for that draw.
- If a growth signal is wanted from this toy family, the natural next step
  is instances where xR is NOT decomposable on the grid (f_red a unit at
  every t) and a column-side charging rule matching the gap card's model.
