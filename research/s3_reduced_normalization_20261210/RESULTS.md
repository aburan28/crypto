# RESULTS.md — re-measured D_sol on the reduced system

All numbers `[pcc:unverified]`; toy tier (p = 17, K = 2^t ≤ 16, local host,
no cloud). Protocol is an exact reproduction of PR #7622's
`toy_macaulay_tower.py` in Rust (`src/measure.rs`): same grid μ_K × μ_K,
same instances (the frozen script's own draws, seed 20261210), same monomial
set {z₁^e₁z₂^e₂ : e₁+e₂ ≤ D} (exponents act mod K on the grid), same
threshold D_sol := first D with rank = K². The only changes are (i) the
corrected mod-p rank (full RREF; the frozen `rank_upto` overcounts —
NOTES.md §6) and (ii) the measured polynomial: the reduced S₃
f_red = (a−e₂)² − 4e₁(e₃+b) instead of f_elim = (x₂−x₁)²·f_red.

Raw data: `receipts/remeasurement.json`, `receipts/zero_test.json`,
`receipts/SHA256SUMS` (pinned by sha256; the runner is deterministic —
same commit, same inputs, byte-identical receipts).

## 1. Zero test (the normalization is verified)

220 random valid triples per instance (P₁, P₂ sampled from the curve's
F₁₇-points, P₃ = −(P₁+P₂) via the crate's own group law) give f_red = 0 on
660/660; 220 deliberately invalid triples per instance (x₃ off the root set
of the quadratic f_red(x₁,x₂,·), certified without circularity) give
f_red ≠ 0 on 660/660. Exhaustive stronger versions run as tests: every
ordered point pair on all three instance curves (f_red = 0 and the Vieta
identity e₂−a = −2mc on every valid pair), and the exact identity
f_elim = (x₂−x₁)²·f_red over all 17³ triples × four curves. The naive
candidate e₂−a is nonzero on 208/220, 188/220, 180/220 valid triples
(their zeros are exactly the horizontal / origin-passing line cases,
NOTES.md §5). Details and per-sample data: `receipts/zero_test.json`.

## 2. Re-measurement

Correct evaluation-rank curves (rank over F₁₇ of {z^k·f : deg k ≤ D} on
the grid), D = 1.. on the left, saturation values on the right:

**t = 2 (K = 4, a=10, b=16, xR=9; 3xR²+a = 15 ≠ 0):**

| poly | zeros on grid | max rank | D_sol (rank = K² = 16) | D_maxrank | D_sat |
|------|---------------|----------|------------------------|-----------|-------|
| f_red | 0 (unit) | 16 | **6** | 6 | 7 |
| f_elim | 4 (all diagonal) | 12 | none | 5 | 6 |

f_red curve: 3,6,10,13,15,**16**,16,… ; f_elim true curve: 3,6,9,11,**12**,12,…

**t = 3 (K = 8, a=5, b=14, xR=2; 3xR²+a = 0 — D3 hypothesis fails):**

| poly | zeros on grid | max rank | D_sol (rank = K² = 64) | D_maxrank | D_sat |
|------|---------------|----------|------------------------|-----------|-------|
| f_red | 6 | 58 | **none** | 12 | 13 |
| f_elim | 14 (8 diag + 6) | 50 | none | 11 | 12 |

f_red curve: 3,6,10,15,21,28,36,43,49,54,57,**58**,58,… ; f_elim true:
3,6,10,15,21,28,35,41,46,49,**50**,50,…

**t = 4 (K = 16, a=12, b=5, xR=3; 3xR²+a = 5 ≠ 0):**

| poly | zeros on grid | max rank | D_sol (rank = K² = 256) | D_maxrank | D_sat |
|------|---------------|----------|-------------------------|-----------|-------|
| f_red | 14 | 242 | **none** | 28 | 29 |
| f_elim | 30 (16 diag + 14) | 226 | none | 27 | 28 |

f_red curve at D = 1..12: 3,6,10,15,21,28,36,45,55,66,78,91 (identical to
the frozen buggy curve through D=12 — the frozen table stopped there, while
the true f_elim saturation is at D = 27–28); full curves in the receipt
(both stabilize well before the D_CAP=40, so no censoring).

The frozen (buggy) f_elim curves were reproduced exactly by the transcribed
algorithm (assertion `frozen_curve_reproduces_published_table`), pinning the
diagnosis: published D_sol 5 (t=2) and 10 (t=3) are rank-overcount artifacts;
">12" (t=4) survives only trivially (rank(12) = 91 < 256 under both
algorithms).

## 3. Reduced vs f_elim envelope, and the DERIVED.md bounds

| t | frozen f_elim D_sol (buggy) | corrected f_elim | reduced f_red D_sol (rank = K²) | reduced f_red D_maxrank | DERIVED d_F ≤ 2t+2 |
|---|------------------------------|------------------|----------------------------------|--------------------------|--------------------|
| 2 | 5 (artifact) | none (max rank 12 < 16) | **6** | 6 | 6 |
| 3 | 10 (artifact) | none (max rank 50 < 64) | **none** (6 grid zeros) | 12 | 8 |
| 4 | >12 | none (max rank 226 < 256) | **none** (14 grid zeros) | 28 | 10 |

Reading, with the distinctions the quantities demand:

- **The f_elim envelope 5/10/>12 is withdrawn as a D_sol sequence.** Under
  the corrected rank, f_elim never reaches the script's threshold at any t
  (its diagonal component caps the rank below K²), and 5/10 were overcount
  artifacts. Only t=4's ">12" was ever true of the corrected rank, and for
  the trivial reason that the cap is even higher there.
- **The reduced system's D_sol under the script's threshold is 6 (t=2),
  none (t=3), none (t=4).** At t=3,4 the non-existence is structural, not a
  degree bound: f_red has genuine grid zeros (xR is decomposable as
  x(P₁+P₂) with x₁,x₂ ∈ μ_K — DERIVED.md D1: the system is consistent, so
  no rank-K² saturation can occur at any D).
- **t-dependent growth (alpha > 0)?** Not in the D_sol sense: the reduced
  system shows no growing D_sol sequence (6, none, none), so this toy tower
  no longer supplies the growth evidence the frozen table appeared to give.
  The saturation degree to the *algebraic maximum* does grow (D_maxrank = 6,
  12, 28 for t = 2, 3, 4), but that quantity tracks the grid size K (the
  wrap-around structure z^K = 1), not a degree intrinsic to f; it is not the
  gap card's D_sol(tower_t, m). The A4/H_T card therefore remains a gap:
  nothing in this corrected measurement establishes alpha > 0.
- **Relation to DERIVED.md.** d_F ≤ 2t+2 (D4) concerns the no-fall
  certificate degree of the tower system, a different quantity from this
  evaluation-rank saturation; at t=2 the reduced D_sol = 6 equals 2t+2 = 6,
  and the measured d_F = 4…6 of DERIVED.md is far below all saturation
  degrees here — consistent with DERIVED.md's own reading (falls lower the
  refutation degree; the rank-saturation toy measures something else). The
  t=3 instance also violates D3's hypothesis 3xR²+a ≠ 0 (det M = 0), so D3's
  ffd = 4 statement does not apply to it as stated; the t=2,4 instances do
  satisfy it.

## 4. Reproduction

```sh
cd research/s3_reduced_normalization_20261210
cargo test --release          # 30 tests: zero test, identities, rank pinning
cargo run --release           # regenerates receipts/ (deterministic)
sha256sum -c receipts/SHA256SUMS   # (run from receipts/)
```

Host: local x86-64 container, rustc 1.100.1, no cloud/EKS this round.
Runtime ≈ 4 s single-threaded. Receipts contain the full rank curves
(D ≤ 40), zero sets, the buggy-curve reproduction, the zero-test samples,
the seed manifest (splitmix64 seeds in `receipts/zero_test.json`; frozen
instance seed 20261210) and the git/rustc provenance.
