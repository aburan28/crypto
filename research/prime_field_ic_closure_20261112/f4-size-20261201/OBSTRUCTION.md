# F4 / PC size lower bounds for (U) Semaev systems: round 8 (f4-size, 2026-12-01)

Standing: everything here is `[pcc:unverified]`. These are desk arguments plus toy computations on the shared VM (msolve, python-flint). No pcc claim was filed. Nothing was run on EKS; raw msolve inputs/logs stay in scratch (SHA-256 in the landing PR body).
Notation follows round 7 (`scratchpad/r7/pc-lower-bound/README.md`):
- m is the arity, d = |B| = deg f, and e = 2^{m-1}.
- Δ = m·e, s = m(d−1), and J = (f(x_1), …, f(x_m)).
- A = k[x]/J ≅ F_p^{B^m}.
- S_R is the target's Semaev polynomial and D_ff = Δ + max(0, d − e).

Goal: a lower bound of order |B|^{m/2−1+ε} on the cost of any F4 run. **Verdict: not proved. This note isolates the obstructions and proves three partial results.**

## 1. Results

| # | Statement | Status |
|---|---|---|
| G4 | The m = 4 gap: D_PC = D_ff at d = 10, 12 (two fresh seeds each) and at d = 16 (f4-model data) | **Settled for these instances.** msolve gives D_F4 = D_ff and GB = {1} (4/4 fresh, `out/m4gap.jsonl`). With D_PC ≤ D_F4 and round 7's PC-LB (D_PC ≥ D_ff), equality follows. It is a finite check, not a proof for all d |
| SR | **Split-rank bound.** Fix a split x = (y, z), with y = (x_1..x_k) and z the other m−k variables. Suppose any polynomial q agrees with 1/S_R on B^m, or q·S_R ≡ c ≠ 0 mod J. Then q has at least ρ_k(R) := rank_{F_p}[1/S_R(a,b)] distinct y-exponent vectors, with a ∈ B^k and b ∈ B^{m−k}. More generally, any representation q = Σ_{α=1}^{r} u_α(y)·v_α(z) on the grid has r ≥ ρ_k | **Proved** (§2). Elementary |
| SR-meas | ρ_k equals its symmetric maximum C(d+k−1, k) on every instance run: m = 2 (d ≤ 64), m = 3 with k = 1 (d ≤ 24), and m = 4 with k = 1, 2 (d ≤ 8). In particular ρ_2 = d(d+1)/2 at m = 4. Over the same split, rank S_R stays bounded: 3, 5 and 15 | **Measured**, 51/51 rows (`out/evalrank.json`). In general it is a conjecture (Conj. FR) |
| SR⇒ | Under Conj. FR, any Nullstellensatz/XL certificate, and any "split-separable" (MITM / ROABP-in-the-split-order) representation of the multiplier, costs ≥ C(d+⌊m/2⌋−1, ⌊m/2⌋) ≈ \|B\|^{m/2}/(m/2)! per target. That is above the required \|B\|^{m/2−1+ε} | Conditional on FR; restricted model only |
| PC-ABP | The multipliers of a PC refutation with L lines are computed by an algebraic branching program (ABP) with L nodes on m variables. So an F4/PC size bound of \|B\|^{m/2−1+ε} would give an explicit ABP lower bound of the form "size ≥ degree^{c}, c > 1" for a function on a grid in **fixed** m variables. No such lower bound is known by any technique. Kumar's quadratic ABP bound and Baur–Strassen need the number of variables to grow | Reduction **proved** (§3). It places the goal at a frontier of algebraic complexity; it is not an impossibility proof |
| IPS-fail | The Impagliazzo–Pudlák–Sgall size–degree trade-off gives nothing, in the native encoding and in every Boolean encoding tried | **Proved** (§4) |

## 2. The split-rank bound (SR)

**Proof.**
- On the grid, write q(a,b) = Σ_α a^α·w_α(b), with w_α(z) = Σ_β c_{αβ} z^β. Then the matrix [q(a,b)] is a sum of |{α}| rank-1 matrices.
- If q·S_R ≡ c mod J, then q(a,b) = c/S_R(a,b) at every grid point, since J vanishes there.
- Hence the number of α is at least rank[1/S_R] = ρ_k. The general Σ u_α v_α form follows the same way. ∎

**Why ρ_k can be large while rank S_R is small.** The matrix [1/S_R] is a Hadamard inverse of a matrix of rank at most (e+1)^{min(k,m−k)}. For m = 2 it is a sum of two Cauchy-like matrices in the roots of S_3(a,·). Full rank there would follow from a Cauchy-determinant argument with distinct roots, but that is not done.

**Symmetry ceiling.** S_R is symmetric, so rows a and σ(a) coincide. Hence ρ_k ≤ C(d+k−1, k), and the measurements hit this ceiling.

**What SR does not cover.** XL is already charged more by Theorem B (rank about d^m/m!). SR is new only for algorithms whose certificate is separable across a split. F4 does not write q at all (§3).

## 3. Why the bound does not reach F4: the ABP reduction

Unfold a PC refutation of L lines. Each line equals Σ q_i f(x_i) + q_ℓ S_R, and the q_ℓ satisfy q_new = x_j·q_old or q_new = Σ c·q_old.

So {q_ℓ} is computed by an ABP with L nodes over the variables x_1..x_m, and the final q satisfies q ≡ 1/S_R on the grid. An F4 run with R rows is a PC derivation with at most R·D_ff lines (round 7, §4).

**A lower bound on F4 rows would therefore need a lower bound on ABP size for some representative of 1/S_R on B^m with m fixed.** Each available technique fails here:
- **Degree.** It gives size ≥ degree ≥ d − e. Round 7's PC-len is exactly this, and it is linear.
- **Partial-derivative and evaluation-dimension methods.** These give the SR rank only for read-once or ordered ABPs. A general ABP re-reads variables at every layer, and in m variables with degree ≈ d the space of all polynomials of degree ≤ D_ff already has dimension only C(m+D_ff, m).
- **Counting and dimension.** The instance family has O(1) parameters (a, b, x(R)) with at most p values. So "most functions need large ABPs" does not apply to this one.

The same holds for monomial size, meaning the number of distinct monomials across the lines. Any refutation of degree D has monomial size ≤ C(m+D, m). Monomial size ≥ ρ_k would follow only if some line had to be separable with full rank. The final line is 1 (rank 1), S_R has bounded rank, and x_j-multiplication preserves rank, so nothing forces a high-rank line.

msolve does touch far more than this in practice: 19 896 columns at m = 4, d = 10, against ρ_2 = 55. That is an upper-side fact, not a bound on all runs.

## 4. Why the standard PC size tools fail

1. **IPS / Clegg–Edmonds–Impagliazzo trade-off.** For N Boolean variables and initial degree d_0, it reads S ≥ exp(Ω((D−d_0)²/N)).
   - **Native (U):** the variables are not Boolean. Every refutation of degree D has size ≤ C(m+D, m), which is polynomial, so no exponential trade-off can hold.
   - **Bit-encoding x_i = φ(bits) with log d bits per block:** S_R∘φ is dense in all N = m·log d bits, so d_0 = N, and then (D − d_0)² ≤ 0.
   - **Split encoding** (S_3 chain with intermediate abscissas of log p bits each): d_0 ≈ 3·log p, which is narrow. But the trade-off then needs a PC **degree** lower bound of order √N·ω(log) for Boolean-encoded elliptic summation constraints over a large field. No technique gives that: Razborov/Alekhnovich–Razborov expansion needs constant-arity constraints with pseudo-reductions that these dense F_p constraints lack.
   - Even with such a bound, a Boolean lower bound does not transfer to non-Boolean F4 on (U). Substituting φ blows size up by up to C(N, ≤D), which erases the bound.
2. **Galesi–Lauria / Lagarde–Nordström–Sokolov–Swernofsky:** the trade-off is tight in general. No stronger generic size-from-degree theorem exists.
3. **Hilbert-series / Macaulay-rank bounds.** These charge the full degree-D row space (model M1, Theorem B-FF). Round 7 showed that this is near-tautological, and that D_ff = d + O_m(1) caps what degree can contribute (K3).
4. **FSTW functional and multiple lower bounds for IPS.** These bound sparse, ROABP and multilinear-formula certificates. SR is exactly the ROABP-type instance here. They do not apply to general ABPs, and so not to PC or F4 (§3).

## 5. Exact assumptions

- **G4:** msolve 0.9 (`-g 2 -t 1`) is a PC derivation of its reported max degree (round 7, §2). The instances are the f4-model "uni" family at m = 4, 20-bit curve, seeds 7 and 8, with S_5 from `semaev_polys.pkl` (sha256 56cfabf6…).
- **SR:** f is squarefree and splits over F_p, and S_R has no zero on B^m.
- **SR⇒:** additionally Conj. FR (ρ_k = C(d+k−1, k) for k = ⌊m/2⌋), and a cost model that charges at least the number of separable terms of the certificate.

## 6. What remains open

1. Conjecture FR in general. The Cauchy-determinant route at m = 2 is the first step.
2. Any super-linear F4 or PC size lower bound for fixed m. By §3 this is at least as hard as a degree^{1+ε} ABP lower bound for an explicit function on a grid in m variables.
3. A PC degree lower bound for the split Boolean encoding, which would make IPS bite. It is open, and it still would not transfer to F4 on (U).

## Commands

- `F4_MEM_GB=5 python3 code/m4gap.py 10,12 7,8` (needs the f4-model `code/` directory and `semaev_polys.pkl`)
- `python3 code/evalrank.py`
