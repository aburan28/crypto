# Lemma 3H height-ratio condition: proof attempt (2026-12-01)   [pcc:unverified]

**Verdict: still open.** Not proved, not refuted. Every claim below is [pcc:unverified] (paper argument, no Lean, no adversarial check).

## 0. Exact statement under test
Lemma 3H (../followup_20261115/README.md §1.1) is a deterministic lattice lemma and its proof checks out (steps 4-7: |c_i| = [L:L_{-i}] = covol(L_{-i})/covol(L) <= H^{k/2}/(λ/γ_k)^{k/2}). The open item is the *condition*: with ρ = H/λ₁(L) (λ needed only on the circuit lattice, 20261118 §1.1), the exclusion at 256 bits needs ρ <= ρ0(r) = 32.6, 10.8, 4.94 for r = 7, 8, 9.

## 1. Results (paper)
**R1. Exact reduction (sharper than "every trial has ρ <= ρ0").** For any fixed cutoff vector C = (C_k):
Pr[dep] <= N(r,C)/q + Pr[dep and no Q-relation n with support size k+1 and max|n_i| <= C_k].
Proof: the first event is a union over fixed n with n ≢ 0 mod q of {Σ n_i P_i = O in E(F_p)}, each of probability exactly 1/q under uniform independent masks, whatever ρ is; ρ (mask-dependent) never enters. So the condition needed is only the *coefficient condition* on dependent outcomes, and ρ <= ρ0 is merely one sufficient certificate for it (via Lemma 3H). Non-dependent outcomes with large ρ cost nothing.

**R2. Obstruction: no λ-free proof exists from the abstract data.** For a 2-circuit (k = 1), a·v_i = b·v_j with gcd 1 forces v_i = b·u, v_j = a·u for a generator u of L, so max(|a|,|b|) = sqrt(ρ_L) exactly. Hence any bound on relation coefficients for these constructions is equivalent (at k = 1) to a lower bound ĥ(u) >= H/C_1² for non-torsion u with P'_i ∈ Zu+tors: a Lang-type statement on the constructed curves. Counting/geometry-of-numbers arguments that use only (heights <= H, lattice Λ) cannot supply it; Hadamard+Hermite is tight up to γ_k^{k/2}. Iterating R1 with a larger cutoff ρ1 just trades back to the explicit-constant route (ρ1 = Petsche gives the 7,669 / 10,803-bit thresholds of 20261115). Explicit Lang constants (Silverman 1990, Hindry–Silverman, David, Petsche) remain 1e11–1e14 short (20261118 §1.2); none was re-read this round.

**R3. r = 9 raw-basis ρ sits near threshold by construction, not by dependence alone.** Tangent construction: w_1 = 3v_1, w_i = v_i + 2v_1, so H ≈ 9h while w_i − w_j = v_i − v_j gives λ <= 2h: ρ ≈ 4.5 structurally. This does not refute the exclusion: by R1 only coefficients matter, and the fixed unimodular T3 basis (20261118 §2.4) is legitimate.

**Pass-1 estimator re-run: not done, deliberately.** DEVIATIONS.txt item 3 shows pass 1 (5 doublings, unconverged) *understates* ρ (3.29-3.33 vs 3.87-3.95 converged). More pass-1 trials cannot decide anything.

## 2. Computation (frozen PRESET.txt first, sha in PRESET.sha256)
`python3 code/check_box.py <r7/lift-height/out/depD> out/box_check.json`: all 48 exact Q-relations in arm D (6-8 bits); 32 with r >= 7. **COEFF-INSIDE**: every one has max|n_i| <= 2, inside C_k(ρ0(r)) (smallest cutoff 5, at r = 9, k = 2). This includes all 7 r = 9 dependent trials, 4 of which have ρ_L > 4.94. So the ρ certificate fails on those outcomes but the coefficient condition of R1 holds. Toy-scale (6-8 bit) evidence only.

## 3. Gaps
1. The coefficient condition at 256 bits is unproved; by R2 it needs a construction-specific lower bound on ĥ over ⟨P'_1..P'_r⟩ relative to H (Lang-type). This is the single missing input.
2. Evidence is from 6-8 bits; 2-circuit coefficients are exactly sqrt(ρ_L), so large-ρ dependent outcomes at 256 bits would still escape the box.
3. Hermite constants and Blichfeldt bound recalled, not re-read; no Lean.
