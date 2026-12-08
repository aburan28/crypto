# Coverage of the genus-3 plane-quartic transfer: what is known, and where it stops

> **Scope correction, 2026-12-04** (`RED_TEAM.md`, `ERRATA.md` E3): coverage figures here refer to prime-order curves with `f` irreducible over `F_p` (about two thirds of prime-order curves; the (5,3) third has no rational `(2,2,2)` kernel); the 18.6% and 75.8% are different populations, so no "lift" is claimed; "a usable kernel exists" means the label function returns +1, whose correctness above `p = 47` rests on the label constant `kappa_p` (see `FOLLOWUPS.md` for the control run since); the twist-only share is 26.4% (no usable kernel) or 25.2% (both kernels twisted), not "about 26% both twisted". `[pcc:unverified]`

2026-12-02. Standing: every number is taken from the cited lab studies and is
`[pcc:unverified]`; nothing here is re-measured. Statements from memory of the
literature are marked **(memory)** and were not checked against the papers in
this session. No speed claim; no attack construction.

## 1. The question

For a prime-order subgroup of `J(C)(F_p)`, `C` hyperelliptic of genus 3, the
index-calculus exponents are rho 3/2, GTTD 4/3, and 1 on a plane quartic
(Diem, JTNB 2013; the 2006 Diem paper gives only `q^{4/3}` at genus 3; checked in `LITERATURE_CHECK.md`, `[pcc:unverified]`). Exponent 1 for `C` needs a transfer `J(C) → Jac(X)` onto a
plane quartic `X` over `F_p`. For which curves does one exist?

## 2. What the lab recorded

| Route | Coverage | Source |
|:--|:--|:--|
| Smith pair-type `(2,2,2)` kernel | about 18.6% of random genus-3 hyperelliptic curves, a heuristic expectation under Smith's Hypotheses 1-4 (Theorem 2), not a density for prime-order curves; Smith measured 18.58% on 10^6 curves at one 60-bit prime | `docs/notes/hyperelliptic-isogeny-hecdlp-20261126/THEORY.md` (literature figure, not re-measured) |
| Affine-type `(2,2,2)` kernel | each of the 2 rational kernels gives a quartic Jacobian over `F_p` in 803 of 1556 non-degenerate cases (0.516 [0.491, 0.541]); at least one of the two in 606 of 800 curves (0.758 [0.727, 0.786]); `p ≤ 47` | `research/g3_affine_twist_20261121/RESULTS.md` |
| Affine-type, codomain geometry | 0 of 135 kernels on one curve and 0 of 48 codomains had a vanishing even theta-null, so generically a quartic Jacobian over `C`; literature open at the time | `research/g3_transfer_gates_20261120/RESULTS.md` |
| Odd `ℓ = 3` rational Lagrangian with kernel field degree `k ≤ 4` | 0 of 660 for `p ≡ 2 (mod 3)` (a theorem there); about 6.5% (35 of 540) for `p ≡ 1 (mod 3)`; kill rule INCONCLUSIVE | `research/g3_transfer_gates_20261120/RESULTS.md`; the earlier L06 census was void on a gate, `research/g2plus_leads_20261116/L06_odd_ell_isogeny_census/ASSESSMENT_RERUN.md` |

## 2a. Update 2026-12-03: native re-measurement at 53 <= p <= 97

A frozen census of 1000 prime-order curves at ten primes (`REPORT_CHI18.md`, `[pcc:unverified]`) gives a Jacobian fraction
`r = 0.495 [0.473, 0.517]` and at least one usable affine kernel on 736/1000 = 0.736 [0.708, 0.762], which overlaps the
`p <= 47` figure of 0.758 [0.727, 0.786]. The agreement of the two kernels (0.507) matches independence (0.500).
The label uses `kappa_p = chi_p(-1)`, an extrapolation above `p = 47`; the at-least-one fraction is 0.740 under
`kappa = +1`. So the twist-only quarter (about 26%) does not shrink in this range.

## 3. The coverage argument

1. Every prime-order odd-model genus-3 Jacobian over `F_p` has exactly two
   `F_p`-rational affine-type Lagrangians (lab computation, `p ≤ 47`).
2. For each kernel, the codomain is a plane-quartic Jacobian over `F_p`, or the
   quadratic twist of one, decided by whether `χ_18` is a square in `F_p^*`
   (Lachaud–Ritzenthaler–Zykin over subfields of C; Ritzenthaler arXiv 0901.2920 Prop 2.3 over finite fields; `LITERATURE_CHECK.md`); measured 0.516 for the first case.
3. The two kernels behave independently in the data. If they were independent
   with probability `r = 0.516` each, the chance of at least one usable kernel
   would be `1 − (1 − r)^2 = 0.766`; the measured 0.758 agrees within its
   interval. This is an observation, not a proof of independence.
4. The two-point reduction (`THEORY.md` Prop 1, Lean-checked) shows a usable
   kernel needs the isogeny only at two classes. It does not say how to
   evaluate it; that step (P2) is open.

## 4. Why the remaining quarter is not repaired by these routes

- **Twist codomain.** If both kernels land in the twist class, the codomain is
  geometrically a plane-quartic Jacobian but has no plane model over `F_p`, so
  Diem's line sieve has no `F_p`-lines to enumerate.
- **Simplicity.** For prime-order `G`, `J(C)` is simple, so every isogeny
  codomain is again a simple abelian threefold. Splitting, cover and
  decomposition routes are closed on prime-order groups
  (`research/hec_breakthrough_search_20261120/REPORT.md`, the simplicity
  paragraph). The only way to a new exponent is a transfer to a quartic
  Jacobian, and these curves have none by the routes above.
- **Quadratic twist of `C`.** By the paragraph after Smith's Remark 4 (`LITERATURE_CHECK.md`), the success bits of a curve and its
  twist are complementary. That relates two different groups, `J(C)` and
  `J(C^tw)`, with different orders. It gives no transfer for the group at hand.
- **Odd `ℓ`.** For `p ≡ 2 (mod 3)` no rational `ℓ = 3` Lagrangian of the
  needed shape exists; for `p ≡ 1 (mod 3)` roughly 6.5% do, with the quartic
  question for the codomain unanswered.

## 5. What a general `O(q)` result would need

A route covering every prime-order genus-3 hyperelliptic Jacobian over `F_p`
would need one of: (a) a transfer to a quartic over `F_p` for the twist-only
quarter; (b) an index-calculus variant on `J(C)` with a lower exponent than `q^{4/3}`, without
a transfer (the lab measured that `k = 3` large primes fail at `g = 3, 4` on fill,
`docs/notes/hyperelliptic-ic-20261122/`); or (c) another model change. None
is known to me, and nothing in the lab's records shows one. Until one exists,
the honest summary is: exponent 1 for about three quarters of curves in the
tested range if P2 can be completed, exponent 4/3 for the rest.

## 6. Limits

All coverage numbers are for `p ≤ 47`; the asymptotic density of each class is
not established here. The independence of the two kernels is empirical.
Literature statements marked **(memory)** need checking against Smith (2008,
2009), Lachaud–Ritzenthaler–Zykin (2010) and Diem (2006) before anyone cites them.
