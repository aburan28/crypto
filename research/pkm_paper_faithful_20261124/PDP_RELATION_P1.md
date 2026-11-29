# A point-decomposition relation finder with measured `Θ(p¹)` cost

Date: 2026-11-28. Rows in `HARNESS_MIXED_BASE.md` and its panels.
All `[pcc:unverified]` until replay.

## The claim

The relation-finding step of the index calculus — decompose `R = aP + bQ` as
`P₁ + P₂` with both abscissae in the factor base `V = x(R′ + ⟨Q⟩)` — runs in
**Θ(p)** group operations, i.e. exponent **1.00**, with a measured constant.
It is the linear scan over `V`: for each `x₁ ∈ V`, `S₃(x₁, ·, x_R)` is a
quadratic in `x₂`, so its roots are two square roots and a table lookup.

`S` in the harness is group operations divided by `√r`, and `p ≈ r`, so the
quantity to read is `S/√r = cost/p`.

| field | `r` | `√r` | median `S` (seeds) | cost `= S·√r` | **cost / p** |
|:--|--:|--:|--:|--:|--:|
| 2^18 | 261 673 | 511.5 | 252.4 (10) | 129 100 | **0.493** |
| 2^20 | 1 046 999 | 1 023.2 | 417.8 (3) | 427 500 | **0.408** |
| 2^22 | 2 250 641 | 1 500.2 | 703.6 (4) | 1 055 500 | **0.469** |
| 2^24 | 12 035 659 | 3 469.2 | 1 568.3 (4) | 5 440 700 | **0.452** |
| 2^24 + known cols | 12 035 659 | 3 469.2 | 330.0 (4) | 1 145 000 | **0.095** |

Across a 46× range in `p`, `cost/p` is 0.45 ± 0.05 — constant to within the
seed spread, which is the signature of exponent 1. A least-squares fit of the four plain
points against `p` gives slope **0.986 ± 0.034** (1 s.e.).

The known-column construction (see `HARNESS_MIXED_BASE.md`) keeps the exponent
and cuts the constant to 0.095 — a 4.75× improvement at the same `p`, charged
and median-of-four.

## What this is not

* **Not faster than rho.** ρ costs `Θ(√p)`; the scan is `p^{1/2}` times worse.
  Exponent 1 is the *dense/scan baseline*, not a competitive attack.
* **Not the algebraic route.** F4 on the same systems measures `p^{1.2–1.9}`
  (`SUBEXP_STATUS.md`), i.e. worse than the scan, so the scan is the right way
  to reach p¹ and the algebra is not.
* **Not a subexponential claim.** `Θ(p)` is polynomial with the largest
  exponent measured here; it says nothing about `L(1/3)` or about P-192.

## Evidence

* `HARNESS_MIXED_BASE.md` — the panels, the known-column construction, the
  charged four-seed medians, and the note that the linear algebra (0.04 S)
  does not overtake the relation phase in this range.
* Raw rows: `results/harness_b2.json`, `results/harness_b11.json`,
  `results/harness_b11_f4.json`.
* Every run quoted is `verified: true` — planted scalar recovered and checked
  against `[k]G = Q`.
