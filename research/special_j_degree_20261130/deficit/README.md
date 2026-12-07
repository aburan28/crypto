# Deficit-profile first-fall degree: first pass (2026-12-01)

**Instrument.** `examples/special_j_fall_degree.rs` (this commit), implementing the protocol's
deficit profile: for the generators `G` of the decomposition system and a reduced degree-bounded
basis of the ideal, `δ_d = dim(I ∩ F_{≤d}) − dim(⟨t·f : f ∈ G, deg(tf) ≤ d⟩)` by Gaussian ranks
over `F_p`; `ℓ_fd` is the largest `d` with `δ_d > 0`. Systems and curves are the same as the
2026-12-01 first pass (target-specialised `S_{m+1}` plus `Π_{j<B}(x_i − j)`, matched group
order by naive `#E`).

## Results `[NATIVE-RUN]`

p = 1009, m = 2, B = 6 (D = 8 for all arms):

| arm | z = 1 | z = 2 | z = 3 |
|:--|--:|--:|--:|
| j = 0 | 13 | **12** (SAT, sol = 2) | 13 |
| generic (N = 951) | 13 | 13 | 13 |
| j = 1728 | **12** (SAT, sol = 2) | 13 | 13 |
| generic (N = 1043) | 13 | 13 | 13 |

p = 1009, m = 2, B = 8 (D = 10): same pattern, ℓ_fd = 17 except the two SAT cells (16).
p = 10,007, m = 2, B = 6: same pattern (13, with the j = 1728 SAT cell at 12).
p = 1009, m = 3, B = 6 (D = 14): ℓ_fd = 18 for all four arms, peak deficit 192 in every arm.
p = 1009, m = 3, B = 8, z = 1 (D = 16): ℓ_fd = 20 for all four arms, peak deficit 420 in every arm.

## Finding

At matched group order the **first-fall degree does not depend on the j-class**: every difference
on the grid is the one-degree drop on a satisfiable target (a property of the target, not the
curve), and the peak deficits are identical between arms at equal `(m, B)`. The j = 0 and
j = 1728 curves' smaller `S₃`/`S₄` supports change neither `ℓ_fd` nor its profile at these
sizes. This is the protocol's null outcome on the cells run; the lead's remaining premise is
therefore not supported by either instrument (degree or counted F4 cost).

## Matched-generic panel (2026-12-02)

The 2026-12-02 panel uses **three** matched generic curves per special curve (the protocol's
requirement) at p = 1009 and 10,007, m = 2, B = 6 and 8, z = 1, 2, 3 — 96 cells:

| cell | j = 0 | j = 1728 | generic0 | generic1 | generic2 |
|:--|:--|:--|:--|:--|:--|
| B = 6, both primes | 13, **12** (z = 2, SAT), 13 | **12** (z = 1, SAT), 13, 13 | 13, 13, 13 | 13, 13, 13 | 13, 13, 13 |
| B = 8, both primes | 17, **16** (z = 2, SAT), 17 | **16** (z = 1, SAT), 17, 17 | 17, 17, 17 | 17, 17, 17 | 17, 17, 17 |

Every generic arm has the same ℓ_fd at every target; the special arms differ only on the
satisfiable cell (−1). The j-class effect is null on the matched-generic panel, not only on the
single-curve first pass. The m = 3 cells remain the single-curve panel from the first pass.

## Matched-generic panel, m = 3 (2026-12-02)

Same panel at m = 3, p = 1009, z = 1, three generics per special curve:

| cell | j = 0 | j = 1728 | generic0 | generic1 | generic2 |
|:--|:--|:--|:--|:--|:--|
| B = 6 | 18 | 18 | 18 | 18 | 18 |
| B = 8 | 20 | 20 | 20 | 20 | 20 |

Peak deficits are 413–420 across the eight B = 8 arms. The m = 3 panel is null as well: the
first-fall degree does not depend on the j-class at matched order.

## Scope

One curve per class per prime for the m = 2 cells, one target for the m = 3, B = 8 cell; two
primes only for m = 2, B = 6. The basis is degree-bounded (`max_degree = B + 12`); every reported
ℓ_fd is strictly below that bound and no F4 run timed out, so the values are not truncation
artefacts. The full protocol (three primes, ~3.5× more curves, planted targets per curve) is not
run.

## Files

`m2_b6_p1009_allz.json`, `m2_b8_p1009.json`, `m2_b6_p10007.json`, `m3_b6_p1009_z1.json`,
`m3_b8_p1009_z1.json` — per-cell records including the full `δ_d` profile.
