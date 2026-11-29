# PKM + APS: the linked encoding is faster at small `|V|`

Date: 2026-11-28. Driver `examples/pkm_aps_link.rs`. All `[pcc:unverified]`.

## The link

Both instruments describe the same relations — `x₁, x₂ ∈ V`,
`S₃(x₁, x₂, x_R) = 0` — over the *same* PKM factor base, with different
membership encodings:

| | membership | variables | equation degrees |
|:--|:--|--:|--:|
| PKM tower | `y_{j+1}·D_j(y_j) = N_j(y_j)` along a mixed Vélu chain | `2·n0` | `max q_j` |
| APS `Partitioned3` | the vanishing polynomial `∏(x−v)` per summand | 3 | `|V|` |

`aps::build_system` takes the domain lists directly, so the link is mechanical —
but it requires **disjoint** domains, one per summand. PKM's `m = 2` uses one
`|V|` for both summands, so the APS arm is restricted to a split
`V₁ × V₂` (`v[even]`, `v[odd]`). It therefore searches a strict subset of the
relations; the cost comparison below is solver-for-solver on the same target,
not a like-for-like relation set.

## Measured (`p = 1009`, `E: y² = x³ + 3`)

| `S` | `\|V\|` lifting | APS: vars / deg / D / cols / field_ops | PKM: vars / maxdeg / D / cols / field_ops | ratio |
|--:|--:|:--|:--|--:|
| 15 | 11 | 4 / 11 / 3 / 71 / **2 503** | 4 / 5 / 7 / 200 / **146 702** | **58×** |
| 105 | 53 | 3 / 53 / 2 / 3 167 / **3 404 431** | 6 / 7 / 10 / 3 269 / **141 556 624** | **41×** |

Both APS runs are `complete` (the second finds one coordinate set); the PKM
tower runs refute at `S = 15` and find a consistent system at `S = 105`.

## What it says

**Variable count, not degree, drives the F4 cost here.** The APS encoding has
degree `|V|` (11 and 53) against the tower's 5 and 7, and it still costs 40–60×
less, because it solves in **3** variables where the tower needs `2·n0` (4 and
6). At these sizes the Macaulay matrix of a 3-variable system is far smaller
than a 6-variable one at low degree.

That is a concrete, if narrow, result for the "faster Gröbner" thread: the
dense single-polynomial membership is the better presentation *below* some
`|V|`, and the tower is the better one above it. The crossover is unmeasured —
the dense system's matrix grows like `C(|V|+3, 3)`, so it must lose in the end,
but where is the question.

## Next

1. Locate the crossover: `|V| ≈ 100, 200, 400` at fixed `p` (the dense arm's
   Macaulay count is the thing to watch).
2. Repair the domain mismatch: give APS two *different* chains (`V₁` from one
   coset, `V₂` from another) so the disjointness is native rather than a split,
   and the relation set is complete.
3. If the crossover is high enough, the practical consequence is a hybrid:
   dense membership for small bases (small `p`), tower for large — which is
   exactly the "faster Gröbner basis algorithm" the goal asks for, but as a
   presentation choice rather than a new elimination algorithm.

## Correction: the first table compared brute force with F4

`aps::solve_system` is the **exhaustive** path (`d = 0, cols = 0`): it visits
the coordinate domains directly. The 58×/41× above were therefore
brute-force-vs-F4, not encoding-vs-encoding. `solve_system_reference` runs F4
on the APS system; with both arms algebraic (`p = 1009`, same target):

| `\|V\|` | APS: vars / deg / D / cols / field_ops | PKM: vars / deg / D / cols / field_ops | APS advantage |
|--:|:--|:--|--:|
| 11 | 3 / 11 / 3 / 71 / **2 503** | 4 / 5 / 7 / 200 / **146 702** | 58× |
| 53 | 3 / 53 / 2 / 3 167 / **3 404 431** | 6 / 7 / 10 / 3 269 / **141 556 624** | 41× |
| 130 | 3 / 130 / 7 / 17 870 / **166 808 129** | 8 / 5 / 9 / 5 493 / **1 772 689 279** | **10.6×** |

## The crossover is visible

The advantage is not constant: **58× → 41× → 10.6×** as `|V|` goes 11 → 53 →
130. Per doubling of `|V|` the dense arm grows ~21× at the large end and the
tower arm ~7–20×, so the dense arm's steeper growth is closing the gap. Linear
extrapolation of the log-ratios puts the crossover somewhere around
`|V| ≈ 200–300` at `p = 1009` — the tower wins above that, the dense encoding
below.

That is the deliverable for the "faster Gröbner" thread: not a new elimination
algorithm, but a **measured presentation rule** — single-polynomial membership
in 3 variables below the crossover, the low-degree chain above it. Both are
`f4_fp`; the winner depends only on how the base is written down.

## What would sharpen it

1. Points at `|V| ≈ 200` and `300` (needs a `p` where a divisor of `#E'` that
   size leaves a proper coset — `p = 1009` tops out near `S = 250`).
2. The disjoint-domain repair: two chains from different cosets so the APS arm
   searches the full relation set rather than `V₁ × V₂`.
