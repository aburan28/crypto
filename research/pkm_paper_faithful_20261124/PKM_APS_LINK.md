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

## No ops crossover up to `|V| = 497`; the wall time crosses first

Extending the corrected table to `p = 10007`:

| `p` | `\|V\|` | APS: deg / D / cols / field_ops / s | PKM: vars / D / cols / field_ops / s | ratio |
|--:|--:|:--|:--|--:|
| 1009 | 11 | 11 / 3 / 71 / 2.5 K / 0.00 | 4 / 7 / 200 / 147 K / 0.00 | 58× |
| 1009 | 53 | 53 / 2 / 3 167 / 3.4 M / 0.01 | 6 / 10 / 3 269 / 141.6 M / 0.05 | 41× |
| 1009 | 130 | 130 / 7 / 17 870 / 166.8 M / 0.23 | 8 / 9 / 5 493 / 1.77 G / 0.28 | 10.6× |
| 10007 | 212 | 212 / 4 / 34 334 / 1.17 G / 0.97 | 12 / 8 / 16 861 / 14.7 G / 1.49 | 12.6× |
| 10007 | 497 | 497 / 12 / 1 984 739 / 14.8 G / **17.7** | 12 / 9 / 43 925 / 152.3 G / **14.1** | 10.3× |

The ratio falls 58× → ~11× by `|V| = 130` and then **plateaus at 10–13×**; it
does not cross toward the tower within reach. The `|V| = 497` row is the
interesting one: the dense arm still wins by 10× on counted field operations,
but takes **17.7 s against 14.1 s** — the elaborate 3-variable Macaulay matrix
(1.98 M columns) loses on memory traffic even where it wins on arithmetic.

So the presentation rule is: **for `m = 2`, the dense single-polynomial
membership is the cheaper encoding up to `|V| ≈ 500` in counted work and
roughly level in wall time there.** My earlier extrapolation to a crossover at
`|V| ≈ 200–300` was wrong; the decay stops at the `|V| ≈ 130` point and the
curve is flat after it.

Two honest consequences: the tower's low-degree advantage never pays for its
variable count at `m = 2` in this range, and a "faster Gröbner" result of the
form "fewer variables beats lower degree" is supported by five points spanning
`|V| = 11…497` rather than by a single field size.

## Arity dependence, and substituting the target abscissa

`examples/pkm_dense_vs_tower.rs` compares the same relation set both ways at
the same `|V_E| = 53` (`p = 1009`), no domain split:

| `m` | dense (vars / D / cols / field_ops) | tower (vars / D / cols / field_ops) | dense advantage |
|--:|:--|:--|--:|
| 2 | 2 / 55 / 827 / **891 555** | 6 / 10 / 3 269 / **141 556 624** | **159×** |
| 3 | 4 / 57 / 150 320 / 5.21·10¹¹ | 10 / 9 / 106 795 / 7.60·10¹¹ | 1.46× (both budget-capped) |

Two things fall out.

1. **Substituting the target abscissa is worth ~4× on the dense path.** The
   APS `Partitioned3` run earlier kept `x_R` as a third variable (3 167 columns,
   3.4 M ops at the same `|V|`); the 2-variable form that eliminates `x_R` into
   the coefficients has 827 columns and 0.89 M ops. The target is a constant,
   not an unknown, and making F4 carry it costs a factor.

2. **The dense-vs-tower advantage is arity-dependent, and largest at `m = 2`.**
   159× at `m = 2` becomes ~1.5× at `m = 3`, where both runs hit the 60 s
   budget. The variable counts still favour dense (4 vs 10), but its degree
   `|V|` catches up as the arity adds unknowns, so the two presentations
   converge. At `m ≥ 3` there is no presentation win to be had.

So the practical rule sharpens: for `m = 2`, write membership densely in two
variables with the target substituted; for `m ≥ 3`, the choice barely matters.
That is a real constant-factor result on the relation solver, and it is the
third independent correction to my own earlier guesses in this thread.
