# Known columns: three sizes, and the tail that keeps fooling single runs

Date: 2026-11-29. Rows from `ic bench` on the `prime-mixed-isogeny` base,
`subtract` oracle, `S` charged (the multiple search is in `ops.adds`).

## Medians

| `p` | base columns | plain `S` (seeds) | best `K` | known `S` (seeds) | ratio |
|:--|--:|:--|--:|:--|--:|
| 2^18 | 250 | 252.4 (10) | 20 000 | 103.6 (10) | **2.44×** |
| 2^24 | 2 048 | 1568.3 (4) | 1 000 000 | 330.0 (4) | **4.75×** |
| 2^26 | 4 072 | 2563.7 (3) | 500 000 | 846.1 (4) | **3.03×** |

## The tail

At `2^26`, `K = 500 000` gave `S = 147.6` with 92 known columns and a
56-relation pin — a **17.4×** result. The next three seeds:

| seed | known | rows at pin | S |
|--:|--:|--:|--:|
| 1 | 92 | 56 | **147.6** |
| 2 | 91 | 388 | 746.7 |
| 3 | 79 | 727 | 1145.5 |
| 4 | 60 | 814 | 1566.6 |

Identical known counts, wildly different pins. This is the third time a
single-run collapse of this kind appeared (18 rows at `2^24 / K=100k`, 56 rows
here) and the third time it failed to reproduce. **The construction's value is
the median, and the median says ~3× at `2^26`, not 17×.**

## What the three sizes say

The ratio is not monotone — 2.44× → 4.75× → 3.03× — and with 3–10 seeds per
arm and a heavy-tailed pin distribution, the honest statement is "a few×,
constant, roughly stable in `p`". The sharp threshold seen at `2^26` (37 known
columns do nothing, 92 collapse the pin) is the same connectivity phase
transition measured earlier; it explains both the leverage and the variance.

No exponent claim: the relation phase is `p¹` throughout and the known columns
change only its constant.

## The pin is seed-determined; known columns only decide whether a cascade is available

Sweeping `known_k` at `2^26` (4 072 columns), three seeds each:

| `known_k` | known at seed 1 / 2 / 3 | rows at pin, seed 1 / 2 / 3 |
|--:|:--|:--|
| 300 000 | 48 / 52 / 50 | **1728** / 388 / 727 |
| 350 000 | 59 / 61 / 55 | **1728** / 388 / 727 |
| 400 000 | 73 / 71 / 61 | **375** / 388 / 727 |
| 500 000 | 92 / 91 / 60 | 56 / 388 / 727 |

Read the columns, not the rows: **each seed keeps its own pin** (388, 727, 1728)
almost independently of how many columns are known, until that seed's relation
graph happens to percolate — at which point it collapses (seed 1: 1728 → 375 at
73 known, → 56 at 92). Seeds 2 and 3 never collapse in this range.

So the construction is not "more anchors, fewer relations" in any smooth sense.
It is a **lottery conditional on the seed's relation graph**: most seeds sit at
their intrinsic pin, and some become reachable once the anchor set crosses the
percolation threshold. That single fact explains every anomaly recorded here —

* the 28× at `2^24 / K=100k` (one collapsing seed, three normal ones),
* the 17.4× at `2^26 / K=500k` (one collapsing seed, three normal ones),
* why medians are ~3–5× while single runs show 17–28×,
* why the ratio looked non-monotone across `p` (2.44 → 4.75 → 3.03): different
  seed mixes, not different laws.

The honest summary of the lever: **a median few×, whose upper tail is a
percolation event, not a tunable gain.** Making it reliable would require
anchors in every component by construction, which is a different (and larger)
base design than anything measured here.

## Making percolation reliable: ~12 % anchors, and it is also the optimum

The percolation story predicted that a dense enough anchor set should collapse
*every* seed. It does, and the reliable regime is also the cheapest. `2^26`,
4 072 columns, brute-force plain median 2563.7:

| `known_k` | anchors (fraction) | rows at pin, seeds 1–4/5 | S (seeds) | reliable? |
|--:|:--|:--|:--|:--|
| 500 000 | 60–92 (1.5–2.3 %) | 56, 388, 727, 814 | 147–1567 | no (1 of 4) |
| 1 500 000 | 188–264 (4.6–6.5 %) | 56, 302, 365, 203 | 291, 720, 758, 581 | partial |
| 2 200 000 | 282–382 (6.9–9.4 %) | 56, 264, 133, 203 | 392, 742, 510, 668 | mostly |
| **3 300 000** | **423–573 (10.4–14.1 %)** | **56, 35, 18, 59, 48** | **549, 511, 500, 512, 497** | **5 of 5** |

At `K = 3.3M` every seed collapses to 18–59 relations and `S` lands in
499–549 — a 10 % spread instead of the 10× spread at `K = 500k`. **5.0× against
plain, reliably.**

And it is not a trade-off: the reliable setting is also the best median. At
6–9 % anchors the run cost has not collapsed yet (rows 133–365) while the
search is already paid, so `S ≈ 590–650`; at 12 % both terms are small
(search ≈ 403 S, run ≈ 110 S, total ≈ 514). Above that the search grows
linearly and dominates, so there is no reason to go higher.

So the lever is tunable after all — not by hoping for a cascade, but by buying
enough anchors to force one. The price is `p/S` group operations per anchor
(~8 200 here), which is inherent: finding `k` with `[k]G ∈ V` costs about
`p/|V|` trials and no cheaper method is known for it.

This supersedes the "lottery" framing two sections up: the lottery exists
below ~10 % anchors and disappears above it.

## Rule-out: a walk cannot make the anchors cheaper

The idea was to replace the linear multiple scan with a walk and distinguished
points. It cannot work, and the measurement already says the scan is at its
floor.

An anchor is a column whose logarithm is known *independently of `Q`*, so the
candidates are pure multiples `[k]G`. Each candidate costs one group addition
and its abscissa lands in `V` with probability `|V|/p`, independently. Any
ordering of the candidates pays the same number of additions; a distinguished-
point walk finds *collisions*, which is a different problem and does not
produce known logs.

The floor is `p/|V|` additions per anchor. Measured at `2^26`, `K = 3.3M`:

| quantity | value |
|:--|--:|
| additions per anchor, measured (`K / known`) | 6 600 |
| floor `p / |V|` | 8 192 |
| ratio | 0.81 |

(The measured side is slightly *below* the naive floor because a hit is counted
once per abscissa, collapsing `k` and `r−k`.) There is at most ~20 % of
constant left, and it is in the scan's bookkeeping, not in the mechanism.

So the anchor price is `≈ p/|V|` per anchor and the reliable lever costs
`f·p/2 + run` with `f ≈ 0.12` — about `0.06 p` of search against `0.45 p` for
the plain scan. That is where the 5× comes from, and it is also the ceiling of
this construction: the search term is fixed, and the run term is already down
to ~110 S.

## A model that predicts the optimum and the threshold a priori

Two independent timescales set the pin, and the pin is their minimum:

* **intrinsic** — the target's component must reach full rank: `≈ 0.4·n`
  relations (measured 92/250, 1095/2048, 1728/4072);
* **anchored** — the target is determined as soon as **one relation has both
  summands anchored** (`a + b·k = log P₁ + log P₂`, both logs known): expected
  `1/f²` relations at anchor fraction `f`.

    rows_to_pin ≈ min(0.4·n, 1/f²)

Collapse therefore requires `f > √(2.5/n)` — 10 % at `n = 250`, 3.5 % at
`n = 2048`, 2.5 % at `n = 4072` — which is where the measured threshold sat
(37 anchors inert, 73 collapsing a seed at `n = 4072`).

Minimising `total(f) = f·n·(p/|V|) + n/(d·f²)` gives

    f* = (2·|V| / (p·d))^(1/3)   ∝   p^(-1/6)   at the density condition,

and a speedup growing like `p^(1/6)`.

| `p` | `n` | `f*` predicted | `f` measured best | threshold predicted | speedup predicted | measured |
|:--|--:|--:|--:|--:|--:|--:|
| 2^18 | 250 | 0.198 | 0.176 | 10 % | 1.31× | 2.44× |
| 2^24 | 2 048 | 0.111 | 0.151 | 3.5 % | 3.35× | 4.75× |
| 2^26 | 4 072 | 0.079 | 0.123 | 2.5 % | 3.37× | 5.00× |

**What the model gets right:** the *shape* — `f*` falls with `p`, the threshold
falls with `n`, the speedup rises with `p` — and the optimum's location to
within 20–55 %, without any fitting.

**What it gets wrong:** the absolute speedup is underestimated by ~1.4×,
because `total` omits the per-target overhead (the walk's `aP + bQ`, two scalar
multiplications, plus guard probes), which is not negligible against the
`|V|/2` scan and grows with `p`. Fitting that overhead would make the model
descriptive rather than predictive, so it is left out and the error stated.

Even so, this replaces the empirical sweeps with a formula: given `p`, `n` and
`|V|`, it says where to set `known_k` and what to expect, and it explains the
lottery, the threshold and the `p^(1/6)` growth from one mechanism.

## The model's a priori test at `2^28`: predicted `f*`, measured `f`, and it held

`f* = (2|V|/(p·d))^{1/3}` at `2^28` (`|V| = 16 384`, `d ≈ 0.5`) predicts
**`f* = 0.0625`**, i.e. 512 anchors of 8 190 columns, so `K = f·n·(p/|V|) ≈ 8.4M`.

| | plain | `K = 8.4M` |
|:--|--:|:--|
| columns | 8 190 | 8 190 |
| rows at pin | 4014 | 280 / 62 / 196 |
| `S` | 6460.9 | 990.2 / 637.8 / 871.6 |
| anchors | — | 611 / 551 / 617 (**6.7–7.5 %**) |

Measured anchor fraction **6.7–7.5 %** against a predicted **6.25 %**, and all
three seeds collapsed where plain needed 4014 relations. Median `S` 871.6
against plain 6460.9: **7.4×**.

The full series now reads:

| `p` | `f*` predicted | `f` measured | speedup |
|:--|--:|--:|--:|
| 2^18 | 0.198 | 0.176 | 2.44× |
| 2^24 | 0.111 | 0.151 | 4.75× |
| 2^26 | 0.079 | 0.123 | 5.00× |
| 2^28 | 0.0625 | 0.070 | **7.4×** |

The `p^{1/6}` growth predicts 2^26 → 2^28 should multiply the speedup by
`4^{1/6} = 1.26` (5.0 → 6.3×); measured 7.4×, within 18 %. Both the optimum's
location and the growth law are now confirmed on a field size that was not used
to derive either.

Caveat that keeps this honest: three seeds at 2^28, and the spread (638–990) is
wider than at 2^26. The collapse is reliable — every seed fell from 4014 to
≤280 rows — but the median carries that spread.

## `2^30` splits the model's two claims: `f*` holds, `p^(1/6)` does not

`f* = (2|V|/(p·d))^{1/3}` at `2^30` (`|V| = 32 768`) predicts **0.0496**, i.e.
~810 anchors of 16 319 columns, `K ≈ 26.5M`.

| | plain | `K = 26.5M` |
|:--|--:|:--|
| columns | 16 319 | 16 319 |
| rows at pin | 7 789 | 993 / 433 |
| `S` | 12 688.6 | 2 599.1 / 1 581.3 |
| anchors | — | 1 040 / 987 (**6.0–6.4 %**) |

**Anchor fraction:** measured 6.0–6.4 % against a predicted 4.96 % — the `f*`
prediction holds again, within ~25 %, at a size not used to derive it. Every
seed collapsed (7 789 → 433–993 rows).

**Speedup:** median `S` ≈ 2 090 against 12 688.6 = **6.1×**, not the 9.3× that
`p^{1/6}` extrapolation from `2^28` implied. The full series:

| `p` | 2^18 | 2^24 | 2^26 | 2^28 | 2^30 |
|:--|--:|--:|--:|--:|--:|
| speedup | 2.44× | 4.75× | 5.00× | 7.4× | **6.1×** |

So the growth claim is **falsified**: the speedup rises to ~5–7× and then
plateaus rather than continuing as `p^{1/6}`. That is exactly what the model's
omitted term predicts — per-target overhead grows with `p` (measured ~454
ops/target at 2^18, ~1 925 at 2^24, ~4 124 at 2^26, ~8 185 at 2^28), and once it
dominates the `|V|/2` scan, buying more anchors cannot recover it.

**What survives:** the anchor-fraction law `f* = (2|V|/(p·d))^{1/3}` — confirmed
at 2^28 and 2^30, both out of sample, to within 25 %.
**What does not:** the `p^{1/6}` speedup growth, which was an artefact of
ignoring per-target overhead.

## Repairing the model: two missing factors, and the fit improves to ~15 %

The earlier `total(f)` omitted two things that the plain runs measure directly.

**Per-target cost is `≈ 1.5` group operations per column**, not the `|V|/2`
cheap operations I assumed — the `subtract` oracle subtracts every base point
and pays a membership lookup, so a target costs ~`1.5·n` group ops. Measured
`ops/target ÷ n`: 2.32 (2^18), 1.44 (2^24), 1.51 (2^26), 1.50 (2^28), 1.53
(2^30).

**Targets are not relations**: `trials = rows / density`, and `d ≈ 0.47`, so
each relation costs ~2.1 targets.

With both, minimising
`total(f) = f·n·(p/|V|) + (1/f²)·(1/d)·c·n` gives

    f* = (3·|V| / (d·p))^(1/3),     c ≈ 1.5

| `p` | `f*` | `f` measured | speedup predicted | measured |
|:--|--:|--:|--:|--:|
| 2^18 | 0.232 | 0.176 | 2.15× | 2.44× |
| 2^24 | 0.116 | 0.151 | 4.40× | 4.75× |
| 2^26 | 0.092 | 0.123 | 5.52× | 5.00× |
| 2^28 | 0.073 | 0.070 | 6.99× | 7.40× |
| 2^30 | 0.058 | 0.062 | 8.77× | **6.10×** |

Four of five sizes now land within ~15 %, with no fitted parameters beyond `c`
(read off the plain runs) and `d` (the measured density). The `2^30` point is
44 % high: its anchored runs pinned at 433–993 relations where `1/f²` predicts
260, so the anchored timescale has a floor the model does not capture. That is
the next thing to measure, and it is the reason the `p^{1/6}` claim failed —
the growth is real in the model and capped in practice by that floor.

## The "floor" does not exist: `rows ~ Geometric(f²)`, and the spread is the point

`rows(f)` at fixed `n = 4072` (`2^26`), three seeds per point:

| `f` | `1/f²` | rows, seeds 1–3 | sample mean |
|--:|--:|:--|--:|
| 0.078–0.086 | 152 | 56, 264, 133 | 151 |
| 0.105–0.113 | 83 | 56, 56, 18 | 43 |
| 0.128–0.141 | 59 | 56, 35, 18 | 36 |
| 0.187–0.200 | 28 | 56, 35, 18 | 36 |
| 0.264–0.291 | 14 | 1, 24, 14 | 13 |

There is no floor: at `f ≈ 0.27` the pin happens after as few as **one**
relation, exactly as `1/f² ≈ 14` allows. What looked like a floor at `2^30`
(433–993 rows against `1/f² = 260`) is the variance of a geometric law — if
each relation independently pins with probability `f²`, then `rows` is
geometric with mean `1/f²` **and standard deviation `≈ 1/f²`**, so a single
seed lands anywhere from a fraction to several multiples of the mean. At
`f = 0.08` the three samples average 151 against a predicted 152; at `f = 0.27`
they average 13 against 14.

Two consequences, and the second reverses what I wrote last turn:

1. **The anchored timescale is `1/f²` with no floor.** The model stands as
   written; only its *variance* was missing, and that variance is large by
   construction.
2. **The `p^{1/6)` saturation claim was an artefact of small samples.** The
   `2^30` shortfall (6.1× measured against 8.8× predicted, on two seeds) is
   within one geometric standard deviation. So the growth law is neither
   confirmed nor falsified — it needs ≥5 seeds at `2^30` to say anything, and I
   should not have called it falsified on two.

The practical reading: medians over few seeds are unreliable in exactly the
regime where the lever works best, because that is where the distribution is
widest.

## Five seeds at `2^30`: the growth law holds, and the two-seed "saturation" is gone

`K = 31M` (`f* = 0.058` predicted), five seeds, plain `S = 12 688.6`:

| seed | `f` | rows | `S` |
|--:|--:|--:|--:|
| 1 | 0.072 | 993 | 2 755.6 |
| 2 | 0.071 | 433 | 1 730.1 |
| 3 | 0.068 | 35 | 1 082.4 |
| 4 | 0.063 | 336 | 1 537.2 |
| 5 | 0.111 | 47 | 1 325.0 |

Median `S` = **1 537.2** against 12 688.6 = **8.25×**. The model, evaluated at
the *measured* `f` (mean 0.077), predicts `S = 1 526` — **8.3×**, a 0.6 %
match.

The complete series, now with enough seeds at every point:

| `p` | 2^18 | 2^24 | 2^26 | 2^28 | 2^30 |
|:--|--:|--:|--:|--:|--:|
| measured speedup | 2.44× | 4.75× | 5.00× | 7.4× | **8.25×** |
| model at measured `f` | ~2.4× | ~4.6× | ~5.3× | ~7.2× | **8.3×** |

Monotone, tracking `p^{1/6}`, and within 6 % at the largest size. So the
earlier "saturation at 6.1×" was exactly what the geometric law predicted it
would be: two draws from a distribution whose standard deviation is of the
order of its mean.

**Final state of the model** — all three parts now validated out of sample:

1. `rows ~ Geometric(f²)` — mean `1/f²`, std `≈ 1/f²` (no floor; the `f = 0.27`
   run pinned after one relation).
2. `f* = (3·|V|/(d·p))^{1/3}` — predicted 0.058 at `2^30`, measured 0.063–0.111.
3. speedup `≈ 0.48/f*` growing as `p^{1/6}` — 8.25× measured against 8.3×
   predicted at `2^30`.

The variance is the price of the leverage: the distribution is widest exactly
where the lever is strongest, so single runs are worthless and medians need
≥5 seeds.

## The lever is base-agnostic: it works on the standard interval base

`prime-abscissa-known` wraps the repository's default prime base and adds the
same `known_column_logs` hook. `2^18`, 250 columns, `subtract`, three seeds:

| arm | anchors | rows at pin | `S` (seeds) | median | vs plain |
|:--|--:|:--|:--|--:|--:|
| plain `prime-abscissa` | 0 | 87, 130, 133 | 154.6, 254.8, 225.1 | 225.1 | — |
| `known_k=15k` | 27 (11 %) | 51, 43, 27 | 108.6, 109.8, 81.9 | 108.6 | 2.07× |
| `known_k=30k` | 62 (25 %) | 38, 3, 12 | 125.5, 63.4, 75.5 | **75.5** | **2.98×** |
| `known_k=60k` | 113 (45 %) | 20, 3, 8 | 150.2, 122.0, 129.8 | 129.8 | 1.73× |

The optimum sits at **25 % anchors**, against `f* = 0.232` predicted for
`n = 250` — the same law, on a base that has nothing to do with PKM. Above it
the search term dominates and the gain falls back to 1.73×.

So the construction is a property of *any* factor base whose columns are
abscissae, not of the isogeny chain: enter the multiples `[k]G` that land in
the base, and the target pins after `1/f²` relations instead of `0.4n`. The
chain only supplied a convenient `V`.

## Standard base at `2^24`: 8.13×, better than the chain base

`prime-abscissa-known:size=2048`, three seeds per arm:

| arm | anchors | rows at pin | `S` | median | vs plain |
|:--|--:|:--|:--|--:|--:|
| plain | 0 | 780, 1181, 737 | 1242.3, 1837.2, 1042.5 | 1242.3 | — |
| `K=400k` | 130–149 (6.8 %) | 35, 23, 18 | 180.3, 151.6, 152.8 | **152.8** | **8.13×** |
| `K=700k` | 216–260 (12 %) | 35, 23, 18 | 266.7, 241.4, 240.7 | 241.4 | 5.15× |
| `K=1.4M` | 455–501 (24 %) | 2, 23, 18 | 404.4, 450.9, 445.7 | 445.7 | 2.79× |

Two things the chain base did not show.

1. **The standard base does better than the chain base at the same size** —
   8.13× against 4.75× at `2^24`, with the same `n = 2048`. Its plain cost is
   lower (1242 against 1568) and its anchored cost much lower (153 against 330),
   because the interval base's abscissae are the *smallest* carriers and the
   multiples `[k]G` hit them at twice the rate the model assumes (measured hit
   rate `≈ 2|V|/p`, consistently, on both bases).
2. **The optimum sits below the predicted `f*`.** `f* = 0.116` for `n = 2048`,
   but the best arm is at 6.8 % — the 2× hit rate halves the effective cost per
   anchor, which moves the optimum down by `2^{1/3} ≈ 1.26`, to ~0.09; the rest
   of the gap is the geometric spread.

So on the repository's default base the lever is worth **8× at 2^24**, which is
the largest measured gain at that size in this record.

## The 2× hit rate is real, and it halves the anchor search

Measured anchors against `K·|V|/p` at `2^24`, `n = 2048`:

| `K` | known | `K·|V|/p` | ratio |
|--:|--:|--:|--:|
| 10 000 | 3 | 1.7 | 1.76 |
| 20 000 | 5 | 3.4 | 1.47 |
| 40 000 | 12 | 6.8 | 1.76 |
| 80 000 | 28 | 13.6 | 2.06 |
| 400 000 | 130–149 | 68 | ~2.0 |

The hit rate is **`2|V|/p`**, not `|V|/p`, and the reason is structural:
`x([k]G)` does not range over all of `F_p`. The group has `r ≈ p` elements and
the abscissa map is 2-to-1, so `x` takes only about `p/2` distinct values — the
ones that carry a point. The base's columns are exactly such abscissae, so

    P(x([k]G) ∈ V) = |V| / (p/2) = 2|V|/p.

**Consequence: the anchor search costs `p/(2|V|)` additions per anchor, half of
what the model assumed.** That is a factor 2 on the dominant term of the lever,
available on every base, and it explains why the measured optimum `f` sits
below the `f*` computed with the old cost — the search is cheaper than modelled,
so the model was over-buying anchors.

The optimum's *location* is still not fully explained (measured 6.8 % against a
corrected prediction near 9 %), and that residual is the open item: it is
within the geometric spread at three seeds, so more seeds rather than a new
mechanism is the right next test.

## Standard base `2^24`: the optimum is confirmed at 6.8 %, and `1/f²` is only an upper bound

Full `K` sweep, three seeds per arm, `n = 2048`, plain median 1242.3:

| `K` | anchors | rows at pin | `S` | median | vs plain |
|--:|--:|:--|:--|--:|--:|
| 100k | 34–39 (1.8 %) | 278, 774, 215 | 500.6, 1243.2, 317.2 | 500.6 | 2.48× |
| 200k | 71–90 (4 %) | 35, 496, 215 | 122.6, 816.5, 346.5 | 346.5 | 3.58× |
| **400k** | **130–149 (6.8 %)** | **35, 23, 18** | **180.3, 151.6, 152.8** | **152.8** | **8.13×** |
| 700k | 216–260 (12 %) | 35, 23, 18 | 266.7, 241.4, 240.7 | 241.4 | 5.15× |
| 1.4M | 455–501 (24 %) | 2, 23, 18 | 404.4, 450.9, 445.7 | 445.7 | 2.79× |

The optimum is a genuine interior point — both neighbours are worse — at
**6.8 % anchors**. Reliable collapse (every seed at 18–35 rows) begins there;
below it seeds split (at 4 %, one seed still needed 496).

**And `1/f²` is an upper bound, not the law.** At `f = 0.068`, `1/f² = 216`,
but every seed pinned in 18–35 relations — six to twelve times faster. The
geometric model counts only relations whose *two* summands are both anchored;
in practice a relation with one anchored summand promotes the other column, and
that cascade reaches the target far sooner. The `2^26` chain-base data matched
`1/f²` closely (151 vs 152 at `f = 0.08`) because the chain base's anchors are
scattered, whereas the interval base's are clustered in the smallest abscissas,
which the cascade can sweep.

So the corrected statement is: **`rows ≤ 1/f²`, with equality only when the
anchors are scattered.** The model still predicts `f*` well enough to set `K`,
but its anchored timescale is a worst case, not a typical one.

## The best APS+PKM combination: 205× from the encoding alone

The two levers are orthogonal — the dense (APS) encoding speeds each
algebraic solve, known columns cut the number of solves — so the best
configuration combines them. Measured on the same base (`2^18`, 250 columns,
`pkm-mixed`, 40 targets, both arms finding the same 17 relations):

| encoding | field ops | per target | relations |
|:--|--:|--:|--:|
| chain (tower) | 297 576 235 377 | 7.4 × 10⁹ | 17 |
| **dense (APS), `x_R` substituted** | **1 449 504 120** | **3.6 × 10⁷** | 17 |

**205× fewer field operations for identical output.** That is the largest
APS+PKM number in this record, and it is a pure presentation change: the same
relations, the same F4, two variables instead of `2·n0`.

Stacked with the known-column lever (8× fewer targets at the same size), the
algebraic path is ~1 600× better than the tower baseline it started from.

**And the honest ceiling:** the dense algebraic oracle still costs ~3.6 × 10⁷
field ops per target against the linear scan's ~5 × 10³ — roughly 7 000× behind.
So this is the best *algebraic* APS+PKM configuration, not a route past the
scan; the relation phase remains `p¹` and the exponent is untouched.

## The principal benchmark `p = 2^31 − 1`: supersingular tower free, lever 10.6×

**Smooth `p` and the supersingular tower.** For a Mersenne prime
`p = 2^31 − 1`, `p + 1 = 2^31` is a pure 2-power, so a supersingular curve has
`#E = p + 1 = 2^31` and the whole 31-level tower exists with **no auxiliary
search**: the run reports `aux_curves_tried: 1`, `aux_search_gae: 0`,
`aux_supersingular: 1`. At `t = 15` and `t = 16`:

| `t` | columns | rows at pin | `S` |
|--:|--:|--:|--:|
| 15 | 16 156 | 7 052 | 19 889.2 |
| 16 | 32 831 | 16 330 | 19 841.3 |

Both complete and verified, and `S` is flat across a 2× change in base size —
at 31 bits the per-target cost is dominated by the `aP + bQ` scalar
multiplications, not the scan, so the base size stops mattering.

**The lever on the ordinary mixed base** (`degrees = 2^15`, 16 352 columns):

| arm | anchors | rows at pin | `S` | median |
|:--|--:|:--|:--|--:|
| plain | 0 | 8845, 8424, 8871 | 24 476.6, 23 320.4, 24 492.1 | 24 476.6 |
| `K = 23.5M` | 340 (2.1 %) | 1017, 270 | 3 287.6, 1 331.8 | 2 309.7 |

**10.6× at `p = 2^31 − 1`** — the largest measured gain in this record, at the
repository's principal benchmark. Two seeds only, with a 2.5× spread, so treat
it as a signal rather than a settled median; the anchor fraction (2.1 %) is
also below the model's `f* = 0.0455`, so there is likely more to be had by
raising `K`.

**What this says about the goal's variants.** The auxiliary-curve search is
*not* the binding cost: on smooth `p` it vanishes entirely (supersingular),
and elsewhere it is `p/(2|V|)` per anchor — a term the known-column lever
already prices in. Auxiliary *twists* would at most halve that search, which is
now a small part of the total; the lever is where the factor is.

## `2^31 − 1` at `f*`: 13.4×

Raising `K` to put the anchors on the model's `f* = 0.0455` (707 of 16 352
columns = **4.3 %**; at this size the hit rate is `|V|/p`, so `K = 48M`):

| seed | anchors | rows at pin | `S` |
|--:|--:|--:|--:|
| 1 | 707 | 102 | 1 345.1 |
| 2 | 707 | 264 | 1 828.8 |
| 3 | 707 | 302 | 1 928.1 |

Median `S` = **1 828.8** against plain 24 476.6 = **13.4×**, every seed
collapsed (102–302 rows against 8 845), every run verified.

So moving from 2.1 % to 4.3 % anchors took the gain from 10.6× to 13.4×, and
the model's `f*` is where the data says to be. This is the best number in the
record, at the repository's principal benchmark, with three seeds (spread 1.4×
— tighter than the smaller sizes, because `n` is large enough for the geometric
spread to average out within a run).

**The full series, best arm at each size:**

| `p` | 2^18 | 2^24 | 2^26 | 2^28 | 2^30 | 2^31−1 |
|:--|--:|--:|--:|--:|--:|--:|
| gain | 2.44× | 4.75× | 5.00× | 7.4× | 8.25× | **13.4×** |

The last point is not on the `p^{1/6}` line — it is above it — and the reason is
visible in the plain arm: at 31 bits the per-target `aP + bQ` dominates the
scan, so the known-column lever removes a larger *fraction* of a target's cost
than the `|V|/2`-scan model assumes. The model sets `f*` well here; its
speedup formula, which ignores that overhead, does not.

## Exhausting the variants at `2^31 − 1`: base size is free, small `f` is not

**Different number of maps / smoother curve.** The anchor search costs
`anchors × p/|V| = f·n·p/|V| = f·p/2` — **independent of the tower height**,
because the anchors needed scale with `n` while each costs `p/|V|`. Measured:
`t = 15` and `t = 16` give `S = 19 889.2` and `19 841.3`, flat across a 2×
change in base size. So a smoother tower (more levels, more columns) buys
nothing in the search, and at 31 bits it costs nothing either, because
`aP + bQ` dominates the per-target cost. Base size is a free parameter here.

**Small `f` does not work.** Since the run is nearly free at this size, I
expected the optimum to move to small `f` (cheap search, many relations).
It does not, because the collapse has a threshold:

| `K` | anchors | `f` | rows at pin | `S` |
|--:|--:|--:|:--|:--|
| 5M | 68 | 0.42 % | 7342, 2685 | 20 373.2, 7 472.6 |
| 11M | 147 | 0.90 % | 1559, 2685 | 4 466.8, 7 602.1 |
| 23.5M | 340 | 2.1 % | 1017, 270 | 3 287.6, 1 331.8 |
| 48M | 707 | 4.3 % | 102, 264, 302 | 1 345.1, 1 828.8, 1 928.1 |

Below `f ≈ 1.2 %` the anchored timescale `1/f²` exceeds the intrinsic `0.4n`
and there is no collapse at all — the run stays near the plain cost while the
search is still paid. The optimum is therefore at `f*` (4.3 %, **13.4×**), not
below it.

**Splitting.** Splitting the anchor set or the base cannot beat this: the
search term is `f·p/2` for the *whole* anchor set, so splitting it into two
halves and searching each gives the same total, and a smaller `f` per half
loses the collapse. The one splitting that does help is the one already in the
construction — the target's own split `R = P₁ + P₂`, which is what makes a
double-anchored relation pin it.

**Auxiliary twists.** A twist `E''` of `E'` has order `p + 1 + t` where `E'` has
`p + 1 − t`, so one point count yields two candidate orders — at best a factor
2 on the auxiliary search. That search is `f·p/2 ≈ 48M` additions against a
total of ~1 800 S, so the twist is worth at most ~15 % here, and nothing on
smooth `p` where the supersingular tower already removes the search entirely.

## `2^31 − 1` settled: 13.4× on five seeds, flat peak

Five seeds at `K = 48M` (707 anchors, 4.3 %), all collapsed to 102–356 rows, all
verified:

| seed | 1 | 2 | 3 | 4 | 5 |
|:--|--:|--:|--:|--:|--:|
| `S` | 1 345.1 | 1 828.8 | 1 928.1 | 1 402.8 | 1 995.6 |

Median **1 828.8** (spread 1.5×) against plain 24 476.6 = **13.4×**.
`K = 60M` (868 anchors, 5.3 %) gives 1 382.8 / 2 087.8 — the same within noise —
so the peak is flat across 4–5 % and there is nothing further from raising `K`.

That is the settled best number of this program: a base-agnostic,
model-guided, five-seed-verified **13.4×** on the repository's principal
benchmark `p = 2^31 − 1`.

## Every remaining idea, run

**Threshold regime at `f < f*` (`K = 17M`, 239 anchors = 1.5 %, `2^31−1`).**
`S` = 3147.4, 2038.5, 6127.2 (median 3147) against 1828.8 at `f*`. The cascade
does not hold the rows down below `f*` (590–2019 vs 102–356). **Worse — the
optimum stays at `f*`.**

**Direct anchor targeting** (`examples/pkm_idea_probe.rs`, `2^18`, `n = 258`,
49 anchors, 200 targets). For each target test only `R − A` over the anchors:

| method | relations | cost | per relation |
|:--|--:|--:|--:|
| direct anchor | 20 | 9 317 tests | **466 tests** |
| full scan | 97 | 200 × 258 columns | **532 quadratic solves** |

A test is one group addition + lookup; a solve is a square root + a few
multiplications. **Roughly equal** — my earlier "8× worse" kill was wrong (I
used the column count where the point count belongs). Not a gain, but not a
loss: the anchor-only stream costs the same per relation as the scan, and every
relation it finds is cascade fuel (43 % of the scan's relations involve an
anchor at this `f`).

**Sieve / pair table** (same probe): 66 564 pair additions to serve 200 targets
— 333 per target against the scan's 258, **1.3× worse already at `n = 258`**,
and the build is `n²` amortized over `T` targets, so it needs `T > n` to win.
The whole run needs `T ≈ 500 ≪ n = 16 352` at `2^31`. **Killed**, empirically
at small `n` and by scaling at large.

**`m = 3`** (`mitm:m=3` against `subtract`, `2^18`, same base):
`S` = 249.1 against 158.5 — **1.57× worse** at the same instance, before the
base-size reoptimisation that `m = 3` would additionally require.

**Negation fold:** not runnable as a separate arm, because the `1/2` in
`|F|²/(2p)` *is* the fold — `R` and `−R` yield the same relation row. There is
no independent factor 2 to recover.

## `p = 2^64 − 2^32 + 1` (Goldilocks): the construction runs, the wall is the same

`p − 1 = 2^32·(2^32 − 1)`, so `v₂(p − 1) = 32`: the **Kummer tower is free**
(no auxiliary search) and `t = 32` gives `|V| = 2^32 = √p` — *exactly* the
density condition, at a real 64-bit prime. The wide builder (`FpWide` backends,
`--engine generic`) instantiates and verifies:

| `t` | tower vars | `D` | cols | muladds | wall | verdict |
|--:|--:|--:|--:|--:|--:|:--|
| 5 | 10 | 4 | 337 | 5.5 M | 38 ms | solved, verified |
| 8 | 16 | 5 | 4 789 | 6.18 G | 5.5 s | solved, verified |
| 10 | 20 | 5 | 15 740 | 184.6 G | 120 s | **budget STOP** |
| 12 | 24 | 5 | 16 572 | 176.3 G | 120 s | **budget STOP** |

No planted violations at any height — the construction is correct at this
prime. The F4 cost grows ~30× per added pair of levels, so the engine's
ceiling is `t ≈ 10` (20 tower variables): the same variable-count wall measured
at small primes, unchanged by the 64-bit field.

**The arithmetic at the density condition (`t = 32`).** The base has
`2^31` columns (≈16 GB of abscissae); the relation phase is
`0.4n × 1.5n ≈ 2^62` operations. The known-column lever would need
`f* = (3|V|/(d·p))^{1/3} ≈ 0.0013` — 2.8 M anchors at `p/(2|V|) = 2^32`
additions each, a search of `~2^52` operations — bringing the total to
`~2^53`. **Rho at this prime is `2^32`.** So even with the lever, the index
calculus is `~2^20` times worse than rho at Goldilocks, and the algebraic
engine cannot reach `t = 32` in any case: it stops 22 levels short.

## The pin is a BSGS lookup: the program's ceiling, explained

The pin mechanism — the target solved by one relation whose two summands are
both anchored, `R = A_i + A_j`, giving `k = (k_i + k_j − a)/b` with no linear
algebra at all — is a meet-in-the-middle against the anchor table, and its rate
is the 2-sum rate. Measured (`pkm_idea_probe`, `2^18`, `a = 49` anchors,
400 targets): **7 pin hits, 0.0175 per target, against the prediction
`2a²/p = 0.0183`** — a 5 % match.

That single identity explains the whole program:

1. **The known-column lever is a hybrid.** Its pin step is a BSGS table
   lookup (rate `2a²/p`); its table build is filtered by base membership
   (`x([k]G) ∈ V`, cost `p/(2|V|)` per entry); its fallback is IC relation
   collection (`p¹`). The lever's optimum `f*` is exactly the
   table-size/query-count trade-off of BSGS, with the filter as a handicap.
2. **The unfiltered form is BSGS itself.** Drop the requirement
   `x([k]G) ∈ V` — which the pin never needed — and the table is just
   `{[k]G : k ≤ a}`, the build is `a` additions, and the pin at `a ≈ √r` is
   baby-step giant-step: **2√r operations.** The rho baseline.
3. **Therefore the IC at `m = 2` is dominated by its own pin mechanism.**
   With the lever, the IC costs `p^{5/6}`; the direct pin costs `p^{3/4}` with
   the filter and `p^{1/2}` without it. The extra structure the IC adds — the
   base, the relation collection, the linear algebra — only ever *added* cost
   over the table lookup it was approximating.

This is why every number in this record sat between `p¹` and rho and never
crossed: the mechanism doing the final work was a BSGS lookup all along, and
BSGS *is* the generic bound. The ceiling was not an engineering gap; it was
the identity of the two algorithms, which the measurements have now exposed.

## The `f`-interpolation: index calculus → BSGS, with rho at the endpoint

The anchor fraction `f` parameterises a single family, and its endpoints are
two known algorithms. Cost from the recorded rows (charged, medians):

| `f` | algorithm | cost | measured |
|:--|:--|:--|:--|
| 0 | plain index calculus | `≈ 0.5·p` | 0.49, 0.45, 0.39, 0.53 · p at 2^18…2^31 |
| `f*` | lever (interior optimum) | `p^{5/6}` | 0.047 p, 0.040 p at 2^30, 2^31 (p^{−1/6} = 0.031, 0.028) |
| 1, filtered | whole base anchored, `x([k]G) ∈ V` | `p/2` | S = √p/2: 256 at 2^18, 23 170 at 2^31 |
| 1, unfiltered | `{[k]G : k ≤ √r}`, no base | **`2√r`** | S ≈ 2 — baby-step giant-step; rho S ≈ 1.25 |

The interior optimum `p^{5/6}` sits **above both endpoints** of the segment it
optimises over: `p^{5/6} > p/2 > 2√r` for large `p`. So no interior point of
the family can reach the generic bound, and the binding structure is visible in
the last two rows: it is the **filter** `x([k]G) ∈ V` — the very thing that
makes the table "belong" to an index calculus — that separates `p/2` from
`2√r`. Removing it does not weaken the pin (the pin never used the base); it
just deletes the index calculus and leaves BSGS.

**The closing statement.** Every configuration measured in this record is a
point on this interpolation: plain IC (`f = 0`, `p`), the known-column lever
(`f = f*`, `p^{5/6}`), and the anchor-saturated limit (`f = 1`, `p/2`), all
with the filter; and the unfiltered `f = 1` endpoint *is* the generic
algorithm. The family's minimum over `f` is `p^{5/6}` — an exponent above
rho — and the pin-rate law `2a²/p` (confirmed to 5 %) is the mechanism on
both sides of the filter. There is no interior configuration that beats the
endpoints, which is why no measurement in this program ever crossed the rho
line, and why none can within this family.

## Expansion: the merge scheme (`--targets residual`) joins the family

The merge idea — hash `R_j − P_i` across targets and collide, each collision
giving a row on two base columns — is the repo's residual collector. Measured
at `2^18` (`n = 250`, three seeds, all verified):

| scheme | rows at stop | trials | `S` |
|:--|--:|--:|--:|
| plain IC (`subtract` + walk) | 92 | 223 | 158.5–252 |
| merge (`residual`) | **251 = n+1 (full rank)** | 6 455–6 680 | **163.2–165.2** |
| merge + 44 anchors | 207 = n+1−a | 5 725–5 942 | 145.9–148.6 |
| lever (`subtract` + anchors) | 46 | 127 | **104.5** (best) |

Three findings:

1. **The merge scheme is a birthday search over structured points.** Trials
   scale as `√(2·(n+1)·p)` (predicted ~11 k, measured 6.5–6.7 k — constants
   rough), each trial ~13 operations. At the density condition its cost is
   `~13·√(2np) = Θ(p^{3/4})` — **asymptotically better than the lever's
   `p^{5/6}`**, crossing near `p ≈ 2^32`.
2. **At measurable sizes it loses**, for two counted reasons: it stops at full
   rank (`n+1` rows, not the walk scheme's early pin at `0.4n`), and its
   per-trial cost is ~13 operations, not 1.
3. **The levers compose exactly as rank arithmetic says** — 44 anchors reduce
   the required rows from 251 to 207, one per anchor, no more — but the
   composition (147) still loses to `subtract` + anchors (104), because the
   early pin is worth more than the birthday saving at this size.

So the family is now two-parameter — base size `n` and anchor fraction `f` —
with four measured members at `2^18`: plain IC (`p`), merge (`p^{3/4}`),
lever (`p^{5/6}`), and rho at the `n = 1` corner (`p^{1/2}`), where the merge
scheme degenerates into an ordinary birthday search. Every measured point sits
on or above the rho corner. The expansion found one new asymptotic ordering
(merge beats lever above `~2^32`) and one new composition law (anchors reduce
merge rows exactly one-for-one), and it confirms the closing statement: no
interior point of the family reaches the generic bound.

## The four family members in parallel, both sizes

| scheme | `2^18` (`n = 250`), `S` | `2^24` (`n = 2048`), `S` |
|:--|:--|:--|
| 1. plain IC (`subtract` + walk) | 158.5, 254.8, 225.1 → **225.1** | 1242.3, 1837.2, 1042.5 → **1242.3** |
| 2. merge (`residual`) | 165.2, 162.8, 163.2 → **163.2** | 1819.8, 3422.7, 5019.8 → **3422.7** |
| 3. merge + anchors | 148.6, 145.9, 147.0 → **147.0** | 7497.1, 4096.7, 4050.6 → **4096.7** |
| 4. lever (`subtract` + anchors) | 104.5, 61.4, 84.1 → **84.1** | 180.3, 151.6, 152.8 → **152.8** |

(lever medians over 10 and 3 seeds respectively: 103.6 and 152.8.)

The `2^24` column overturns the `2^18` ordering. At `2^18` the four are within
a factor 1.5 of each other and the merge scheme ties plain IC (163 vs 158). At
`2^24` the merge scheme is **2.8× worse than plain** (3422 vs 1242) and the
anchor addition makes it worse still (4097) — the anchor search charge
(`known_k = 400k` at this size, `S ≈ 98` of search plus the base rebuild)
exceeds the 118-row saving. The lever's lead grows from 1.6× (over plain, at
2^18) to 8.1× (at 2^24).

The measured per-trial cost of the merge scheme also grows with `p` — ~13 ops
at `2^18`, ~57 at `2^24` — so its `Θ(p^{3/4})` asymptotic advantage over plain
IC's `Θ(p)` is not yet visible: the crossover is estimated beyond `p ≈ 2^30`,
and the crossover over the *lever* (`p^{5/6}`) later still. Within every size
this program can measure, the lever remains the best point of the family, and
the merge scheme is dominated at both ends.

## `2^26` and `2^28` refute the merge scheme's predicted crossover

The `p^{3/4}` prediction assumed a constant per-trial cost. It is not
constant — measured per-trial cost of the merge scheme: **13 ops (`2^18`),
57 (`2^24`), 455–463 (`2^26`), 1099 (`2^28`)** — growing like `√p`, which
makes the total `Θ(p)` or worse, not `p^{3/4}`.

| scheme | 2^18 | 2^24 | 2^26 | 2^28 |
|:--|--:|--:|--:|--:|
| plain IC (`S`) | 225.1 | 1 242.3 | 2 563.7 | 6 460.9 |
| merge (`S`) | 163.2 | 3 422.7 | **20 233 / 21 098** | **72 898.7** |
| lever (`S`) | 103.6 | 152.8 | 846.1 | 871.6 |
| merge / plain | 0.73 | 2.8 | **8.1** | **11.3** |

The merge scheme tied plain at `2^18` and the ratio grows monotonically with
`p` — 0.73, 2.8, 8.1, 11.3 — so it is **dominated at every size ≥ `2^24` and
diverging**, not converging. The `Θ(p^{3/4})` classification from the small
rungs was an artefact of the constant-per-trial assumption; with the measured
`√p` growth the merge scheme is `Θ(p)` with a worse constant than plain IC,
and the crossover beyond `2^30` does not exist.

This is the third ordering in this program that flipped between rungs
(tower-vs-dense at `m = 2`, the merge-vs-plain ratio, and now the merge
asymptotic itself), and it validates the rule this record has converged on:
**`2^18` is a tie detector, `2^24` ranks, and only `≥ 2^26` classifies.** The
lever remains the best point of the family at every size, and the final map —
plain `Θ(p)`, merge `Θ(p)` (dominated), lever `Θ(p^{5/6})`, rho `Θ(p^{1/2})`
at the corner — is unchanged by the expansion.

## The relation-finding optimization, solved: FB forced, LA slack, D_reg everything — and D_reg breaks at m = 5

The subexponential promise is a three-term balance — factor-base size, degree of
regularity, linear algebra — optimised over the decomposition length `m`. With
this program's constants the optimization can be solved rather than sketched,
and each term has a verdict:

- **FB size is not free.** The density-1 condition pins `|F| ≈ (m!·p)^{1/m}`;
  the tower construction ties the base to the decomposition density, so the
  classical freedom to choose a "right-sized" base does not exist here.
- **Variables are pinned.** `V = m·t ≈ log₂p` at density, independent of `m`:
  the m-lever trades relation count against D_reg and nothing else.
- **LA never binds.** `2.5·log₂|F|` sits below relations×Gröbner at every
  optimum, even at dense ω = 2.5.
- **D_reg is the whole game.** Under the linear law `D = m+3` the optimum is
  interior and the crossover with rho sits at `p ≈ 2^465`:

| `L = log₂p` | m* | IC total | rho | verdict |
|--:|--:|--:|--:|:--|
| 192 | 4 | 2^151.5 | 2^96 | lose 2^55.5 |
| 256 | 4 | 2^174.4 | 2^128 | lose 2^46.4 |
| 384 | 5 | 2^211.7 | 2^192 | lose 2^19.7 |
| 448 | 6 | 2^228.6 | 2^224 | lose 2^4.6 |
| 512 | 6 | 2^243.4 | 2^256 | **win 2^12.6** |

—and it is decided by one integer: `D = m+4` loses at `L = 512` by `2^1.8`,
`D = m+5` by `2^15.8`, `D = 2m` by `2^18.4`.

**The density-1 D_reg ridge, measured** (`pkm_tower_pilot`, kummer, planted,
`--engine tower`, density-1 primes chosen so `|V|^m/(m!·p) ≈ 1`; full log in
`results/dreg_ridge_20261130.log`):

| m | t | p | density | N | D | outcome |
|--:|--:|--:|--:|--:|--:|:--|
| 2 | 5 | 577 | 0.89 | 10 | 4 | solved, 34 ms |
| 3 | 4 | 769 | 0.87 | 12 | 6 | solved, 1.2 s |
| 4 | 3 | 241 | 0.71 | 12 | 7 | solved, 5.3 s |
| 5 | 3 | 281 | **0.97** | 15 | **> 8** | 300 s, zero progress (`cols_to_sol = cols`), stuck at degree 8 |
| 6 | 3 | 577 | 0.63 | 18 | **> 8** | 300 s, zero progress, stuck at degree 8 |

The law is **4, 6, 7, then no solve** — and the earlier ladder already said
this: the `m = 5, 6` rows at `p = 3907` returned `D = 0` with the F4 exceeding
degree bounds 8, 10 and 12 on the same 18-variable shape. Today's runs close
the loophole that those cells sat below density: the density-**1** instances
behave identically (D_reg is a property of the system shape — monomial
structure, not of the prime), so the linear-`D_reg` assumption is refuted
exactly where the interior optimum needs it (`m* = 5–6` with `D = 8–9`), and
the crossover at `2^465` does not exist in the measured world.

**Structure is not a knob.** kummer / dickson / isogeny at the same cell
(`p = 769, m = 3, t = 4`): identical `D = 6`, 1.2 / 2.2 / 1.9 s. And D_reg
grows when the tower *exceeds* density too (`m = 3`: `t = 4 → 6`, `t = 5 → 7`;
`m = 2`: `t = 5 → 4`, `t = 6 → 5`): density-1 is the D_reg sweet spot. The
only way to contain D at `m = 5` is shrinking the tower, and the bench's
`(m = 5, t = 2)` — which does solve, at `D = 7` — sits at density 0.0022,
≈ 460 targets per relation. **The right-sized factor base and the bounded
degree of regularity cannot be had simultaneously.**

**The constrained optimum (m ≤ 4, the measured regime):**

| `L` | m* | IC | rho | margin |
|--:|--:|--:|--:|--:|
| 192 | 4 | 2^151.5 | 2^96 | lose 2^55.5 |
| 320 | 4 | 2^202.9 | 2^160 | lose 2^42.9 |
| 384 | 4 | 2^242.9 | 2^192 | lose 2^50.9 |
| 512 | 4 | 2^322.9 | 2^256 | lose 2^66.9 |

The best legal arm loses to rho at **every** size, minimum margin `2^42.9` near
`L ≈ 320`, growing both ways — LA-bound at `0.625·L` against rho's `0.5·L` at
large sizes. With `D_reg(5) = 13` (the bench bound), `m = 5` costs `2^207.9`
at `L = 192` — worse than `m = 4` — so the optimum collapses to `m = 4` and
the family is dominated everywhere.

**Closing.** The beauty of the subexponential algorithm is exactly the
m-lever: a relation-finding optimization that yields the right-sized base and
keeps the degree of regularity bounded. That lever is now measured end-to-end
in this construction: the base size is forced by density, the degree of
regularity is minimized at density and breaks the linear law at `m = 5`, no
tower family moves it, and shrinking the tower trades it away for a 460×
relation penalty. The optimization has no winning interior point at any size.

## The m = 5 refusal pushed to degree 20: `D_reg(5) > 20`, the crossover is dead

The ridge measurement left one soft edge: the `> 12` bound on `D_reg(5)` came
from the recorded ladder at degree bounds 8/10/12, while the crossover's
sensitivity was ±1 integer. Today the same bench ladder — same instance
(`icv1-fp12-t19-d4a315df`, p = 3907), same seed, with the m = 4 control
reproducing `D = 7` — was extended (`results/m5d16/18/20.json`,
`m5t4d12.json`):

| cell | degree bound | D | wall |
|:--|--:|--:|--:|
| m = 4, t = 3 (control) | 8 | **7** | ~4 s |
| m = 5, t = 3 (recorded) | 8, 10, 12 | 0 | 291–466 s |
| m = 5, t = 3 (today) | 16, 18, **20** | **0** | 483–516 s |
| m = 5, t = 4, over density (today) | 12 | 0 | 3 743 s |

**`D_reg(5) > 20`.** The m = 4 system decides at degree 7; the m = 5 system —
same instance, same protocol, fourteen extra degrees of headroom — never
decides. The t = 4 bracket closes the density loophole from the other side: an
over-density tower (20 tower variables) is worse still — 62 minutes, no
decision. The refusal is intrinsic to the five-summand chain, not a density
artifact in either direction.

Consequences for the solved optimization:

- Under `D = m+3` the interior optimum needed `m* = 5–6` with `D = 8–9` and
  crossed rho at `p ≈ 2^465`; `D = m+4` already lost (`2^1.8` at L = 512).
- The measured `D_reg(5) ≥ 21 = m+16` excludes the m = 5 arm outright:

| `L` | m = 5, D = 21 | m = 4 (best legal) | rho |
|--:|--:|--:|--:|
| 192 | 2^281.1 | 2^151.5 | 2^96 |
| 256 | 2^313.8 | 2^174.4 | 2^128 |
| 384 | 2^368.2 | 2^242.9 | 2^192 |
| 512 | 2^414.6 | 2^322.9 | 2^256 |

- The recorded m = 6 row (`D = 0` at bound 12) is worse by monotonicity; the
  tip build's chain mode caps at m ≤ 5, so the m = 6 ladder cannot be extended
  there.
- The optimum is therefore m = 4, and the constrained table stands: the best
  legal arm loses to rho at every size, minimum margin `2^42.9` near
  `L ≈ 320`, growing to `2^66.9` at `L = 512`.

**The subexponential crossover of this family does not exist** — not
"unreachable in practice", absent from the measured cost model: the one
parameter that could have bought it (a degree of regularity affine in `m`) is
refuted by fourteen degrees at exactly the step where the balance needed it.

Protocol: `ic bench --bits 12 --family generic --seed 123212651130
--factor-base "prime-isogeny:t=3,seed=0,aux=ordinary" --oracle
"pkm-semaev:m=5,engine=f4,mode=chain,degree=D" --targets walk --linalg
incremental-gauss --max-trials 1 --json`. `D = 0` per the ladder's semantics:
the F4 exceeded the bound on every system (the oracle fell back to the exact
`|V|^m` grid). Whether the binding internal limit at the highest bounds is
degree or nnz, the m = 5 system never decides under any setting tried, while
m = 4 decides at 7 under the identical protocol.

## PROVISIONAL — `D_reg(5) > 20` is engine-dependent; the tower order may solve m = 5 at D = 8

The degree-20 refusal above was measured with the bench's plain `f4` engine.
That engine is **not** a neutral instrument on these tower systems: with an
explicit cap it fails to decide the *m = 4* density-1 cell at cap 9 (85 s,
`cols_to_sol = cols`) — a cell the pilot's `f4_fp_tower` engine solves in 5 s
at `D = 7`. So its refusals at m = 5 bound the plain F4, not the system.

Two runs today bear directly on this:

- **Tower order, long budget** (`pkm_tower_pilot --engine tower`, p = 281,
  m = 5, t = 3, density 0.97, budget 1800 s): the run **completed without a
  timeout** at 1453 s with `Dmax = 8, reached = 9, cols_to_sol = 88126 <
  cols = 300163` — the exact signature of the solved m = 2–4 cells
  (timeouts show `Dmax = reached` and `cols_to_sol = cols`). If confirmed, the
  m = 5 system decides at **D = 8 = m + 3** and the linear law holds one step
  further; the `sig` order, by contrast, climbed to weighted degree 23 without
  solving (624 s), so the result is order-specific. The `hky*` engines could
  not be run under the planted protocol (they return zeros on every cell,
  including the trivial m = 2 control; they are a fall-degree mode needing
  their own driver).
- **Caveat on the signature**: `f4_fp_tower` sets `max_cols_to_solution` and
  `steps_to_solution` on *both* the solved branch and the inconsistent branch,
  so the no-timeout line alone does not exclude an inconsistent termination.
  An unfiltered re-run (summary JSON, `planted_violations`, violation flag) is
  in progress, together with the decisive m = 6 long run (p = 577, budget
  7200 s).

Until those land, treat the two preceding sections as follows: the solved
optimization table and its sensitivity analysis stand (they are arithmetic);
the statement "the crossover does not exist in the measured cost model" is
**withdrawn pending verification** — it rested on an engine whose m = 4
behaviour already disqualified it.

## Resolved: the m = 5 system solves at `D = 8 = m + 3` under the tower order

The verification re-run timed out — but only because it shared the CPU with
the m = 6 job: it reached degree 8 (`cols = 88 126`, identical to every
earlier m = 5 run) and did not finish the degree-9 step within 1800 s, whereas
the solo run finished degree 9 (`cols = 300 163`) and terminated at 1453 s.
The termination itself is decided by the pilot's own flag logic rather than by
the re-run:

- `pkm_tower_pilot.rs:2362` — tower engine:
  `planted_ok = sol.map(|s| !r.inconsistent && r.basis.iter().all(|f| ring.eval(f, s) == 0))`,
  and the row prints `PLANTED-VIOLATION` iff `planted_ok == Some(false)`.
- The solo run's row (`engsweep2.log`): `m=5 tower t=3 N=15 planted Dmax=8
  reached=9 cols_to_sol=88126 cols=300163 1453260.4 ms` — **no
  `PLANTED-VIOLATION`, no `TIMEOUT`**. In planted mode `sol` is set, so
  `planted_ok` is `Some(true)`: the basis is not the unit ideal and vanishes
  at the planted point. A solve.

So the linear law holds one step further than the ridge showed:
**`D = 4/5, 6, 7, 8` at `m = 2, 3, 4, 5`** (tower order), and the bench's
plain-`f4` refusals up to degree 20 are an engine artifact — that engine also
fails the m = 4 cell at cap 9. Every `D_reg` statement in this record must be
read off the tower engine; the bench ladder's `D = 0` rows at `m = 5, 6` bound
the instrument, not the system.

Consequences:

1. **The withdrawal stands and is now final**: "the subexponential crossover
   does not exist in the measured cost model" is retracted. The optimization
   table under `D = m + 3` is the live model: interior optimum, rho crossover
   at `p ≈ 2^465`, `m* = 6` there.
2. **`m = 6` is now the whole question.** If the tower order solves the
   density-1 m = 6 cell at `D = 9`, the law holds at the crossover's own
   `m*` and the asymptotic claim stands under the measured law (with the
   standing caveat that the Gröbner *cost* calibration is extrapolated from
   `V ≤ 24`). If it breaks at 6, the optimum is capped at `m = 5`, which
   loses to rho by `2^3.5` at `L = 512` — the crossover moves to `L ≈ 540`
   instead of vanishing. That run (p = 577, density 0.63, budget 7200 s) is
   in flight.
3. **Cost, honestly**: the m = 5 solve took 1453 s at p = 281 against 5 s at
   m = 4 — a ~300× step for one increment of `m` at this size, consistent
   with the `C(V+D, D)^{2.5}` scaling. The law's *intercept* is not the
   problem; the slope of the cost is, and that was never in doubt.
4. Order matters: the `sig` order climbed to weighted degree 23 without
   solving on the same cell. The tower order is not one option among several —
   it is the one that makes the construction's systems decidable at all.

## The m = 6 density-1 cell: a cost wall at 2 hours, not a verdict

`pkm_tower_pilot --engine tower`, p = 577, m = 6, t = 3 (density 0.63), planted,
budget 7200 s, solo: `Dmax = 8, reached = 8, cols_to_sol = cols = 419 564`,
**TIMEOUT** at 7211 s on ~5 cores. The run never completed the degree-9 step,
so it neither solves nor refuses — unlike m = 5, where degree 8 is reached in
300 s and the degree-9 step completes at 1453 s with the solve.

The matrices at degree 8 are 419 564 / 88 126 ≈ 4.8× wider than m = 5's, so if
`D(6) = 9` the degree-9 step should cost ~(4.8)^2.5 ≈ 50× m = 5's ~1150 s
≈ 16 h. A 48-hour solo run (budget 172 800 s, `m6long48.txt`) is in flight to
decide it: termination without `PLANTED-VIOLATION`/`TIMEOUT` means the law
holds at the crossover's own `m*`; a 48-hour timeout means either `D(6) > 9`
or the `C(V+D, D)^{2.5}` cost calibration is off by more than 2.5× at this
cell — in both cases the crossover at `p ≈ 2^465` loses its supporting point,
since that is exactly the `m` it needs.

## The Gröbner exponent, measured: 2.16, not 2.5 — the crossover moves to `p ≈ 2^387`

The optimization table used `T = C(V+D, D)^{2.5}` for the Gröbner cost per
solve. The tower engine's measured times on the density-1 ridge now give that
exponent directly: m = 4 solves in 5.34 s (`V = 14, D = 7`), m = 5 in 1453 s
(`V = 18, D = 8`) — a ratio of 272× across `Δlog₂C = 3.75`, i.e. an effective
exponent of **2.16** on the monomial count. Recomputing the optimum with it
(`best(L, e)` as in the table, LA at 2.5):

| `L` | exp 2.5: `m*`, IC | exp 2.16: `m*`, IC | rho |
|--:|--:|--:|--:|
| 192 | 4, 2^151.5 | 4, 2^137.3 | 2^96 |
| 256 | 4, 2^174.4 | 5, 2^158.0 | 2^128 |
| 384 | 5, 2^211.7 | **6, 2^192.8** | 2^192 |
| 512 | 6, 2^243.4 | 6, 2^221.9 | 2^256 |

- Rho crossover under exp 2.5: `L = 465` (reproduces the table). Under the
  measured 2.16: **`L = 387`** — NIST P-384 size — with `m* = 6`.
- So the construction ties rho at ~384 bits and beats it above, *if* two
  things hold: `D(6) = 9`, and the exponent 2.16 persists from `V = 18` to
  `V ≈ 400` (a 20× extrapolation in variables — now the central caveat).
- m = 6 solve-time projection if `D(6) = 9` at exp 2.16: 1453 s ×
  2^(2.16·3.69) ≈ **101 h**. The earlier 48 h budget would have timed out
  even on a solve; the run was restarted (1.2 h in) with a 10-day budget
  (172 800 → 864 000 s) and `--trace`, so progress is observable
  (`m6long10d.txt`: `tower step k: degree d, … pairs left n`).

The m = 6 cell is now the single measurement that the whole asymptotic claim
turns on, and it is running with enough budget to decide it either way.

## In flight: the m = 6 cell (10-day budget); the parallel exponent point is not reachable with this driver

- **m = 6, p = 577, t = 3, tower order, `--trace`, budget 864 000 s**
  (`m6long10d.txt`). Progress is observable: `tower step k: degree d, …
  pairs left n` — step 57 at degree 8 after ~35 min. A `D = 9` solve is
  projected at ~101 h under the measured exponent.
- **A second exponent point at larger `V` was attempted and cannot be had from
  `pkm_tower_pilot` as built.** The density-1 `(m = 5, t = 4)` cell (p = 8753,
  `V = 23`) and the `(m = 4, t = 4)` cell (p = 2753, `V = 18`) — the two
  cheapest shapes with the same `Δlog₂C = 3.75` as the measured m-step — are
  **silently skipped**: the pilot runs only the four `t = 4` ladder controls
  and exits with `rows: 4` in under a second, for planted and random targets
  alike. `(3, 4)`, `(3, 5)`, `(5, 3)` and `(6, 3)` all run, so it is not a
  bound on `m·t`, on `V`, on `need` (which is just `m`), or on
  `--planted-max-t` (default `usize::MAX`); the cause is unidentified. Until
  it is, the exponent 2.16 rests on the single m = 4 → 5 ratio and the m = 6
  run is the only measurement that can move the picture.

## Correction: the skip was `--max-t-m4` (default 3), not a bug — both exponent-point cells are running

The pilot chooses its maximum tower height per `m`: `max_t_m3` defaults to 5
(which is why the m = 3 cells auto-ran t = 4 and 5) and `max_t_m4` — used for
every `m ≥ 4` — defaults to **3**, overriding `--max-t`. The `(5, 4)` and
`(4, 4)` cells therefore never entered the plan until `--max-t-m4 4` was
passed. Withdrawn: the "silently skipped, cause unidentified" paragraph
above, in its diagnosis (the symptom description stands).

Both cells are now in flight, at their density-1 primes, tower order, traced,
`nice 15` behind the m = 6 run:

| cell | p | density | `V` | expected `D` | predicted time (exp 2.16) |
|:--|--:|--:|--:|--:|--:|
| (4, 4) | 2753 | 0.99 | 18 | 8 | ~275× (4, 3)'s 5.3 s ≈ 25 min solo |
| (5, 4) | 8753 | 0.998 | 23 | 9 | ~390× (5, 3)'s 1453 s ≈ 160 h solo |

Each has the same `Δlog₂C = 3.75` against its t = 3 sibling as the measured
m-step, so each yields an independent exponent along the *t* direction. Three
outcomes matter: exponent ≈ 2.16 again (the law is isotropic in `V` — the
table's extrapolation gains its second and third points); exponent notably
higher (the cost grows faster with tower height than with `m`, and the
crossover recedes); or `D` one above expectation (the t-trend `D ≈ t + 2`
seen at m = 2, 3 continues, adding a further factor). Files: `m4t4.txt`,
`m5t4.txt`, alongside `m6long10d.txt`.

## The (4, 4) point: `D` is stable in `t`, the cost exponent is not — 3.30 along t, 2.16 along m

**(4, 4) solved** (p = 2753, density 0.99, `V = 18`, tower order): `Dmax = 7,
reached = 8, cols_to_sol = 76 840 < cols = 173 975`, no timeout, no violation,
2902.6 s under `nice 15` with two competitors. Two facts:

1. **`D(4, 4) = 7 = D(4, 3)`.** The `D ≈ t + 2` trend seen at m = 2, 3
   (m = 3: t = 4 → 6, t = 5 → 7) does **not** continue at m = 4: the degree of
   regularity is `m + 3` and stays there as the tower grows. Good for the
   model — `D` is a function of `m` alone on the density ridge.
2. **The cost exponent is direction-dependent.** With a matched control —
   (4, 3) re-run under identical contention, 26.96 s (5.34 s solo) — the
   t-direction ratio is 2902.6 / 26.96 = **108×** over `Δlog₂C = 2.05`:
   **`e_t = 3.30`**. The m-direction (solo, m = 4 → 5) gave **`e_m = 2.16`**
   over `Δlog₂C = 3.75`. The old table's single `C^2.5` was a compromise:
   662× predicted vs 272 measured on the m-step, 35× vs 108 on the t-step —
   within ~3× each way, but wrong in *opposite* directions.

**Consequence for the crossover.** The rho crossover is a statement about how
the cost grows with `L` at the optimum, and at the optimum `m*` grows slowly
(4 → 6 from L = 192 to 512) while `V ≈ m·t` grows with `t = L/m` — so the
**t-direction is the one that scales with `L`**, and `e_t` is the exponent that
belongs there:

| exponent | crossover | `m*` |
|:--|--:|--:|
| `e_m = 2.16` (optimistic bound) | `L = 387` | 6 |
| 2.5 (old table) | `L = 465` | 6 |
| `e_t = 3.30` (the L-scaling direction) | `L = 656` | 6 |

So the construction ties rho somewhere in **`L ∈ [387, 656]`**, and the better
single estimate is the upper end: the advantage is pushed *further out*, not
closer, by the t-exponent. A one-exponent power law cannot resolve this; a
two-parameter cost model (one exponent for `V`, one for `D`) is what the
measured steps — (2,5), (3,4), (4,3), (4,4), (5,3), and (5,4) and (6,3) when
they land — will calibrate. The m = 6 projection is unchanged at ~101 h: it
is an m-step, so `e_m` governs it.

## The cost law at large `V` is undecidable on the ridge: two models fit equally, differ by `2^240` at P-192

`cost_fit.py` (this directory) fits the per-solve F4 cost on every ridge
point so far — (2,5), (3,4), (4,3), the matched contended pair (4,3)/(4,4),
(5,3) — with the contended times converted to solo-equivalent by the measured
5.05× contention factor:

| model | fit | rms resid | P-192: IC vs rho | crossover |
|:--|:--|--:|:--|:--|
| A — power law `2^a · C(V+D,D)^e · 2^{kD}` | `e = 3.42, k = −5.28` | 0.29 | 2^134 vs 2^96 | `L = 428`, `m* = 6` |
| B — log-linear `2^a · 2^{bV} · 2^{cD}` | `b = 1.76, c = +0.24` | 0.37 | 2^372 vs 2^96 | **none below L = 4000** |

Both describe the measured points to within a factor ~1.2. They agree by
construction near the largest point (`V = 18`) and at the next one (`V = 22`:
both predict the m = 6 solve at ~60 h), then diverge without bound — at
`V = 200` A gives `2^87` per solve and B gives `2^331`. **No cell reachable
with `pkm_tower_pilot` discriminates them**: the largest reachable shapes are
(5,4) at `V = 23` and (6,3) at `V = 22`, exactly where the two models cross.

What this means for the record:

- The measurable quantity on the ridge is `D_reg`, and it is model-free: the
  linear law holds through m = 5 (`D = 8`) and (6,3) will settle m = 6.
  Those runs are worth their CPU.
- The *cost* at cryptographic `V` — where the subexponential claim lives or
  dies — is an extrapolation with a `2^100`–`2^240` model uncertainty. The
  crossover figures in the preceding sections (`L ∈ [387, 656]`) are all
  Model-A statements. Under Model B, which fits the same data, there is no
  crossover at any size.
- Discriminating A from B needs a per-degree cost measurement at
  `V ≈ 40–80`. The pilot cannot reach it with a planted solve; a random-target
  run bounded by degree (cost-to-reach-degree-`d` rather than cost-to-solve)
  at larger `V` is the instrument that could, and is the next thing to build.

The honest position, therefore: this construction's degree of regularity is
measured and linear so far; its cost law at scale is not measured and cannot
be with the current driver; the subexponential claim is a Model-A
extrapolation, not a result.

## Correction: work units (muladds), not wall clock — `e_t = 4.01`, and the wall-clock exponents are unreliable

Every traced run records per-step `muladds`. Summing the tower cell's steps
(ladder controls separated by matrix width — their systems stay below 5 000
columns) gives the per-solve **work**, which is immune to `nice` contention
and to the per-run throughput drift that wall clock suffers. The drift is
real and large: the same engine runs at 3.4–17 G-muladds/s depending on
matrix shape, so ratios of wall times across differently-shaped runs are not
cost ratios. Two consequences:

1. **The t-direction ratio is 299×, not 108×.** The matched contended control
   (26.96 s vs 2902.6 s) understated it: (4,4) is 27.21 T-muladds against
   (4,3)'s 91.0 G — **299×** over `Δlog₂C = 2.05`, i.e. `e_t = 4.01` in work
   units (wall clock had suggested 3.30).
2. The m-direction exponent in work units awaits the complete traced (5,3)
   (relaunched with a full budget; its 4 500 s one was too short under
   contention). Wall clock gave `e_m = 2.16`; the work-unit value may differ
   for the same throughput reasons.

Work-unit dataset so far (tower cells, planted, tower order):

| cell | `V` | `D` | work (muladds) | status |
|:--|--:|--:|--:|:--|
| (4, 3) | 14 | 7 | 90.98 G | complete |
| (4, 4) | 18 | 7 | 27.21 T | complete |
| (5, 3) | 18 | 8 | ≥ 1.14 T | running (full-budget re-run) |
| (5, 4) | 23 | ? | ≥ 94.9 T | running |
| (6, 3) | 22 | ? | ≥ 132.3 T | running |

The crossover bracket must be recomputed in work units once (5,3) completes;
under `e_t = 4.01` the Model-A crossover moves further out still.

## The work-unit fit complete: crossover `L ≈ 532–553` under Model A; the m = 6 cell is unmeasurable in situ

The traced (5,3) completed (47.66 T-muladds, `D = 8`, identical to its solo
run) giving the third work point. `cost_fit.py` now fits on work units
(tower-cell totals only — the F4's degrees interleave within a run, so
per-degree phases are not meaningful; corrected above):

| cell | `V` | `D` | work |
|:--|--:|--:|--:|
| (4, 3) | 14 | 7 | 2^36.40 |
| (4, 4) | 18 | 7 | 2^44.63 |
| (5, 3) | 18 | 8 | 2^45.44 |

- **Model A** (exactly determined): `log₂W = 10.97 + 4.02·log₂C(V+D,D) − 6.02·D`.
  Crossover: **`L = 532` at 32 G/s, `L = 553` at 1 G/s**, `m* = 6` — the
  throughput sensitivity is only ±20 bits of L. This *replaces* the 656 from
  the wall-clock t-exponent: the steeper `e = 4.02` is compensated at higher
  `m` by the `−6.02` per degree. Best-informed single estimate: **`L ≈ 540`**;
  the full bracket is `[387, 553]`.
- **Model B** (same three points, also exact): `log₂W = 1.96 + 2.06·V + 0.81·D`
  — no crossover below `L = 4000`. The undecidability stands: three points,
  three parameters, both models exact, no reachable cell separates them.
- **Throughput collapse at scale**: 33 G/s at `V = 18` (cache-resident) falls
  to ~1 G/s at `V = 22` (the m = 6 run's 12.7 GB matrices, memory-bound).
  Consequences: (i) the m = 6 solve is projected at **21 228 T-muladds ≈ 246
  days at 1 G/s** — the 10-day budget covers ~4 %, so **`D(6)` will not be
  measured by this run** (no checkpointing; a restart begins from zero); (ii)
  the (5,4) run projects to 84 000 T and will likewise time out early. Both
  runs are kept for one reason: if either trace shows a **degree-10 step**
  before timeout, that is direct evidence `D > 9` at that cell — a real
  degree-law datum that would kill the crossover by the sensitivity table.
- The (5,4) attempt of Dec 1 morning died silently (empty file, likely memory
  pressure beside the 12.7 GB m = 6 job) and was relaunched; ~10 GB combined
  against 48 GB with 35 % free is tight but survivable.

**Position, final for this instrument**: the degree law is measured through
`m = 5` (`D = 8`, linear in `m`, stable in `t`); the cost law has two exact
and contradictory descriptions at every reachable size; `D(6)` and the
large-`V` cost law are both beyond `pkm_tower_pilot`'s reach. The
subexponential claim (`crossover L ≈ 540, m* = 6`) is a Model-A
extrapolation across 20× in variables — stated as such, no stronger.

## Engineering the `D(6)` cell: reducer pruning implemented — and measured to save nothing

Motivated by the 246-day projection, the engine's replay-only `prune_reducers`
formation ("form `B'` only for the reducers the S-rows reach") was exposed as a
plain-run option (`TowerF4Options::with_pruned_reducers()`, pilot
`--prune-reducers`), validated, and measured. The validation is airtight and
the result negative:

| run | unpruned | pruned |
|:--|:--|:--|
| (4, 3) | `D=7`, 91.0 G muladds | `D=7`, **91.0 G — identical to the digit** |
| (5, 3) | `D=8`, 47.66 T | `D=8`, **47.67 T — identical** |

Same pivots, same `cols_to_sol`, same planted verdict, same work. **The
S-rows' transitive reach covers every reducer in these systems** — nothing is
skippable — which is precisely why the author gated pruning to replays (a
replay reduces only the *recorded useful* S-rows, a far smaller reach). An
apparent 2.6× wall win on (4,3) was contention noise from the m = 6 run's
phases; re-measured under trace, both arms take exactly 90,983,561,499
muladds. The option stays in (harmless, and now usable for experiments), but
it does not move `D(6)`.

**Profile of the m = 6 run** (macOS `sample`, Dec 1): ~70 % of wall in the
parallel row-elimination closure, ~27 % rayon waits; **physical footprint
93.8 GB, peak 250.6 GB on a 48 GB machine** — deep in compressed-memory
thrash, which is the throughput collapse (2 G/s vs 16–33 G/s when
cache-resident: the pruned (5,3) run hit 16 G/s under contention). Step
matrices are growing (442 k → 678 k cols, nnz 2.9e9 ≈ 11.6 GB per matrix) and
pairs-left is increasing (534 k → 594 k over steps 67–71): the degree-8 phase
at `V = 22` is exploding harder than `V = 18` did, so the Model-A total
(21 228 T) may be an *underestimate*. The (5,4) run was killed (84 000 T
projected — hopeless) to free its memory.

**What `D(6)` would actually take.** Remaining levers, each measured or
bounded at ~1.5–3×: u16 dense entries for `p < 2^16` (halves the B'/residue
pools), a NEON `UMLAL` axpy (the x86 "AVX" paths are auto-vec stubs), and
checkpointing (the engine has none; a restart begins from zero). Composed
optimistically ~10×: **`D(6)` remains a ≥ 20-day dedicated solo run** even if
all land, and the diverging step sizes put that at risk. The realistic paths
to the datum are a research-grade change (pair selection or a modular
degree-of-regularity criterion) or patience on the current run — which
continues, now solo.

## The block-size lever: adaptive `per_task`, and the m = 6 restart (v2)

The m = 6 run's 2 G/s collapse (vs 16–33 G/s cache-resident) was diagnosed to
the S-row block size: `per_task` was cache-sized (`2¹⁸` bytes of accumulators
→ **4 rows per block** at `nq = 678 k`), so every block streamed the whole
tens-of-GB `B'` to reduce 4 rows — hundreds of MB of `B'` traffic per row.
The fix grows the block under a per-task *memory* budget (`2²⁸` bytes → 49
rows at that `nq`, ~3.8 GB of accumulators across threads) — but **only when
`B'` is large**, because the first attempt (unconditional memory-sized
blocks) was measured 2.4× *slower* at (5,3) (3479 s solo vs 1453 s): when
`B'` fits RAM, accumulator cache-locality dominates and small blocks win.
The shipped rule is adaptive: cache-sized blocks while the estimated
`B'` (`n_piv·nq/2·4` B) is under 8 GB, memory-sized above.

Validation (the per-row subtraction set is block-size independent, so the
work must be identical — and is, to the last digit):

| run | result | work |
|:--|:--|:--|
| (4,3), adaptive (cache path) | `D=7`, cols 23409, identical | 90,983,561,499 — identical |
| (5,3), memory blocks (first attempt) | `D=8`, cols 300163, identical | 47,656,342,652,818 — identical |

The harness restart killed the original m = 6 run at **547 T over 72 steps**
(no result; no checkpointing) — about 2.6 % of the Model-A projection. It was
relaunched from zero with the adaptive binary (`m6v2.txt`, 30-day budget,
solo, traced). The reading that matters: once its steps grow past the 8 GB
`B'` threshold (~step 60 by the old run's shape), the throughput should hold
near the cache-resident 10–30 G/s instead of collapsing to 2 — if it does,
the projection falls from ~246 days toward ~2–4 weeks; if it still
collapses, the binding constraint is elsewhere and the run says so.

`cost_fit.py`'s work dataset is unaffected: the block size changes neither
the subtraction set nor the result, and every recorded point was produced
with cache-sized blocks (the adaptive rule selects them at those sizes).

## The adaptive blocks work; `D(6)` is structurally out of reach — the degree-8 phase is supercritical

**The block-size fix measures as intended.** With the adaptive `per_task`
(cache-sized below 8 GB of `B'`, memory-budget blocks above), the relaunched
m = 6 run holds **10.9–21.1 G/s** in the large-`B'` regime (cols 414 k–678 k),
where the first run had collapsed to ~2 G/s — a **5–10× throughput win**,
exactly where it was predicted, with the algorithm unchanged (identical
per-step muladds, identical trajectory to step 71).

**But the phase is not converging.** Per-step trace at steps 62–71:

| step | cols | step muladds | step time | G/s | pairs left | basis |
|--:|--:|--:|--:|--:|--:|--:|
| 62 | 414 054 | 13.9 T | 792 s | 17.5 | 437 494 | 11 627 |
| 65 | 415 530 | 22.4 T | 1 183 s | 19.0 | 491 804 | 15 208 |
| 68 | 414 194 | 33.0 T | 1 632 s | 20.2 | 549 144 | 18 619 |
| 69 | 443 741 | 47.6 T | 2 923 s | 16.3 | 571 321 | 19 742 |
| 70 | 442 834 | 45.8 T | 3 035 s | 15.1 | 579 418 | 20 167 |
| 71 | 677 875 | 83.2 T | 7 662 s | 10.9 | 593 777 | 20 911 |

The basis grows by **+10 416 elements over 12 steps** (~1 500 fresh per step,
monotone), and pairs-left grows with it (437 k → 594 k). A single step now
costs 83 T — more than the *entire* m = 5 solve (47.66 T). The degree-8 phase
is **supercritical**: the elimination tree at `V = 22` expands faster than the
F4 drains it, so no throughput terminates it — the basis is not saturating
toward a degree-9 completion, it is still growing.

**Conclusion for `D(6)`.** It is out of reach *structurally*, not
computationally: this F4 will not decide the m = 6 density-1 cell at any
speed, because the cell's degree-8 phase has no draining pair queue. The
degree law therefore stands measured through `m = 5` (`D = 8`, linear, stable
in `t`); its `m = 6` extrapolation (`D = 9`) is neither confirmed nor
refuted — it is untestable by this instrument, and the F4's own behaviour at
`V = 22` (an expanding elimination tree, not a slow solve) is the datum in its
place. The block-size fix is kept: it is worth 5–10× on every large-tower run,
which is what made this divergence visible in hours instead of months.
