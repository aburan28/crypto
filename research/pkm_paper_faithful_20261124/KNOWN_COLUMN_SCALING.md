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
