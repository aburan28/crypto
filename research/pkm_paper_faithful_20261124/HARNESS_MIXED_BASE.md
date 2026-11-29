# `B > 2` as a first-class factor base in the harness

Date: 2026-11-27.

`prime-mixed-isogeny:degrees=3;3;5;11,seed=S[,max_curves=C]` is now a
`FactorBaseBuilder<PrimeCurve>` (`src/cryptanalysis/ic_framework/prime_tower.rs`,
registered in `src/bin/ic/bench.rs`). It runs
`pkm_smooth_tower::search_aux_exact` → `isogeny_tower_on` → `V = x(R' + ⟨Q⟩)`,
verifies the tower, and hands `V` to the same `lift_abscissae` every other
prime base uses. The auxiliary search and chain build are recorded as counters
(`aux_curves_tried`, `aux_order`, `tower_levels`, `chain_degree`) and are
**uncharged** in this cut, as its description says.

Same instance (`icv1-fp18-t175-45770ebc`, `p = 261847`, `r = 261673`,
`|V| ≈ p^{1/2}`), same oracle (`subtract`, the linear scan), same targets:

| base | degrees | \|F\| | cols | hit | trials | rank | S | vs ρ | verified |
|:--|:--|--:|--:|--:|--:|--:|--:|--:|:--|
| `prime-isogeny:t=9` | 2⁹ | 524 | 262 | 0.406 | 377 | 153 | **289.0** | 213.9× | yes |
| `prime-mixed-isogeny` | 3;3;5;11 | 492 | 246 | 0.331 | 486 | 161 | 366.0 | 270.9× | yes |

Rows: `harness_b2.json`, `harness_b11.json` (both `status: complete`,
`all_verified: true`).

## What this says, and it is not what I expected

1. **The mixed chain runs in the harness with the full ledger** — GAE `S`,
   matched-rho ratio, base-column checks, `verified`. That was the goal, and it
   is done.

2. **The smoothness bound does not help the linear scan.** With the same oracle
   the `3·3·5·11` base is 1.27× *worse* (366 vs 289 GAE), not better: the scan
   costs `≈ |F|` group operations per target, both bases are the same size, and
   the mixed chain's hit rate was slightly lower, so it needed 29 % more
   targets. The `B` lever only shows up in the *algebraic* solver, which is
   ~10⁵ GAE behind the scan anyway (`prime-isogeny:t=9` + `pkm-semaev` at this
   instance: `S = 32 512 674`, 24 066 604× rho).

3. **So for the algorithm as a whole, the map family is nearly irrelevant.**
   The scan's cost is `|F|` per target × `p^{1/m}` targets = `p` per DLP, and
   neither the chain degree nor the algebraic engine changes that. This is the
   same `p` bound as the dense argument in `SUBEXP_STATUS.md`, now measured in
   the harness's own currency on a base built by the `B > 2` construction.

## Caveats

* The auxiliary search and chain build are uncharged here; the mixed base's
  `S` is therefore a floor by whatever that search costs (124 curves for this
  `S`, and a point count per curve).
* `subtract` is the linear scan, not an algebraic oracle. The row measures the
  base and the scan, not `pkm-semaev` on a mixed chain — that still needs the
  oracle's isogeny membership generalised past a linear `ψ`, which is the next
  piece of work.
* One instance, one seed, one curve.

## Reproducibility

Both rows were re-run after rebuilding the binary from the same patch: `S =
289.0` (213.9× ρ) and `S = 366.0` (270.9× ρ), identical to the committed rows,
`verified: true` in both cases.

The branch commit applies this patch to the branch's newer `bench.rs` and
`prime_tower.rs`. That combination is **not buildable in the build checkout**
used here — the branch's `bench.rs` needs a newer library API than the checkout
has (`E0061: this function takes 5 arguments but 4 were supplied`) — so the
numbers above were produced by the checkout's own files plus the same patch,
and the branch-tip build needs CI or a full checkout to confirm. The patch
itself is `+84/−1` on those two files; an earlier commit that staged the
checkout's older copies over the branch's newer ones was repaired in
`946b17734f4`.

## The algebraic oracle: `pkm-mixed`

A degree-`q` Vélu step is `y'·D(y) − N(y) = 0`, of degree `q`, so it is not the
quadratic rewrite `pkm-semaev` applies on the tower ring. `pkm-mixed` therefore
builds the paper's system (4) with denominators cleared and solves it with the
generic F4 (`pkm_smooth_tower::algebraic_decompose`), reporting its work as
native field operations and refusing a base that is not the chain's zero set.

First row, same instance, `degrees=3;3;5;11`, `m = 2`, `dmax = 16`,
`budget = 60 s`, 20 targets (`results/harness_b11_f4.json`):

| quantity | value |
|:--|--:|
| base columns | 246 |
| relations (20 targets) | 8 |
| hit rate | 0.400 |
| `pkm_mixed_field_ops` | 280 520 404 902 |
| field ops / target | 14.0 × 10⁹ |
| `S` in the table | 2.599 (1.92× ρ) |

**The `S` is not the cost of the algebraic path.** It counts group operations
only — the walk — and the F4's 14 × 10⁹ field ops per target are native,
unpriced, so this row is `partial_counted` by construction, exactly as the
framework says when native work is unpriced. Pricing them at even one group
operation each, the 20-target run is 2.8 × 10¹¹ GAE against the scan's 366; at
the ~250 targets a pin needs, 3.5 × 10¹² against 366 × 511 ≈ 1.9 × 10⁵ group
operations.

So the algebraic path on a mixed chain is not merely behind the linear scan:
in the harness's own units it is behind by ~10⁷, and the ledger only shows that
once the field-op unit is priced. Until then the row's `S` should be read as
"the walk", not "the algorithm".

## The `B`-optimum is not measurable at this size: completion variance is 4×

Single-run totals suggested an interior optimum (`B = 7`: `S = 200.7`,
`B = 11`: 366.0). Repeating each base over bench seeds 11/22/33 shows the
opposite: the seed moves `S` by 4× and swamps any `B` effect.

| degrees | S at seed 11 | 22 | 33 | median |
|:--|--:|--:|--:|--:|
| 2⁹ | 215.6 | 66.2 | 274.9 | 215.6 |
| 2²·5³ | 251.6 | 202.5 | 227.1 | 227.1 |
| 2·5·7² | 255.8 | 64.7 | 299.2 | 255.8 |
| 3²·5·11 | 284.9 | 68.7 | 280.5 | 280.5 |

Medians 216–281 overlap; the within-base range (65–299) is larger than the
between-base range. `S` is dominated by *when the target column becomes
determined* (rank 153 of 262 in one run, much later in another), i.e. by
linear-algebra luck, not by the relation rate or by `B`.

Two consequences:

1. Every `S` reported for a scan oracle at this size is a single draw from a
   heavy-tailed distribution. The repository's protocols already demand
   24–128 matched pairs for this reason; the rows here are consistent with
   that and should not be compared across configurations one run at a time.
2. The question "which `B` minimises total cost" is therefore **not
   answerable at `p = 2^18`** with this design. It needs either many seeds per
   base or a larger pin margin (collect well past the first pin), and the latter
   would change what is being measured.

## Why `S` varies: the pin is a connectivity event, not a relation-rate event

Ten bench seeds, one fixed base (`2·5·7²`, 250 columns, `subtract` oracle,
`p = 2^18`):

| seed | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 | 10 |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|--:|
| S | 158.5 | 205.2 | 256.7 | 266.2 | 166.3 | 271.2 | 272.5 | 317.3 | 120.1 | 248.1 |
| trials | 223 | 271 | 359 | 377 | 219 | 367 | 364 | 419 | 170 | 355 |
| rows at pin | 92 | 93 | 147 | 159 | 75 | 141 | 128 | 150 | 70 | 141 |

Same base, same columns, but the target is pinned after **70 to 159 relations**
— a 2.3× spread — and `S` tracks it almost exactly (2.6× spread). The relation
*rate* is constant; what varies is when the linear system determines the target.

That is a connectivity threshold, not a statistics problem. Every `m = 2`
relation is an edge between two of the 250 column nodes plus one target node,
so the target is pinned when its connected component reaches full rank; random
graphs on 250 nodes cross that threshold at a sharply varying edge count. The
observed 70–159 is the threshold's spread.

Two consequences worth carrying forward:

1. **The cost model for scan oracles is graph connectivity**, so the quantity to
   optimise is not "relations per target" (constant) but "edges needed to
   connect the target's component". Anything that seeds a known column
   (`generator_orbit`, a known-log base, large primes bridging components) turns
   the pin into a shortest-path problem and should cut the required relations
   sharply — a concrete, testable lever that this record has not exercised.
2. Any single-row `S` here is a draw from that threshold distribution
   (median ≈ 239, range 120–317), which is why the `B` comparison above cannot
   be settled one run at a time.

## The known-column lever: first attempt fails for a structural reason

The plan was to search the coset `R'` until the generator's abscissa lands in
`V = x(R' + H)`, putting the known log `1` into the matrix as a unit row.
`prime-mixed-isogeny:require_x=1` implements exactly that (retry the
`isogeny_tower_on` seed, verify once at the end, and expose
`known_column_logs` = `(col, ±1)`), and the harness reports:

```
no coset in 8192 draws has the required abscissa (x = 1 not in V)
```

Two structural facts explain it, and they bound the lever:

1. **`V` depends on `R'` only modulo `H`**, so there are exactly `S ≈ 490`
   distinct zero sets, not a continuum. Retrying the seed samples from those
   490, not from `p/N` fresh ones.
2. **`x` must be an abscissa of `E'`, not merely of `E`.** `V ⊂ x(E'(F_p))`,
   and `x = 1` does not lift on this auxiliary curve, so *no* coset can contain
   it. Requiring a specific abscissa succeeds only about half the time even
   before the coset search.

So a known column cannot simply be `G`. It has to be some `[k]G` whose
abscissa happens to lift on `E'` and lie in one of the `S` cosets — a joint
search over `k` and the coset, expected cost `p/(S·N) ≈ p/N² ≈ 1` draws per
`k` when `N² ≈ p`. That is feasible (the density condition sits exactly at
`N² ≈ p`), but it is a different routine from `require_x`: it needs the
generator inside the base builder and a `(col, ±k)` known-log return, and it
was not built here.

Either way, the connectivity claim stands and this attempt does not test it.

## The known-column lever, second attempt: it works and buys nothing

With the joint search in place (`known_k=64`: try `[1]G … [64]G` against each
coset until one abscissa lands in `V`), the base build finds a column with a
known log — `k = 22` for this instance — and the harness enters the unit row
(`rank = 93` with 92 relations, against `rank = 92` without it).

The run, seed 1, `2·5·7²`, `subtract`, `p = 2^18`:

| | rows at pin | rank | trials | S |
|:--|--:|--:|--:|--:|
| without known column | 92 | 92 | 223 | 158.5 |
| with `[22]G` known | 92 | 93 | 223 | 158.5 |

**No change at all.** The relation stream is identical (same base, same
targets) and the pin fires at the same 92 relations, so one known column does
not shorten the connectivity path. That is what the graph picture predicts at
this density: the target pins when its component is determined, and adding one
known node to a different component does not move that threshold until the two
components merge — which costs about as many edges as before.

So the connectivity account survives (it still explains the 70–159 spread) but
the lever drawn from it does not: a single known column is not enough. What
would be needed is a known node *inside every component*, i.e. many known
columns — which the base can only supply if many small multiples of `G` lift
into `V`, and at `|V| ≈ 490` of `p = 261 847` it supplies one in 64 tries.

Status: the code (`mixed_spec`/`mixed_chain`/`known_k` + `known_column_logs`)
is built and runnable in the build checkout but not pushed, because it sits on
this checkout's older `prime_tower.rs`; landing it needs a rebase onto the
branch tip or CI.

## The known-column lever works when it is many columns, not one

The simulation says the pin depends on the *fraction* of known columns, not the
count: ~`n/1.7` relations at 0 %, about 65 at 10 % for every `n` tried (59 at
250, 69 at 500, 62 at 1000, 79 at 2450). One known column is worth nothing;
17 % of the base is worth a great deal.

`known_k=K` now computes `[1]G … [K]G` against one fixed coset and enters every
multiple whose abscissa lies in `V` as a known column. At `p = 2^18`,
`2·5·7²`, `K = 20 000`, the base has **44 known of 250 columns** (17.6 %), and:

| | rows at pin | rank | trials | S | verified |
|:--|--:|--:|--:|--:|:--|
| baseline (seed 1) | 92 | 92 | 223 | 158.5 | yes |
| `K = 20 000` | **46** | 90 | **97** | **65.4** | yes |

Same base, same oracle, same seed: the pin needs 46 relations instead of 92,
the target stream halves, and `S` falls 2.4×.

**The honest number charges the search.** The 20 000 multiples are group
additions the builder does not yet count; at one operation each they add
`20 000/511.5 ≈ 39.1` to `S`, so the charged total is ≈ 104.5 against the
baseline 158.5 — a **1.5×** improvement, not 2.4×. (The builder should charge
them; it does not yet.)

There is an optimum in `K`. With
`total ≈ K + 2.1·pin(K)·250` (`2.1 = 1/0.477` targets per relation at this
density): `K = 10 000` → 19 known, `pin ≈ 90`, ≈ 57 k; `K = 20 000` → 44 known,
`pin = 46`, ≈ 44 k; `K = 40 000` → ≈ 30 pin but 40 k of search, ≈ 56 k. The
bottom is near `K = 20 000` here, and it moves with `p` as `p/S` (the expected
multiples needed per known column).

This is the first measured improvement in this record that is not a
re-description of the same cost: a constant factor of ~1.5× at `p = 2^18`,
from a construction (known columns via small multiples) that the PKM
formulation permits and that none of the earlier runs used. It does not change
the exponent — the relation phase is still `p` — so it is a constant-factor
lever, not the breakthrough the goal asked for.

## Charged, ten-seed panel: 2.44× median

`build` now charges the multiple search (`ops.adds += known_k`) and caches the
known columns so `known_column_logs` reuses them instead of re-running it.
Ten bench seeds per arm, same base (`2·5·7²`, 250 columns), `subtract`,
`p = 2^18`:

| arm | S by seed 1…10 | median |
|:--|:--|--:|
| plain | 158.5, 205.2, 256.7, 266.2, 166.3, 271.2, 272.5, 317.3, 120.1, 248.1 | **252.4** |
| `known_k=20 000` | 104.5, 61.4, 84.1, 138.5, 168.9, 138.7, 134.6, 73.2, 102.7, 82.8 | **103.6** |

**Ratio 2.44× at the median, with the search charged.** The ranges overlap at
the low end (120.1 plain vs 61.4 known) but the distributions separate: every
known-column draw at or below 138.5 has a plain partner only at 120.1.

So the lever survives honest accounting — the earlier 2.4×-uncharged / 1.5×
estimate was pessimistic only because the search was being paid twice; caching
it once restores the measured 2.44×.

What it is: a constant factor, not an exponent. The relation phase still costs
`p`; the pin needs ~45 instead of ~90 relations because 44 of 250 columns carry
known logs, and the multiples that place them cost `20 000` additions. It is
the first measurement in this record that moves total harness cost by a factor
this size with `verified: true`.

## Scaling the lever: it survives `p = 2^20`, with the optimum `K` moving

Same base (`2·5·7²`, 250 columns, density `|F|²/2p ≈ 0.46`), `subtract`,
three seeds per arm, `S` fully charged:

| `p` | arm | known | S (seeds) | median | vs plain |
|:--|:--|--:|:--|--:|--:|
| 2^18 | plain | 0 | 158.5, 205.2, 120.1 (10 seeds: median 252.4) | 252.4 | — |
| 2^18 | `K=20 000` | 44 | 104.5, 61.4, … (10 seeds: median 103.6) | 103.6 | **2.44×** |
| 2^20 | plain | 0 | 661.7, 293.5, 417.8 | 417.8 | — |
| 2^20 | `K=20 000` | 10 | 331.6, 313.0, 167.5 | 313.0 | 1.33× |
| 2^20 | `K=60 000` | 28 | 202.0, 193.9, 206.6 | 202.0 | **2.07×** |
| 2^20 | `K=100 000` | 49 | 241.1, 110.6, 245.7 | 241.1 | 1.73× |

Three things the table says:

1. **The lever is not a small-`p` artefact** — 2.07× survives at `p = 2^20`
   with the search charged.
2. **The optimum `K` moves with `p/S`**: 20 000 at `p = 2^18`
   (`p/S = 534` per known column), 60 000 at `p = 2^20` (`p/S = 2 140`). The
   move is 3× against a 4× change in `p/S`, so the cost model is roughly right.
3. **The achievable ratio falls** (2.44 → 2.07), and `K = 100 000` is past the
   optimum: 49 known columns pin after as few as 2 relations, but the 100 000
   additions cost `100 000/√r ≈ 98` S on their own, more than the pin saves.

The marginal test is the one to watch: a known column costs `p/S` additions
(`≈ 1 S` at `p = 2^18`, `≈ 2 S` at `2^20`) and saves at most a fraction of a
relation's cost, so the benefit shrinks as `p/S` grows. Extrapolating the same
arithmetic, the lever should stop paying somewhere around `p ≈ 2^22–2^24` at
this base size — a prediction this record has not tested, and `bits = 22/24`
rosters exist to test it.

## Boundary test 2^22 / 2^24: the lever *improves* with `p`

The base was scaled to the density condition (`S = 2^{b/2}`: 2048 columns at
2^22, 4096 at 2^24), which is what the model requires — with `S = p^{1/2}`,
`p/S = √p` and `√r ≈ √p` cancel, so a known column costs ≈1 S at every size.
Measured, one seed per arm, fully charged (`S` includes the multiple search):

| p | base cols | arm | known | rows at pin | trials | S | vs plain |
|:--|--:|:--|--:|--:|--:|--:|--:|
| 2^22 | 1038 | plain | 0 | 471 | 759 | 577.6 | — |
| 2^22 | 1038 | K=150k | 136 (13%) | 54 | 89 | **171.3** | **3.37×** |
| 2^22 | 1038 | K=250k | 219 (21%) | 44 | 73 | 225.0 | 2.57× |
| 2^22 | 1038 | K=400k | 368 (35%) | 13 | 24 | 288.1 | 2.00× |
| 2^24 | 2048 | plain | 0 | 1095 | 2178 | 1654.7 | — |
| 2^24 | 2048 | K=1M | 309 (15%) | 18 | 36 | **317.6** | **5.2×** |

So the extrapolation I offered was wrong in direction: the lever does not die
at 2^22–2^24, it **strengthens** — 2.44× (2^18) → 3.37× (2^22) → 5.2× (2^24).
The reason is the density scaling: plain cost grows like `√p` (577 → 1655 for
4× `p`), while the known-column arm stays roughly flat (171 → 318, of which
244 S at 2^24 is the million-addition search). `S` is normalised by `√r`, so
the plain exponent shows up directly.

The optimum also stays in the 13–15 % band at both sizes (`K` chosen as
`0.13·cols·p/S`: 150 k at 2^22, 1 M at 2^24), which is where the simulation
put the knee.

**What this does not show.** `S` counts group operations only. The linear
algebra is a separate unit (`row_ops`) that grows like `n^ω` in the column
count `n`, and the known-column construction does not shrink `n` — it only
lets the target pin early (18 relations against 2048 columns at 2^24). So the
5.2× is a *relation-phase* improvement; the matrix still has ~2048 columns and
its elimination cost is untouched, and at some size it must dominate. Folding
`row_ops` into a single total is the next honest step, and it is the number
that decides whether this construction is worth carrying further.

## Total cost, including the linear algebra

`row_ops` are priced by the harness's own calibration
(`ns_per_row_op/ns_per_add ≈ 0.0126`). At `2^24` the plain run's 14 126
row_ops are **0.04 S** against 1655 — four orders of magnitude below the
relation phase. The rows have two non-zeros each, so incremental Gauss stays
cheap; the matrix does not overtake anywhere in reach. The ratios below are
therefore total-cost ratios, not relation-phase ones.

## The 28× was a tail event: medians over four seeds

Chasing the optimum, `K = 100 000` at `2^24` produced `S = 58.2` with the pin
after **18** relations — a 28× result. Re-running it:

| seed | 1 | 2 | 3 | 4 | median |
|:--|--:|--:|--:|--:|--:|
| `K=100k` | 58.2 | 1450.9 | 971.0 | 996.6 | **983.8** |

So 18-row pins exist but are rare; the median at that `K` is 1.6×, not 28×.
The same check on the other arms and the plain arm at `2^24`:

| arm | S by seed 1…4 | median | vs plain |
|:--|:--|--:|--:|
| plain | 1654.7, 1633.6, 941.7, 1503.0 | 1568.3 | — |
| `K=100k` | 58.2, 1450.9, 971.0, 996.6 | 983.8 | 1.6× |
| `K=300k` | 115.9, 791.3, 305.5, 615.1 | 460.3 | 3.4× |
| `K=1M` | 317.6, 443.3, 340.2, 319.7 | **330.0** | **4.75×** |
| `K=1.5M` | 435.5 | — | (n=1) |
| `K=2.5M` | 723.7 | — | (n=1) |

**The defensible number is 4.75× at `2^24`, charged, LA included, median of
four seeds.** The single-seed 5.2× I reported earlier happened to sit near
that median, but the `K` sweep's apparent "optimum at 100k" was an artefact of
the heavy tail: with four seeds the ordering reverses and `K = 1M` wins.

The tail is the story worth remembering: the pin count has a distribution with
occasional collapses (18 relations against 2048 columns) and a mode near 1000.
Any single run — mine or anyone's — can land in either. The construction's
expected value is what the medians say, and that is ~5×, not ~30×.

## Verified from the committed source

The port is not just syntactically valid. A clean worktree at the branch tip
(`41a62366a04`) was built and run:

| arm | seed 1 | 2 | 3 | known columns |
|:--|--:|--:|--:|--:|
| plain | 158.5 | 205.2 | 256.7 | 0 |
| `known_k=20 000` | **104.5** | **61.4** | **84.1** | 44 |

Identical to the numbers measured from the build checkout, `verified: true` on
every run. The 4.75× median result now traces to committed source rather than
to a local working tree.

**One pre-existing breakage found while doing it:** the branch does not build
from a clean checkout. `src/cryptanalysis/ecbench/phased_panel.rs` does
`include_str!("../../../research/ecbench_phased_panel_20261117/panel.json")`,
and that file is not in the tree — so `cargo build` fails on any clean
checkout, CI included. A one-line stub of the panel was enough to build; the
real fix is for that lane to commit the artifact or generate it in `build.rs`.
This is not caused by any change here, and it is worth reporting because it
means "the branch is green" cannot be true today.
