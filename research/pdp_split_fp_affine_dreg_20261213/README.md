# Generator-homogenised Macaulay rank profile of the prime-field split encodings

> **Correction, 2026-12-13.** This study was filed as a measurement of the
> *affine* degree of regularity. The review of PR #8118 showed that the
> instrument measures the **generator-homogenised** ideal `J = (g_i^h)`, not
> its `h`-saturation, and the claim is correct: under `k[x]_{≤D} → k[x,h]_D`,
> `f ↦ h^D f(x/h)`, a row `m·g` maps to `h^(D − deg m − deg g)·m·g^h`, so the
> rows span exactly `J_D`. Checked here against `I = (x, xy − 1)`, the whole
> ring, whose filtered function is zero in every degree while the routine
> returns `1, 2, 2, …`. Every claim below that this profile ignores infinity,
> or equals an affine or saturated regularity, is withdrawn; the measured
> degrees describe the **presentation**, not the ideal. `PROTOCOL.md`
> amendment A2 records the correction and its consequences, the instrument and
> its documentation are renamed, and the case is now a unit test. No raw datum
> changed.

Pinned goal (docs/ACTIVE.md, 2026-12-09): the point-splitting encoding for
prime fields whose degree of regularity equals its first fall degree, and which
minimises it.

PR #8026 (`research/pdp_split_fp_dreg_fb_scaling_20261212`) established that
the split plans have **no leading-form degree of regularity** — their leading
ideal is positive-dimensional — and that homogenising the generators keeps a
component at infinity, so neither reading gives the quantity the goal asks to
minimise. This study measures the profile of the whole generators, so that
lower-degree terms count:

> `HF^a(D) = dim_k ( k[x]_{≤D} / span_k { m·g : g a generator, deg m + deg g ≤ D } )`.

That span is `J_D` for `J = (g_i^h)`, so the value is `H_{S/J}(D)`: a property
of this presentation, not of the ideal. Where it reaches the number of
solutions over the algebraic closure with multiplicity, the degree from which
it does so is the degree at which a degree-bounded solver working with these
generators, and no saturation step, has everything they give. A cell counts
only where the value is **certified** against an independently counted
solution set, and a system whose homogenised generators share a zero on
`h = 0` can never be certified at all.

Development check in a cloud container (no isolated host, no AWS identity):
every number is `[pcc:unverified]`. Protocol `PROTOCOL.md`, frozen before the
first data point, with amendment A1. Instrument
`ffd_fp::affine_hilbert_at_degree` (new, unit-tested in its module and by the
driver's `--self-test`), driver `src/bin/pdp_split_affine_dreg.rs`, independent
closure count `closure_count.py`. Curve `y² = x³ + 3x + 5` over `F_1009`.

## 1. The unsplit presentation certifies exactly at its Macaulay bound

`[3]`, membership of degree `|FB|` on each of three summand unknowns, one
`S_4` link of degree 12. Two instances per size, one polytope-matched null per
cell. `[pcc:unverified]`

| `|FB|` | Macaulay bound | target | solutions (enumerated) | certification degree of the presentation | bound − measured |
|---:|---:|---|---:|---:|---:|
| 3 | 18 | planted (inst 0) | 7 | **16** | 2 |
| 3 | 18 | planted (inst 1) | 3 | **17** | 1 |
| 3 | 18 | random | 0 | **18** | 0 |
| 4 | 21 | planted (inst 0) | 10 | **19** | 2 |
| 4 | 21 | planted (inst 1) | 3 | **20** | 1 |
| 4 | 21 | random | 0 | **21** | 0 |
| 5 | 24 | planted | 6 | **23** | 1 |
| 5 | 24 | random | 0 | **24** | 0 |
| 6 | 27 | planted | 6 | **26** | 1 |
| 6 | 27 | random (decomposable) | 6 | **26** | 1 |
| 6 | 27 | null arms | — | **27** (reach zero) | 0 |

Readings:

- **A refusal certifies exactly at the Macaulay bound.** Where the target has no
  decomposition the profile reaches zero precisely at `Σ(d_i − 1) + 1`
  (`3(|FB| − 1) + 11 + 1`), never earlier: 18, 21, 24, 27 at
  `|FB| = 3, 4, 5, 6`, in the random arms and in every polytope-matched null.
  At `|FB| = 6` the random target turned out to be decomposable (`|FB|^3 = 216`
  triples against `p = 1009`), so there the bound is read off the nulls.
- **A decomposition certifies one or two degrees earlier**, and the more
  solutions the earlier: three solutions give `bound − 1`, six to ten give
  `bound − 2`.
- **The profile is palindromic until the solutions separate it from the null.**
  At `|FB| = 3` every arm runs `1, 4, 10, 17, 23, 26, 27, 27, 27, 27, 27, 27,
  26, 23, 17, 10, …`, the Hilbert function of the membership-only ideal, whose
  quotient is `|FB|^3 = 27`; the system arm then stops at its solution count
  while the null continues to zero. **The degree at which the system departs
  from its null is the certification degree**, and the gap between them is the
  solution count.
- **The measurement reproduces exactly.** The `|FB| = 6` cell was run twice
  from the same seed, to degree 26 and to degree 29, and the two profiles agree
  value for value, which is this study's determinism check.
- The link enters the span only at degree 12, so everything below that degree
  is the membership ideal alone — the pre-entry plateau that amendment A1
  removed from the stop rule.

## 2. The split presentation can never certify, for a structural reason

`[2,1]`, the split at m = 3: the `S_4` link of degree 12 is replaced by two
`S_3` links of degree 4 through one auxiliary abscissa, four unknowns in place
of three. At `|FB| = 3` this runs on **the same planted target** (`x_R = 732`)
as the unsplit cell of §1, so the two are directly comparable.
`[pcc:unverified]`

| plan | vars | generator degrees | Macaulay bound | limit (exact) | profile from degree 10 | certification |
|---|---:|---|---:|---:|---|---|
| `[3]` unsplit | 3 | `12,3,3,3` | 18 | 7 | falls 10 → 7 | **degree 16** |
| `[2,1]` split | 4 | `4,4,3,3,3` | 13 | **9** | flat at 38 through degree 17 | **impossible** |
| `[2,1]` split, null | 4 | same support | 13 | — | flat at 26 through degree 17 | impossible |
| `[2,1]` split, random target | 4 | `4,4,3,3,3` | 13 | 0 | flat at 27 through degree 17 | **impossible** |
| `[2,1]` split, instance 1 | 4 | `4,4,3,3,3` | 13 | 3 | flat at 30 through degree 17 | **impossible** |

- **The split system is stuck 29 above its limit for eight consecutive
  degrees**, and the second instance is stuck 27 above its limit of 3 over the
  same range, so the effect is not one factor base. Its profile is `1, 5, 15, 32, 53, 71, 78, 71, 55, 39, 38, 38, 38,
  38, 38, 38, 38, 38`: it turns over at degree 6 and then stops moving from
  degree 10 to the censoring degree 17, four degrees past its own Macaulay
  bound of 13.
- **The limit is 9, computed exactly and independently.** The membership ideal
  is radical with `|FB|^3 = 27` distinct points, so the quotient splits by the
  Chinese remainder theorem and its dimension is `Σ deg gcd(g_0, g_1)` over
  those points, where `g_0, g_1` are the two links written as quadratics in the
  auxiliary. `closure_count.py` reimplements `S_3` from its closed form and
  computes 9, which the driver's `F_p` enumeration meets exactly, so all nine
  solutions are rational and nothing is hidden in an extension.
  The same script finds 7 of 27 summand triples admitting a common auxiliary —
  exactly the solution count of the unsplit plan on that target, which is the
  consistency check between the two encodings: eliminating the auxiliary by
  resultant turns the split chain into the unsplit link.
- **The null is stuck too**, at 26, and the random target at 27. In the unsplit
  plan every null fell to zero at the Macaulay bound; here no arm reaches its
  limit at all. This is the affine shadow of the obstruction PR #8026 found at
  infinity: splitting buys lower generator degrees and pays for them in the
  degree at which a degree-bounded solver can use them.
- **Why no split cell can certify.** At `[0:0:0:1:0]` in
  `(x_1, x_2, x_3, u, h)` every membership top form and both link top forms
  vanish, so the homogenised generators share a zero on `h = 0`. Multiplying
  affine representatives of the quotient by `h` keeps them independent and
  makes them all vanish there, while `u^D` does not, so
  `H_{S/J}(D) ≥ length(R/I) + 1` for every large `D` (review of PR #8118; at
  `|FB| = 3` from `D = 8`). The plateau is that permanent gap, not a lower
  bound on any regularity, and the earlier reading of these cells as
  "> 17 degrees" is withdrawn.
- **The matched comparison this study set out to make is therefore not made
  here.** The unsplit presentation certifies at 16; the split presentation
  cannot certify in this instrument at all, so the two numbers are not
  comparable. Ranking the encodings needs the saturation `(J : h^∞)` or a
  Gröbner basis. The review's Lagrange-idempotent argument bounds the true
  saturated regularity by `3(|FB| − 1)` unsplit and `3(|FB| − 1) + 1` split,
  that is 6 and 7 at `|FB| = 3`: on the ideal-theoretic side the two encodings
  are within one degree of each other, and both are far below the 16 to 21
  this presentation needs.

## 3. The finest m = 4 plan is out of the dense instrument's reach

`[2,1,1]`, the finest split at m = 4: six unknowns, three `S_3` links of
degree 4 and four membership polynomials of degree `|FB|`. At `|FB| = 3`
(`rows_m4_fb3.jsonl`) the dense routine was censored by the budget at degree
10, after 685 s, with 18 564 columns ahead of it at degree 12.
`[pcc:unverified]`

| `|FB|` | Macaulay bound | target | solutions | profile to degree 10 | last value | verdict |
|---:|---:|---|---:|---|---:|---|
| 3 | 18 | planted | 36 | `1, 7, 28, 80, 179, 329, 510, 678, 780, 781, 690` | 690 | censored at degree 10 |
| 3 | 18 | random | 0 | `1, 7, 28, 80, 179, 329, 510, 678, 780, 781, 690` | 690 | censored at degree 10 |

Two readings, both negative for this encoding:

- **The two target classes have the same rank profile through degree 10.** The
  planted and the random profile agree digit for digit. That is a statement
  about this scalar statistic only: the row spaces differ, and a solver that
  reads them, rather than their rank, is not covered by it. The unsplit plan at the same factor-base size separates them at
  degree 16 and finishes at 18.
- The value at the last completed degree, 690, is 19 times the planted cell's
  limit of 36, and the profile has only just turned over (781 at degree 9), so
  this presentation had not begun to approach its limit by degree 10. It also
  has the split plans' zero at infinity — at `[0:0:0:0:1:0:0]` in
  `(x_1,…,x_4, u, v, h)` every membership top form vanishes and the only
  surviving link top form is `u²v²`, which vanishes there too — so by §2 it
  could not certify however far it ran. Nothing is claimed about any
  regularity of the ideal.

## 4. What this says about the pinned goal

The goal asks for the encoding whose degree of regularity equals its first
fall degree and which minimises it. On the measured object this study can
reach, the answer so far runs against the hypothesis the split programme was
built on:

1. **The unsplit presentation is well behaved and its cost is its Macaulay
   bound.** For `[3]` the generator-homogenised profile reaches the solution
   count exactly at `Σ(d_i − 1) + 1` for a target with no decomposition and one
   or two degrees below it when decompositions exist, over `|FB| = 3, 4, 5, 6`.
   A solver that uses these generators without saturating pays that degree.
   This is not a lower bound for the encoding: the ideal's own saturated
   regularity is at most `3(|FB| − 1)`, so the gap between presentation and
   ideal is itself the first thing worth attacking.
2. **Splitting lowers the Macaulay bound and makes the presentation
   uncertifiable.** `[2,1]` cuts the bound from 18 to 13 at `|FB| = 3`, and its
   homogenised generators acquire a common zero at infinity, which pins the
   profile at least one above the affine length for ever. `[2,1,1]` has the
   same zero. So the split encodings cannot be ranked against the unsplit one
   by this instrument at all, and the ideal-theoretic bounds that *can* be
   compared differ by one degree (`3(|FB| − 1)` against `3(|FB| − 1) + 1`),
   which is a far smaller effect than the §3b semi-regular table predicted.
3. **No first fall degree appears, in any arm.** As in PR #8026 and as the
   corpus records for summation systems, there is no fall to equate with a
   degree of regularity. The goal's equality condition is not met by any
   encoding measured here, and this study gives no reason to expect it from a
   finer split.

The lever this leaves is not the split structure but the generator degrees
themselves: the unsplit bound is `3(|FB| − 1) + 12`, whose `|FB|`-dependence
comes from the membership polynomials and whose constant 12 comes from the
`S_4` link. An encoding that lowers either without adding unknowns whose
auxiliaries stall the solver is the thing to look for. Constraining the
auxiliary to the factor base (`research/pdp_split_fp_dreg_20261209` §3d) is one
such move, and it is the one whose coverage was measured at 0–14 %, so it
trades the degree against the yield; measuring it against its coverage on the
same instance is a natural next step, but only with an instrument that
saturates — `(J : h^∞)` or a Gröbner basis — since the auxiliary membership
does not remove the zero at infinity that defeats the fixed-generator profile.

## 5. Corrections

Dated 2026-12-13, after the review of PR #8118 head `423ca4e7`. The original
sentences, what was wrong, and the replacements:

| original | wrong because | replacement |
|---|---|---|
| "This study measures the **affine** Hilbert function, which is the Hilbert function of the `h`-saturated homogenisation and therefore ignores infinity" | the rows span `J_D` for the generator-homogenised `J`, not `(J : h^∞)_D`; checked against `I = (x, xy − 1)`, where the filtered function is zero and the routine returns `1, 2, 2, …` | the profile is of the generator-homogenised ideal and says nothing about infinity being removed (header, §intro, instrument docs, amendment A2) |
| "the affine index of regularity of the degree-bounded solver" | names a property of the ideal for a number that depends on the presentation | "certification degree of the presentation" (§1, §2 tables) |
| "the split plan needs a strictly higher degree … **> 17** (censored)" | the criterion is unreachable for the split presentation, so a censored cell is not evidence of a larger regularity | "the split presentation can never certify, for a structural reason" (§2) |
| "no encoding of the same generator degrees can do better than its own bound" | not a general lower bound | removed; the gap between presentation and ideal is named as the thing to attack (§4) |
| "the degree-bounded solver cannot yet tell a target with 36 decompositions from one with none" | true of this scalar rank statistic only; the row spaces differ | restricted to the rank statistic (§3) |

The measurements themselves are unchanged: every row, log, digest and the
enumerated and gcd-computed limits stand as recorded.

## 5a. Scope

One toy prime, one curve, factor bases of 3 to 6 abscissae, dense `u64`
elimination. No cost is measured here and nothing is claimed about `F_p`-rational
decomposition yield, relation throughput or any end-to-end comparison. "Affine
index of regularity" is the degree at which a degree-bounded linear-algebra
solver has the ideal's full information, not the F4 solving degree of a
particular implementation, and not a first fall degree: the corpus records the
first-fall heuristic as obstructed on summation systems, and this study does
not revive it.

## Sources checked

`research-kb` MCP and its `scripts/research-kb` fallback are unavailable in
this container (no executable, server not connected), so the prior-art check
was a repository search: `research/pdp_split_fp_dreg_fb_scaling_20261212/README.md`
(the leading-form and homogenised readings and their obstruction),
`research/pdp_split_fp_dreg_20261209/README.md` §3b–3d (the predicted `d_reg`
table this study replaces with a measurement),
`src/cryptanalysis/ffd_fp.rs` (the dense Macaulay instrument and the
`experiments/EXP-ALPF-002` correction it records),
`src/cryptanalysis/pdp_split_fp.rs` (the systems, `S_3` in closed form, the
numeric resultant), `research/notes/index-calculus/RESEARCH_INDEX_CALCULUS_FACTOR_BASE.md`
§3.2–3.3 (the degree of regularity of the affine Semaev ideal as the
controlling invariant over `F_p`, and the Yokoyama bound).
