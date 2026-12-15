# Membership-system rank profiles at |FB| = 8, 12 and 16

Pinned goal (docs/ACTIVE.md, 2026-12-09): the point-splitting encoding whose
degree of regularity equals its first fall degree, and which minimises it.
This study extends `research/pdp_split_fp_dreg_20261209` section 3c, which
profiled the prime-field membership systems to degree 16 only, below the
predicted degree of regularity (20–29) at `|FB| = 12` and `16`.

Development check in a cloud container (no isolated host, no AWS identity):
every number below is `[pcc:unverified]`.  Protocol: `PROTOCOL.md` (frozen
at commit `7aa30ae1ce`, amendment A1 after the `|FB| = 8` control).  Driver:
`src/bin/pdp_split_fb_profile.rs`; instrument `ffd_fp::hilbert_at_degree`
unchanged.  Raw rows: `rows_*.jsonl`; summary `results.tsv` and figure
`hilbert_profiles.svg` from `analyze.py`.  Curve `y² = x³ + 3x + 5` over
`F_1009`, two factor bases per size, target abscissa outside the factor base,
two polytope-matched nulls per cell.

## 1. Result table (leading-form profiles, m = 3)

Every cell below is identical across the system arm, both nulls and both
factor bases: the leading-form Hilbert function of these systems depends on
the monomial support only, not on the coefficients or the instance.  So the
rows are an exact computation on the support, not a statistical comparison,
and the "instance replicates" carry no spread (they are not a same-workload
A/A arm).

| `|FB|` | plan | vars | leading degrees | Macaulay bound | predicted `d_reg` (semi-regular) | rank deviation below prediction | first degree above prediction | extinction (measured `d_reg` of the leading forms) | plateau (provisional) |
|---:|---|---:|---|---:|---:|---|---:|---|---|
| 8 | `[3]` | 3 | `12,8,8,8` | 33 | 17 | none | 16 | **18** | — |
| 8 | `[2,1]` | 4 | `4,4,8,8,8` | 28 | 14 | none | 10 | none to 32 | 30 from degree 30 (`log_fb8_split_extended.txt`) |
| 12 | `[3]` | 3 | `12,12,12,12` | 45 | 23 | none | 20 | **26** | — |
| 12 | `[2,1]` | 4 | `4,4,12,12,12` | 40 | 20 | none | 14 | none to 27 | 46 from degree 25 |
| 16 | `[3]` | 3 | `12,16,16,16` | 57 | 29 | none | 24 | **34** | — |
| 16 | `[2,1]` | 4 | `4,4,16,16,16` | 52 | 26 | none | 18 | none to 35 | 62 from degree 33 |

Readings, in the protocol's fixed wording:

- **Q1 (first fall).** The rank-deviation indicator `hf(D) < hf_pred(D)` never
  fires, in any arm, through the predicted `d_reg` and beyond.  As the review
  of 2026-12-12 notes, this indicator is one-sided and vacuous once the
  prediction is truncated to zero; it is not an affine first-fall certificate
  (two polynomials with equal leading forms can cancel to a lower degree while
  their top forms show a Hilbert function *above* the series).  No claim of
  "first fall degree equals `d_reg`" is made from it.
- **Q1 (measured `d_reg`, unsplit).** For `[3]` the measured extinction degree
  is `2|FB| + 2` (18, 26, 34) against the semi-regular prediction (17, 23, 29).
  The prediction is below the measurement by 1, 3, 5: the leading forms
  (three pure powers and one degree-12 form in three variables) are not a
  semi-regular sequence, and their Hilbert function leaves the series at
  degree `|FB| + 8` in every case.
- **Q1 (measured `d_reg`, split).** For `[2,1]` there is no extinction degree.
  The leading forms vanish on the line `x_1 = x_2 = x_3 = 0`, `u` free (the top
  form of `S_3(x_1, x_2, u)` is `(x_1 − x_2)²u² − 2x_1x_2(x_1 + x_2)u + x_1²x_2²`
  and the top form of `S_3(u, x_3, x_R)` in `(u, x_3)` is `u²x_3²`; the
  membership top forms are `x_i^{|FB|}`), so the leading ideal is
  positive-dimensional and the Hilbert function settles at a positive value
  (30, 46, 62 = `4|FB| − 2`, observed over three degrees; provisional, since
  three equal values do not certify stabilisation).  The predicted `d_reg`
  (14, 20, 26) is a number for a semi-regular sequence that this system is
  not; the Hilbert function leaves the series at degree `|FB| + 2`.
- **Q2 (scaling).** Unsplit: measured `d_reg` grows by 8 per 4 factor-base
  points (slope 2 in `|FB|`), the prediction by 6 (slope 1.5); the gap widens.
  Split: undefined on leading forms (see §2).
- **Q3 (plan order).** The section 3b order (`[2,1]` below `[3]` on predicted
  `d_reg`) is not a measured order: the split plan has no leading-form `d_reg`
  to compare.  On the degree where the Hilbert function first leaves the
  series the order reverses (`|FB| + 2` for the split plan against `|FB| + 8`
  unsplit), but that degree is not a solving cost.

## 2. What this means for the pinned goal

The section 3b table of predicted degrees of regularity rests on a
semi-regularity assumption that fails for every split plan: splitting adds
auxiliary abscissae whose only constraints are links whose top forms vanish
when the summands vanish.  A "degree of regularity" of a split encoding
therefore has to be defined on an object that sees the lower-degree terms,
not on the leading forms:

- the index of regularity of the `h`-saturated homogenised ideal (the
  affine part), or
- the F4 solving degree on the affine system, which the earlier study
  measured directly (section 2: `[2,1,1]` reaching 7 at `|FB| = 8` against 16
  unsplit) and which already is the quantity the cost model uses.

Homogenising alone does not remove the obstruction: on `h = 0` the split
systems still have the auxiliary component (coordinate ring `k[u]` for
`[2,1]`, `k[u, v]/(u²v²)` for `[2,1,1]`, review of 2026-12-12), so an
unsaturated homogenised Hilbert function plateaus at an affine length plus
infinity multiplicities.  Section 3 reports the homogenised profiles with that
caveat.

## 3. Homogenised profiles

See `rows_fb8_homog.jsonl`, `rows_homog_unsplit.jsonl` (`--homogenise`;
prediction recomputed in `n + 1` variables, so the "predicted `d_reg` (affine
ring)" column of `results.tsv` is not the same-ring reference; the
"predicted zero degree (profiled ring)" column is).

| `|FB|` | plan | profiled ring | generator degrees | series zero degree (profiled ring) | rank deviation below | first degree above the series | extinction | last degree |
|---:|---|---|---|---:|---|---|---|---:|
| 8 | `[3]` | 4 vars (`x_1..x_3, h`) | `12,8,8,8` | 33 | none | none | **33** | 33 |
| 8 | `[2,1]` | 5 vars (`x_1..x_3, u, h`) | `4,4,8,8,8` | 28 | none | none through 19 | none | 19 (censored, 1 216 s) |
| 12 | `[3]` | 4 vars | `12,12,12,12` | 45 | none | none through 35 | none | 35 (censored, 1 454 s; the null row exists only in `log_homog_unsplit.txt`, identical through 35, its JSON row lost to the inode incident of amendment A1 §7) |

System and null agree exactly in every cell.

- Unsplit `[3]`: four homogeneous generators in four variables form a complete
  intersection with no projective zero, so the Hilbert function is the
  product `Π(1 + t + … + t^{d_i − 1})` exactly and vanishes from degree
  `Σ(d_i − 1) + 1 = 33`: the measured homogenised `d_reg` equals the Macaulay
  bound, not the affine-ring prediction 17 (which is the series of a
  different ring).  The affine system has no solution (the target is outside
  the factor base and `8³` triples against `p = 1009` make a solution
  unlikely), so this degree is the degree of a certificate of infeasibility,
  not of a decomposition.
- Split `[2,1]`: the homogenised generators stay *on* the five-variable
  series through degree 19, whereas their leading forms leave the
  four-variable series at degree 10.  The series reaches zero at 28; the
  homogenised ideal cannot (the component at infinity, coordinate ring
  `k[u]`, keeps `hf ≥ 1`), so a deviation above the series must appear between
  degrees 20 and 28.  Where it appears is the degree at which the infinity
  component separates from the generic behaviour, and it was not reached by
  the dense routine within the budget.  Measuring it, and the affine length
  by `h`-saturation, is the next step; nothing about the affine solving
  degree is claimed from this cell.

## 4. `[2,1,1]` at |FB| = 12 and 16 (6 variables, censored)

One instance and one null per size (`rows_m4_split.jsonl`); the dense routine
was censored by the degree budget at degree 18 in both cells (386 s and
about 500 s for the degree-18 matrix of 33 649 columns), far below the
predicted `d_reg` of 27 and 35.

| `|FB|` | leading degrees | predicted `d_reg` | last degree | rank deviation below | first degree above the series | `hf − pred` at 17, 18 |
|---:|---|---:|---:|---|---:|---|
| 12 | `4,4,4,12,12,12,12` | 27 | 18 (censored) | none | 14 | 56, 122 |
| 16 | `4,4,4,16,16,16,16` | 35 | 18 (censored) | none | 18 | 0, 1 |

System and null agree exactly, as at `m = 3`.  The Hilbert function leaves the
series at `|FB| + 2`, the same degree as for `[2,1]`, and the same cone
argument applies with two free auxiliaries (`u`, `v`; the middle link's top
form `u²v²` is the only constraint left on `h = x_1 = … = x_4 = 0`), so no
leading-form `d_reg` exists for this plan either.  Beyond degree 18 the dense
instrument does not reach; a homogeneous Gröbner basis of the leading forms
(seven forms in six variables) would give the staircase directly and is the
instrument this cell needs.

## 5. Scope

Toy prime only; dense `u64` elimination; no cost is measured here, and nothing
here changes the earlier study's measured F4 solving degrees or E2E costs.
"Within the series through degree D" is a statement about the leading forms
or the homogenised generators of one system, not about the affine solving
degree; the review's symbolic counterexamples (`(x, y⁴)`; `x²`, `x² + y`) show
why neither the plateau nor the one-sided indicator certifies more.

## Sources checked

The `research-kb` MCP server and its `scripts/research-kb` fallback are not
reachable from this container (no executable, server not connected), so the
check was a repository search: `research/pdp_split_fp_dreg_20261209/README.md`
sections 3b–3c (`crypto:research/pdp_split_fp_dreg_20261209/README.md`),
`src/cryptanalysis/ffd_fp.rs` module notes (`experiments/EXP-ALPF-002`
instrument correction), `src/cryptanalysis/pdp_split_fp.rs` tests
`membership_first_fall_by_factor_base_size` (the section 3c run),
`research/notes/index-calculus/RESEARCH_INDEX_CALCULUS_FACTOR_BASE.md` §1
(Yokoyama bound).

## Corrections to earlier claims

`research/pdp_split_fp_dreg_20261209/README.md` §3c, "At `|FB| = 8` the split
arm's predicted `d_reg` is 14 and the profile runs to degree 16 without a fall:
the system is semi-regular *through* its predicted degree of regularity":
the measured Hilbert function is *above* the semi-regular series from degree
10 and never reaches zero (this study, §1); the system is not semi-regular, and
the leading-form profile has no `d_reg` to equate with a fall.  The
section 3b predicted `d_reg` values for split plans are predictions for a
property the systems lack.  Dated 2026-12-12; the earlier file is left as it
is and this note is the correction.
