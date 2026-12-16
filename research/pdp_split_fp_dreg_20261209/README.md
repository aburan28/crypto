# Prime-field split-PDP solving degree and first fall degree (2026-12-09)

**Status:** measurement in progress; everything here is `[pcc:unverified]`
(producer-run, no independent replay, no signed claim). Branch
`research/split-dreg-measure-20261209`, draft PR #7483.

**Question.** Does cutting the point-decomposition system into blocks joined by
auxiliary abscissae (*point splitting*) lower the F4 solving degree, or the
degree of regularity, against the unsplit `S_{m+1}` over a prime field? And is
the first fall degree the right invariant there?

**Instrument.** `src/cryptanalysis/pdp_split_fp.rs` (systems, slicing, gates)
and `src/cryptanalysis/ffd_fp.rs` (Macaulay rank profile against the
semi-regular Hilbert prediction, with a polytope-matched null). Both reuse the
repository's own `F4Report` fields; nothing is recomputed. Protocol:
[`PROTOCOL.md`](PROTOCOL.md).

## 1. Solving degree, `m = 3`

`p = 1009`, `a = 3`, `b = 5`, five seeds, identical `m − 1` linear slices per
instance, grevlex, `max_degree` raised to 20 to rule out censoring.

| plan | `solving_degree_max` | `solving_degree` | widest matrix | `field_ops` | truncated | projected `x`-sets |
|---|---:|---:|---:|---:|:--:|:--:|
| `[3]` unsplit `S_4` | **12** | 12 | 245 cols | 791 | no | identical, 5/5 |
| `[2,1]` split `S_3`-chain | **6** | 5 | 46 cols | 864 | no | identical, 5/5 |

Every solution of both arms lifted to `E(F_p)` and re-added to the target. The
split arm halves the solving degree and narrows the widest matrix 5.3×, at
about 9 % more `F_p` multiplications. **This is a degree and matrix-width
result, not a cost result.**

## 2. Solving degree, `m = 4`

Same curve, one instance, per-plan bounds so the reported degrees are not the
cap.

| plan | bound | vars | input degree | `solving_degree_max` | widest matrix | `field_ops` | solutions verified | truncated | extraction capped |
|---|---:|---:|---:|---:|---:|---:|---:|:--:|:--:|
| `[4]` unsplit `S_5` | 14 | 4 | 32 | — | — | — | — | **yes** | yes |
| `[3,1]` | 20 | 5 | 12 | 14 | 2179 | 183 321 | 3 | no | no |
| `[2,2]` | 20 | 5 | 12 | 14 | 208 | 8 862 | 3 | no | yes |
| `[2,1,1]` | 20 | 6 | 4 | **7** | 101 | 37 840 | 0 | no | yes |

- The unsplit `m = 4` arm is **not measurable at toy size** with this
  instrument: the sectioned `S_5` has total degree 32, so F4 forms no pair
  below that bound. Its row is reported as truncated, not as a degree.
- Among the split plans the finest split `[2,1,1]` has the **lowest** solving
  degree (7) and the **highest** operation count (37 840 against 8 862 for
  `[2,2]` at degree 14). The plan that minimises the degree is not the plan
  that minimises the work.
- Two arms report `extraction_capped`: the lexicographic solution extraction
  hit its branch cap, so their solution sets are not complete and their gate
  verdicts are not conclusive.

## 3. First fall degree

Macaulay rank profile of the leading forms against
`∏(1 − z^{d_i})/(1 − z)^n` truncated to its positive part, to degree 10, with a
polytope-matched null in every case.

| arm | sliced | unsliced | null |
|---|---|---|---|
| `[3]` unsplit | no fall, `hf = pred` throughout | no fall, `hf = pred` throughout | no fall |
| `[2,1]` split | no fall (`hf ≥ pred` from degree 6) | no fall, `hf = pred` exactly through degree 10 | no fall |

**No first fall occurs for either arm, and the null agrees.** Both systems
behave semi-regularly at these degrees, so the first fall degree does not
separate the arms here and is not reached as a `d_reg` proxy. This is
consistent with the repository's own position that the fall-degree machinery
does not port to `F_p` (`research/notes/index-calculus/RESEARCH_INDEX_CALCULUS_FACTOR_BASE.md`
§3.2–3.3) and that the first-fall heuristic is obstructed on summation systems
(`docs/ecdlp-hardness-corpus/WEAKNESSES.md`).

## 3a. Membership arm: the actual prime-field PDP system

The sliced systems above are nearly triangular, so they are the wrong object
for a `d_reg`-versus-first-fall question. This arm replaces the linear slices
with a factor-base membership polynomial `∏(x − a)` of degree `|FB|` on every
summand unknown, leaving the split chain's auxiliaries free over `F_p`. That is
the system whose degree the corpus bounds by `deg F = |FB|`.

`p = 1009`, `|FB| = 8`, target `x_R = fb[0]`, `max_degree = 16`:

| plan | vars | eqs | input degree | `solving_degree_max` | widest matrix | `field_ops` | solutions verified | truncated |
|---|---:|---:|---:|---:|---:|---:|---:|:--:|
| `[3]` unsplit | 3 | 4 | 12 | **16** | 504 cols | 7 764 319 | 22 | no |
| `[2,1]` split | 4 | 5 | 8 | **12** | 1 172 cols | 27 918 922 | 29 | no |

- Splitting again lowers the solving degree (16 → 12) and raises the input
  degree advantage (12 → 8), and both arms verify every solution they return.
- The split arm costs **3.6× more `F_p` multiplications** and a 2.3× wider
  matrix. The reason is structural: the auxiliary abscissa is not in the factor
  base, so it ranges over all of `F_p` and only the links constrain it. The
  degree advantage of splitting is paid for in the auxiliary's freedom.
- First fall degree: **none** for either arm to degree 12, and the
  polytope-matched null agrees. For the unsplit arm `hf = pred` exactly at
  every degree; for the split arm `hf ≥ pred` from degree 10 onward
  (`99/98`, `88/84`, `72/61`), that is, above the semi-regular prediction.

So across every configuration measured — sliced, unsliced and membership — the
first fall degree is not reached, and the systems sit at or above the
semi-regular prediction. The goal's criterion (`d_reg` equal to the first fall
degree) is therefore **not satisfied at these sizes**, and the invariant that
actually moves is the F4 solving degree.

## 3b. Degree of regularity, computed with the repository's own tool

`dreg_forecast::semi_regular_degree_field` (first non-positive coefficient of
`Π(1 − t^{d_i})/(1 − t)^v`, capped by the Macaulay bound) applied to the
leading-form degrees of the membership systems. This is a prediction for a
semi-regular system, not a measurement, and it is the repository's function
rather than a local reimplementation.

`p = 1009`, membership of degree `|FB|` on every summand:

| `|FB|` | plan | vars | equation degrees | Macaulay bound | predicted `d_reg` |
|---:|---|---:|---|---:|---:|
| 8 | `[2,1]` | 4 | `[4,4,8,8,8]` | 28 | **14** |
| 12 | `[3]` unsplit | 3 | `[12,12,12,12]` | 45 | 23 |
| 12 | `[2,1]` | 4 | `[4,4,12,12,12]` | 40 | **20** |
| 12 | `[4]` unsplit | 4 | `[32,12,12,12,12]` | 76 | 38 |
| 12 | `[3,1]` | 5 | `[12,4,12,12,12,12]` | 59 | 30 |
| 12 | `[2,2]` | 5 | `[4,12,12,12,12,12]` | 59 | 30 |
| 12 | `[2,1,1]` | 6 | `[4,4,4,12,12,12,12]` | 54 | **27** |
| 16 | `[3]` unsplit | 3 | `[12,16,16,16]` | 57 | 29 |
| 16 | `[2,1]` | 4 | `[4,4,16,16,16]` | 52 | **26** |
| 16 | `[4]` unsplit | 4 | `[32,16,16,16,16]` | 92 | 46 |
| 16 | `[3,1]` | 5 | `[12,4,16,16,16,16]` | 75 | 38 |
| 16 | `[2,2]` | 5 | `[4,12,16,16,16,16]` | 75 | 38 |
| 16 | `[2,1,1]` | 6 | `[4,4,4,16,16,16,16]` | 70 | **35** |

**Point splitting lowers the predicted degree of regularity, and the finest
split is the best on both metrics.** At `m = 3` the reduction is a constant 3
(`23 → 20`, `29 → 26`) with the Macaulay bound down by 5. At `m = 4` the
reduction is large: `38 → 27` at `|FB| = 12` and `46 → 35` at `|FB| = 16`,
about a third, and `[2,1,1]` — three `S_3` links, the finest split — is the
minimum in every column. The same ordering held in the measured F4 solving
degrees (section 2), where `[2,1,1]` reached 7.

## 3c. Does `d_reg` equal the first fall degree?

**Not observed.** In every configuration the measured Hilbert function stays at
or above the semi-regular prediction through the profiled degree, with the
polytope-matched null agreeing, so no fall occurs. At `|FB| = 8` the split
arm's predicted `d_reg` is 14 and the profile runs to degree 16 without a fall:
the system is semi-regular *through* its predicted degree of regularity, so
there is no fall to equate with it. The two quantities coincide only in the
degenerate sense that the fall never happens.

## 3d. Constraining the auxiliaries: the trade that decides the technique

The split chain's cost is dominated by the auxiliary abscissa ranging over all
of `F_p`. Constraining it to a finite set is a **restriction, not an equivalent
system** — a decomposition whose intermediate partial sum has an abscissa
outside the set is lost — so the gate counts verified decompositions and the
loss is measured.

`p = 1009`, `|FB| = 8`, one instance, `max_degree = 16`:

| variant | vars | equation degrees | bound | predicted `d_reg` | `sd_max` | `field_ops` | verified | ops per verified decomposition |
|---|---:|---|---:|---:|---:|---:|---:|---:|
| unsplit `[3]` | 3 | `[12,8,8,8]` | 33 | 17 | 16 | 7 778 899 | 22 | 353 586 |
| split, auxiliary free | 4 | `[4,4,8,8,8]` | 28 | 14 | 12 | 27 906 814 | 29 | 962 304 |
| **split, auxiliary in `FB`** | 4 | `[4,4,8,8,8,8]` | 35 | **13** | **10** | **218 167** | 3 | **72 722** |
| split, auxiliary in a 16-set | 4 | `[4,4,8,8,8,16]` | 43 | 14 | 16 | 27 906 156 | 0 | — |

Reading:

- **Constraining the auxiliary to the factor base is the most efficient
  variant measured.** Against the unsplit arm it lowers the predicted degree
  of regularity (17 → 13), the solving degree (16 → 10), the cost per solve
  (36×) and the cost per *recovered decomposition* (4.9×: 72 722 against
  353 586 operations).
- The price is coverage: 3 decompositions instead of 29. Whether that is a
  good trade depends on how many relations a target needs and on how often a
  partial-sum abscissa lands in the factor base — which is the question the
  PKM tower and projective-chain literature exists to answer.
- The free-auxiliary split recovers the most decompositions (29) at the
  highest cost per decomposition.
- The 16-set variant recovered none while costing the same as the free
  variant; that row is unexplained and is not used for any conclusion.
- No first fall in any variant, null agreeing.

## 3e. Correction: the auxiliary constraint's cost advantage does not survive

Section 3d reported the auxiliary-in-`FB` variant as the most efficient arm,
on one instance where it recovered 3 decompositions at 72 722 operations each.
That comparison was against the free-auxiliary arm's count, not against a
ground truth. Measured against the **unsplit arm's verified decompositions**
(the full summation polynomial, which the affine chain itself cannot match),
over `|FB| ∈ {4, 6, 8, 12}` and three seeds each:

| `|FB|` | unsplit verified | free split verified (in ground truth) | constrained verified (in ground truth) | coverage |
|---:|---:|---|---:|---:|
| 4 | 10 | 13 (7) | 0 (0) | **0 %** |
| 6 | 16–22 | 21–27 (11–17) | 0 (0) | **0 %** |
| 8 | 22–25 | 29–32 (15–18) | 0 (0) | **0 %** |
| 12 | 40–46 | 51–57 (29–35) | 0–6 (0–6) | **0–14 %** |

**The constrained arm is cheap because it finds almost nothing.** Its coverage
is zero at `|FB| ≤ 8` and at most 14 % at `|FB| = 12`. The 4.9× "cheaper per
recovered decomposition" of section 3d does not survive this measurement and is
withdrawn.

The free-auxiliary split recovers 13–32 decompositions, of which 55–60 % are in
the unsplit ground truth. The remainder are decompositions the unsplit arm's
own extraction did not return, so the unsplit arm's solution set is itself
incomplete at some sizes; the `extraction_capped` flag must be read with any
count before it is used as a reference.

Standing conclusion after this correction: splitting lowers the predicted
degree of regularity (section 3b, tool-verified), but the auxiliary constraint
that would make it cheap destroys coverage, and the free-auxiliary split is the
only variant that recovers a useful number of decompositions — at about 3.6×
the unsplit cost per solve.

## 3f. Tower factor base: the predicted degree drops, and the null explains why

The tower (PKM / Kummer) base `V = g·μ_{2^t}` replaces the degree-`|FB|`
membership polynomial by **degree-2** equations `y_{i,j}² = y_{i,j+1}`,
`y_{i,t−1}² = 1` and the linear tie `x_i = g·y_{i,0}`. That is the low-degree
axiom structure the fall-degree machinery needs, and it is the encoding this
study was asked to try.

`p = 1009`, `t = 3`, `|V| = 8`, planted target, `max_degree = 12`:

| plan | vars | equation degrees | predicted `d_reg` | F4 `sd_max` | `field_ops` | verified | null `sd_max` |
|---|---:|---|---:|---:|---:|---:|---:|
| `[3]` unsplit | 12 | `[12,1,2,2,2,…]` | 10 | 12 | 31 569 067 | 6 | 12 |
| `[2,1]` split | 13 | `[4,4,1,2,2,2,…]` | 8 | **6** | 478 028 159 | 6 | **6** |

- The tower lowers the predicted degree of regularity sharply against the
  set-theoretic membership arm: 17 → 10 unsplit, 14 → 8 split.
- The split arm's measured solving degree (6) is **below** its predicted
  degree of regularity (8) — the first configuration in this study where that
  happens.
- **But the polytope-matched null solves at the same degree (6).** The
  sub-prediction solving degree is therefore a property of the monomial support
  and shape, not of the Semaev structure. Without the null this would have read
  as an early structural fall; with it, it does not.
- The dense Macaulay rank profile cannot reach the predicted `d_reg` here (12–13
  variables at degree 8–10 is of the order of 10⁵–10⁶ monomials), so the
  direct first-fall measurement is censored at degree 5 in every tower cell,
  structured and null alike.
- The split arm again costs far more than the unsplit arm (478 M against
  31.6 M operations) despite the lower degree — the auxiliary's freedom over
  `F_p` again.

## 3g. First fall from the sparse solver's leading monomials

The dense Macaulay profile is censored at degree 5 in the tower cells. Reading
the degree-`d` Hilbert function off the leading monomials the sparse solver
produced reaches degree 12 at 12–13 variables (1 352 078 monomials), which is
the measurement that can actually test the first fall against the predicted
degree of regularity.

Tower cells, `p = 1009`, `t = 3`, `|V| = 8`, `max_degree = 12`:

| plan | vars | predicted `d_reg` | structured first fall | structured extinction | null first fall | null extinction |
|---|---:|---:|---:|---:|---:|---:|
| `[3]` unsplit | 12 | 10 | 1 | 3 | — | — |
| `[2,1]` split | 13 | 8 | 1 | 3 | 0 | 1 |

- **The tower systems are far from semi-regular.** The measured Hilbert
  function collapses to zero by degree 3 (structured) and by degree 1 (null),
  while the semi-regular prediction is still in the hundreds at those degrees.
  The prediction is the wrong baseline for these supports: the tower equations
  are sparse and chained, so the generic-system assumption does not hold.
- **The null collapses earlier than the structured system**, so there is no
  structural advantage in this measure either.
- **`first_fall ≠ extinction` in every cell** (1 against 3 structured, 0
  against 1 for the null), so the criterion "degree of regularity equals first
  fall degree" is not satisfied here — and it is now measured at the degrees
  that matter rather than censored.

## 3j. Guarded projective chain: completeness controls pass, predicted degree falls

`build_projective_s3_chain_system` represents every intermediate as `(U:Z)`
with `Z² = Z` and `(1 − Z)(U − 1) = 0`; `(1:0)` is the identity chart.  The
bihomogeneous link reduces to `(N₃ − xD₃)²` at an identity input, the required
neighbour equality.

Exactness controls on `p = 1009`: a generic finite chain, a cancelling first
pair, identity propagation at `m = 4`, and rejection of `(0:0)` all pass.

Matched sliced `m = 3` comparison, with the null control:

| arm | vars | equation degrees | predicted `d_reg` | F4 `sd_max` | `field_ops` | widest matrix | first fall |
|---|---:|---|---:|---:|---:|---:|---|
| affine `[2,1]` | 4 | `[4,4,1,1]` | 7 | 6 | 864 | 46 | none |
| guarded projective | 5 | `[6,4,2,2,1,1]` | **6** | 6 | 1 658 | 78 | none |

The projective encoding lowers the predicted degree of regularity by one and
ties the measured solving degree, at 1.92× the field operations.  This is a
correctness repair plus a predicted-degree improvement, not a cost win.  No
first fall occurs in either arm or in the null.

## 3k. Divide and conquer: balanced tree and pair-lift

Exactness controls pass for both arms: generic finite witnesses, a cancelling
first pair with the correct second-pair target, pair-lift equation degrees at
most four, and rejection of a wrong product witness.  The comparison then runs
F4 only; the earlier full `measure_arm` attempt timed out at 3000 seconds and
is preserved separately.

`p = 1009`, matched slices, `max_degree = 12`, null control in every cell:

| arm | vars | equation degrees | predicted `d_reg` | F4 `sd_max` | `field_ops` | widest matrix |
|---|---:|---|---:|---:|---:|---:|
| affine-left | 6 | `[4,4,4,1,1,1]` | 10 | 7 | 37 757 | 101 |
| projective-left | 8 | `[6,6,4,2,2,2,2,1,1,1]` | 7 | 7 | 88 878 | 347 |
| balanced tree | 8 | same | 7 | 7 | **55 805** | 272 |
| **pair-lift** | 10 | `[4,4,4,2,2,2,2,2,2,1,1,1]` | **6** | **5** | 80 430 | **227** |

- **Pair-lift is the best split encoding on both degree measures**, consistent
  with the `[2,1,1]` result at the system level, and it has the narrowest
  matrix of the projective variants.  Its product unknowns lower every pair
  link to degree four.
- The balanced tree does not change the predicted `d_reg` or solving degree,
  but cuts the projective-left operation count by 37.2 %.
- Pair-lift still costs 2.13× the affine-left operations on this instance.
  Neither degree improvement is a speedup claim.
- No first fall and no extinction occurs in any arm or in the null.

## 3l. Matched end-to-end pipeline cells

Both frozen `ecbench.spec/v2` cells completed locally at L0 with one public
target per arm.  Every record reports `status = verified` and the same
recovered scalar: 424 at `m = 3`, 280 at `m = 4`.  These are diagnostic
measurements, not validated performance results.

**`m = 3`, `p = 2393`, `prime-kummer:t=2`, 339 solver calls per arm.**

| arm | solver `F_p` ops | `sd_max` | `S(w=0.1)` | relative to full S4 |
|---|---:|---:|---:|---:|
| **full S4** | **75 985 400** | 7 | **156 065.111** | 1.000 |
| affine chain | 133 355 681 | 5 | 273 569.598 | 1.753 |
| projective chain | 138 435 924 | 5 | 284 012.977 | 1.819 |

Full S4 is cheapest; the projective chain costs 1.038× the affine chain in
solver operations.  No split encoding improves this E2E cell.

**`m = 4`, `p = 769`, `prime-kummer:t=2`, 32 solver calls per arm.**

| arm | solver `F_p` ops | `sd_max` | `S(w=0.1)` | relative to affine |
|---|---:|---:|---:|---:|
| affine chain | 1 582 029 575 | 6 | 5 773 335.523 | 1.000 |
| projective-left | 1 624 000 710 | 6 | 5 926 769.034 | 1.027 |
| **balanced tree** | **270 711 814** | 6 | **988 230.902** | **0.1712** |
| pair-lift | 1 091 450 657 | **5** | 3 984 063.177 | 0.6902 |

At `w = 0.1`, the balanced tree costs 0.1712× the affine arm's priced cost
(5.84× less), and pair-lift 0.6902× (1.45× less).  Pair-lift again has the
lowest solving degree.  **All arms tie at `w = 0`, so the band verdict is
unresolved.** Pair-lift also has one `budget_exceeded` call.

Every arm's record carries `cost.lower_bound = true` and unpriced native work
(solver elimination, square roots, row operations, Legendre symbols, target
guard probes, PKM base/V-list/grid/system multiplications).  Therefore these
cells do **not** support a total-cost or matched-rho speedup claim.  They show
a real, scoped E2E measurement in which full S4 wins at `m = 3`, while balanced
and pair-lift improve only the priced `w = 0.1` reading at `m = 4`.

Benchmark records: `benchmarks/records/20261210T1850Z-split-pdp-m3-l0-v2.json`
and `20261210T1849Z-split-pdp-m4-l0.json`, both closed `censored`; raw sessions
are under `sessions/m3-l0` and `sessions/m4-l0`.  The initial invalid launch
(`max_trials` encoded as a number) is preserved as a separate invalid record.

## 3m. Pair-lift variable order and matrix budget

Session `ECBS1hc4171b1e4e6c`, same `m = 4` instance and target as §3l; all
seven records verified scalar 280.

| arm | solver `F_p` ops | `sd_max` | `S(w=0.1)` | `budget_exceeded` |
|---|---:|---:|---:|---:|
| affine chain | 1 582 029 575 | 6 | 5 773 335.523 | 0 |
| balanced tree | **270 711 814** | 6 | **988 230.902** | 0 |
| pair-lift `uuqq` | 1 091 450 657 | 5 | 3 984 063.177 | 1 |
| pair-lift `qquu` | **824 772 828** | 5 | **3 010 585.858** | 1 |
| pair-lift `uquq` | 1 167 304 677 | 5 | 4 260 846.681 | 1 |
| pair-lift `uuqq`, high `max_nnz` | 1 152 986 565 | 5 | 4 207 709.728 | **0** |

`qquu` is the best pair-lift order (24.4 % fewer solver operations than
`uuqq`), and the enlarged matrix budget removes the overflow.  Neither makes
pair-lift cheaper than the balanced tree.  Every arm again ties at `w = 0`,
so there is no band-resolved ranking or total-cost claim.

The bit-op comparison is also only diagnostic: its ratio is 1.0000 because it
prices the instrumented group operations, not the solver's unpriced native
work.  This is not evidence of equal complete cost.

## 3n. One-sided pair-lift: rejected

Both one-sided variants pass their generic exactness witnesses, but neither
improves the balanced tree.

| arm | vars | predicted `d_reg` | F4 `sd_max` | `field_ops` | widest matrix |
|---|---:|---:|---:|---:|---:|
| balanced tree | 8 | 7 | 7 | **55 805** | 272 |
| pair-lift, both pairs | 10 | 6 | **5** | 80 430 | 227 |
| one-lift left | 9 | 6 | 6 | 100 628 | 262 |
| one-lift right | 9 | 6 | 6 | 111 302 | 338 |

A one-sided lift keeps the predicted `d_reg` at 6, but raises the measured
solving degree and costs more than both the balanced tree and full pair-lift.
It was not added to the production pipeline.

## 3o. Affine balanced tree: cheapest encoding on the matched toy instance

Removing every selector from the balanced tree preserves the generic finite
witness and lowers the measured operation count below both the affine left
chain and the projective balanced tree.

| arm | vars | predicted `d_reg` | F4 `sd_max` | `field_ops` | widest matrix |
|---|---:|---:|---:|---:|---:|
| affine-left | 6 | 10 | 7 | 37 757 | 101 |
| **affine-balanced** | 6 | 10 | 7 | **31 628** | **92** |
| projective-balanced | 8 | 7 | 7 | 55 805 | 272 |
| pair-lift | 10 | 6 | 5 | 80 430 | 227 |

The affine balanced form costs 0.838× the affine-left arm and 0.567× the
projective balanced arm on this instance.  It does not improve the degree
measures, and it is **not complete on identity joins**: an identity pair sum
has no affine abscissa.  That is why the projective chain remains the
completeness control.  The E2E cell tests whether the operation advantage
survives scalar recovery without concealing this limitation.

## 3p. Affine balanced E2E: a measured stage improvement, not a band-resolved win

The first affine-balanced E2E run was invalid for performance purposes: its
auxiliaries were placed at `m` rather than `n_t`, overlapping the Kummer tower,
so 750 calls all refuted and the target was exhausted.  That session is
preserved as a failure, not used as a complexity result.  The corrected builder
passes the direct finite-witness test and a Kummer planted-four-sum test against
affine-left and projective-balanced arms.

Corrected session `ECBS1h75b3a2e1b0fa`, same instance and public target as
§3l; all five records verified scalar 280, with zero `budget_exceeded` on the
affine-balanced arm.

| arm | solver `F_p` ops | `sd_max` | `S(w=0.1)` | ratio to affine-balanced |
|---|---:|---:|---:|---:|
| **affine-balanced** | **212 490 711** | 6 | **775 582.663** | 1.000 |
| projective-balanced | 270 711 814 | 6 | 988 230.902 | 1.274 |
| pair-lift `qquu` | 824 772 828 | **5** | 3 010 585.858 | 3.883 |
| affine-left | 1 582 029 575 | 6 | 5 773 335.523 | 7.441 |

Affine-balanced is the best split arm in this matched E2E cell: 0.785× the
projective-balanced solver work and 0.134× the affine-left work at `w = 0.1`.
The band remains unresolved because every arm ties at `w = 0`, and every record
still has `lower_bound = true` with unpriced native work.  This is therefore a
measured stage improvement over the named affine-left and projective-balanced
baselines, **not** a total-cost or matched-rho speedup.

The identity-join limitation is unchanged: the affine balanced tree is not a
complete replacement for the projective chain.  The corrected E2E run shows
that the limitation did not prevent this target's recovery, not that it can
never occur.

## 3q. Held-out replication

Session `ECBS1had3bb1533ecf` repeats the corrected cell on four fresh public
targets (seed `20261211`).  All 20 records verified their targets, and
affine-balanced is the cheapest split arm on every one.

| arm | mean `S(w=0.1)` | ratio to affine-balanced |
|---|---:|---:|
| **affine-balanced** | **908 420.353** | 1.000 |
| projective-balanced | 1 147 348.503 | 1.263 |
| pair-lift `qquu` | 3 582 938.409 | 3.945 |
| affine-left | 6 816 506.912 | 7.504 |

Per-target affine-balanced solver operations were 152 516 309, 227 746 033,
226 224 448 and 389 126 204, with zero `budget_exceeded`.  Pair-lift `qquu`
recorded 1, 0, 2 and 1 budget overflows.  This replicates the stage result
rather than leaving it on a single target, but the band remains unresolved at
`w = 0` and the cost is still a lower bound.

## 3r. `t = 3` scaling gate: censored on every arm

Session `ECBS1h63b9dffc60c5`, two public targets at `prime-kummer:t=3` with
`max_nnz=4000000`, recovered both scalars on all ten records **through the
fallback**, but every arm reported `budget_exceeded` on all 11–12 solver calls.

| arm | solver ops, target 503 | solver ops, target 175 | `S(w=0.1)` | completed without censoring |
|---|---:|---:|---:|:--:|
| affine-left | 4 353 664 180 | 3 887 914 233 | 15 959 325.828 | no |
| affine-balanced | 2 267 366 066 | 2 078 776 255 | 8 569 399.381 | no |
| projective-balanced | 2 683 213 198 | 2 393 714 631 | 9 904 261.981 | no |
| pair-lift `qquu` | **1 055 245 787** | **1 015 545 972** | **4 700 720.208** | no |

Pair-lift has the least partial work, but **this is not a completed-cost win**:
the scalars were recovered by the exhaustive fallback, and no arm completed its
F4 systems.  A degree-12 retry is running because the matrix cap was not
reached, while `degree=8` remained a plausible obstruction.  No scaling or
speedup claim follows from the degree-8 cell.

## 3s. `t = 3` completed at `max_nnz = 40000000`: affine-balanced still wins

The stop flags showed `oversize = 12` with `timed_out = 0` and
`pairs_above_bound = 0`, so the degree-8 and degree-12 failures were resource
refusals, not degree caps.  Pair-lift first completed at `max_nnz = 40000000`,
using an 8 220 537-entry matrix.  The full comparison then completed at the
same budget.

Session `ECBS1h27275f76fbe2`: all ten records verified with zero oversize and
zero budget overflows.

| arm | solver ops, target 503 | solver ops, target 175 | `S(w=0.1)` |
|---|---:|---:|---:|
| **affine-balanced** | **43 859 962 681** | **40 487 078 365** | **153 897 221.795** |
| projective-balanced | 46 755 363 256 | 42 121 226 567 | 162 167 596.500 |
| pair-lift `qquu` | 116 278 665 235 | 106 661 606 140 | 406 775 089.789 |
| affine-left | 813 514 724 367 | 787 329 647 963 | 2 920 842 547.570 |

Affine-balanced costs 0.9381× projective-balanced and 0.3771× pair-lift on the
first target; its `S(w=0.1)` is 0.9490× and 0.3784× respectively, and 0.0527×
affine-left.  This replicates the stage advantage at `t = 3` as well as at
`t = 2`, while making the absolute resource cost explicit: these are very
large solves, and the band remains unresolved at `w = 0`.  No total-cost or
matched-rho speedup is claimed.

## 4. What this does and does not establish

- Establishes, at toy size and with gates: point splitting lowers the F4
  solving degree at `m = 3` (12 → 6) with identical projected solutions, and
  at `m = 4` the finest split reaches 7 where the unsplit arm is out of reach.
- Does **not** establish a cost improvement: `field_ops` rises at `m = 3` and
  the lowest-degree `m = 4` plan is the most expensive of the three splits.
- Does **not** establish that `d_reg` equals the first fall degree for these
  systems; the measurement says the opposite at these degrees.
- The `m = 3` comparison is on the **sliced zero-dimensional** systems. The
  repository's recorded result that the chain's low `d_reg` on the
  *unspecialised positive-dimensional* system is an artefact of its elimination
  ideal being exactly `S_5` (`summation_split/FINDINGS.md`) is about a different
  object and is not contradicted here.
- The affine chain is known to miss solutions whose intermediate abscissa is
  the identity; the guarded/projective formulation is not built yet.

## 5. Next

1. Guarded (projective) chain arm: intermediates as `(U:Z)` with Boolean
   selectors and the `(1:0)` identity chart, so the identity-join solutions are
   not lost and the extraction cap stops biting.
2. Constrain the auxiliaries. The membership arm shows the split chain's cost
   is dominated by the auxiliary abscissa ranging over all of `F_p`; an
   auxiliary membership (or a tower description of it) is the lever that could
   keep the degree advantage without the 3.6x operation penalty.
3. Grow `|FB|`. The corpus bounds the prime-field degree by `deg F = |FB|`, so
   the regime where a first fall could appear is the one where `|FB|` grows;
   at `|FB| = 8` no fall occurs in either arm or in the null.
4. Re-run `m = 4` with an extraction cap large enough to make the gates
   conclusive, and record the operation counts alongside the degrees.

## 6. Reproduce

```sh
cargo test --release --lib pdp_split_fp -- --nocapture --test-threads=1
cargo test --release --lib ffd_fp -- --nocapture --test-threads=1
```

Seeds are SplitMix64 streams, so an instance is reproducible from its seed
alone. `chart.rs` renders the solving-degree panel from a TSV of the table
above.

## Visual record and validation status

`REPORT.pdf`, `solving_degree.svg` and `e2e_solving_degree.svg` are generated by
`report.rs` and `chart.rs` from the committed TSV tables.  Browsing copies and
150-dpi PNG renders are in `benchmarks/20261210-split-pdp-affine-balanced/`.
There is deliberately **no `benchmarks/README.md` row**: this study has no
independent replay certificate or validator report, so it cannot pass the
validation gate.  The directory is a visual copy, not a promoted benchmark
result.  All findings remain `[pcc:unverified]`.
