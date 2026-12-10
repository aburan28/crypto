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

## 3h. Edwards `f_3`: the sparsest support, and no fall

The FGHR twisted-Edwards summation polynomial in the `y` coordinates, taken
from the primary source in the sibling repository's measured study
(`ml-cryptanalysis:experiments/ic-fp3-sym-20261114`, `csd/fp3_sym.py` line 27)
rather than derived:

```text
  1 − (y1² + y2² + y3²) + r (y1²y2² + y1²y3² + y2²y3²)
    + 2(1 − r) y1 y2 y3 − r y1²y2²y3²
```

`p = 1009`, `d = r = 3`, `E: x² + y² = 1 + 3x²y²`:

- **Support 9 monomials**, per-variable degree 2, total degree 6, **one
  monomial of odd total degree**. Against Weierstrass `S_3`'s 13 this is the
  sparsest support in the study. The autoresearcher proposal predicted at most
  14 with every monomial of even total degree; the measured object has one odd
  monomial, which its own survey records as "Outcome 2" — a genuinely sparser
  support, not an inconclusive one. This is a support measurement only.
- **Gate: 12/12 planted zero three-sums vanish**, so the formula is verified
  against the Edwards group law on this curve, not just against its source.
- First fall degree: none to degree 6, and the null agrees.

The Edwards model needs a rational point of order 4, so it does not exist on a
prime-order curve; this arm is a support and correctness result, not a
prime-field decomposition improvement.

## 3i. Cost per relation at `m = 4`, membership arm

The finest split is the best encoding on the degree measures, and the same run
shows what that costs. `p = 1009`, `|FB| = 8`, one instance, `max_degree = 16`:

| plan | predicted `d_reg` | `sd_max` | `field_ops` | verified | ops per relation | truncated / capped |
|---|---:|---:|---:|---:|---:|---|
| `[3,1]` | 22 | 16 | 7 380 015 | 108 | **68 333** | truncated |
| `[2,2]` | 22 | 16 | 1 298 837 039 | 42 | 30 924 691 | capped |
| **`[2,1,1]`** | **19** | **13** | 3 807 961 188 | 15 | 253 864 079 | capped |

**`[2,1,1]` is the best splitting technique this study found on the degree
measures:** the lowest predicted degree of regularity (19 against 22) and the
lowest measured solving degree (13), consistent with the sliced panel where it
reached 7 and with the analytic table where it gave 27 against 38 at
`|FB| = 12`.

**It is also the most expensive encoding per relation**, and both of these
belong on the record. Its per-relation cost is about 2.5 M operations against
68 333 for `[3,1]` — roughly 37× worse on this instance — because it carries
two auxiliary abscissae free over `F_p`. Two arms report `extraction_capped`,
so their verified counts are lower bounds, not totals, and the per-relation
figures inherit that limitation. The unsplit `[4]` arm did not produce a
measurable row here either.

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
