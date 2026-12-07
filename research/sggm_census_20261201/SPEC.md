# SGGM delta-census (T23): implementation specification for a native Rust `sggm_census`

**Status.** Implementation specification for the card
`crypto:backlog/XP-20261201-sggm-delta-census/card.json`. Read-only: no
repository file was modified. The only file written is this one.

**Provenance.** Record citations were read at `isogeny-labs/crypto`
`origin/main = c85b2ff94874ed9655e21a4e5fbd39c7327282cd` (2026-11-25). The
card, the workspace thesaurus and the addendum postdate that clone; they were
read from GitHub `main` on 2026-12-02 (`crypto = d0a3cccb…`, `workspace =
790312aa…`). The formulas and row values cited below were checked against the
committed files at the pinned commit. Nothing here is copied from an
uncommitted run.

**Result in one paragraph.** In every committed **definition** we found, δ is
a **fraction** (the SGGM fraction of labels constrained by ⋆, or the measured
fraction `relations/trials`), **not an exponent**. The card's phrase
"decomposable-fraction exponent delta" has no definition in any committed
file inspected; the only exponent-shaped quantity is
`δ_exp = −ln f / ln N`, which this
specification emits as a separate descriptive field and excludes from the
kill test. The operative quantity is
`δ = max(δ_capacity, f)` with `δ_capacity = min(1, h·Σ_{j=1..m} C(B+j−1,j)/N)`
and `f = relations/attempts`. Then `1/δ` is the SGGM bound's group-operation
coefficient, comparable to `√N`: an arm with `1/δ > √N` has no
exponent-level advantage over rho in the model, because
`min(√N, 1/δ) = √N`. A dry run of the formula over the 116
measurable leaderboard rows, treating every row on the same per-label
footing, gives **0 kills, 44 rows at the δ = 1 cap and 72 rows below it**;
the smallest `1/δ` is 1.0 and the largest is 437.8. In the default output the
9 batch rows are tagged `batch_secondary`, leaving 36 vacuous and 71
permissive one-target rows. The kill test bites instead on the small-base
exploratory arms: of the six direct-record session arms, `ic-p20-glv` and
all four `koblitz17-algebraic` IC arms are killed; `ic-p20-abscissa` is
permissive.

---

## 1. Definition

### 1.1 What ePrint 2026/384 defines

The paper's object is a labelling of a group whose labels carry a partial,
commutative, associative operation ⋆ with unique factorization. The bound is
stated in the audit as:

> "**δ (Def 3.1).** δ is the fraction of labels "constrained by ⋆". A label is
> constrained if it is an input of a defined ⋆ with a non-identity partner, or
> the output of ℓ₁ ⋆ ℓ₂ with ℓ₁, ℓ₂ ≠ ℓ."
> — `crypto:research/lit2026_w3_ggm_audit_20261011/README.md:40-42`

> "**Theorem 3.2.** … every T-query algorithm has
> `DLAdv ≤ δn(3T+2)/q + (3T+1)²/q + 1/n`. … Constant success therefore needs
> `T = Ω(min(√q, 1/δ))`."
> — `crypto:research/lit2026_w3_ggm_audit_20261011/README.md:42-46`

So `1/δ` is a **number of group operations**, and `δ` is a dimensionless
fraction in `[0,1]`. The kill logic follows directly:

```text
if 1/δ > √q  then  min(√q, 1/δ) = √q
```

i.e. the structure covers so few labels that the model's lower bound is the
generic `√N` exponent, and the arm has no exponent-level advantage over rho
in the model. (A constant-factor win inside the same `√N` exponent is not
excluded by the asymptotic form; Theorem 3.2's explicit constants at
`ε = ½` are weaker than `0.886√N`.) This is exactly the sentence in the
thesaurus:

> "compute δ for every IC arm from committed relation records (decomposable
> targets over sampled targets) and print 1/δ beside the matched rho. Any arm
> with 1/δ > √q cannot beat rho in the model (about a day of Python, §5 item
> 5)."
> — `isogeny-labs/workspace:docs/ic-thesaurus/structure-generic.md:314`

### 1.2 How the lab maps the paper onto IC

The paper was read as a PDF of the EUROCRYPT version (2026-02-24); the ePrint
copy was bot-blocked. The audit states the mapping explicitly:

> "The labels are the points of the order-r subgroup. An m-term
> decomposition oracle over a factor base F is a partial ⋆. … The constrained
> labels are F and every j-sum of F with j ≤ m. Hence
> `δ ≤ c · Σ_{j=1..m} C(|F|+j−1, j) / r` where |F| counts signed points and c
> is the number of torsion shifts a relation may absorb. The study takes c
> equal to the cofactor h, which is strict and loose. It also reports the
> uniform-landing variant c = 1."
> — `crypto:research/lit2026_w3_ggm_audit_20261011/README.md:60-69`

> "The bound uses δ = max(count, measured relations/trials). This is the
> weakest bound any record admits, so a flag can never come from an optimistic
> δ."
> — `crypto:research/lit2026_w3_ggm_audit_20261011/README.md:70-71`

The committed machine-readable definitions are verbatim in the audit's
generated table:

> `"delta_definition": "fraction of subgroup labels constrained by star: the
> factor base and every j-sum (j<=m) of it; upper-bounded by c*sum_j
> C(|F|+j-1,j)/r with c torsion classes (cofactor h)"`
> — `crypto:research/lit2026_w3_ggm_audit_20261011/reports/run-20261011T2012Z/table.json:3`

> `"delta_used": "max(counting upper bound, measured relations/trials): the
> weakest bound any record admits"`
> — `crypto:research/lit2026_w3_ggm_audit_20261011/reports/run-20261011T2012Z/table.json:4`

The producer is already **Rust**, not Python: `examples/lit2026_w3_ggm_audit.rs`,
sub-command `table` (`crypto:research/lit2026_w3_ggm_audit_20261011/README.md:7-9`).
Its `delta_upper` is at `crypto:examples/lit2026_w3_ggm_audit.rs:81-95`; its
`row` function, including `d_bound = d_hi.max(delta_measured)` and
`"inv_delta": 1.0 / d_bound`, is at `:216-299`. The `sggm_census` bin is
therefore a productization plus an extension (the exponent field, the
`--arm` filter, the session-record arms), not a port from Python.

### 1.3 What a committed relation record can measure

A committed IC run records, at best, `attempts` (targets tried) and
`relations` (verified decompositions). The measurable quantity is

```text
f = relations / attempts
```

which is the empirical fraction of sampled targets that decomposed. This is
the audit's `delta_measured`:

> `"delta_measured = relations / trials (fraction of tried points that
> decomposed)"`
> — `crypto:research/lit2026_w3_ggm_audit_20261011/reports/run-20261011T2012Z/table.json:572`
> (the `note` field of the fp10 row)

and the leaderboard defines the same ratio as `yield`:

```python
"yield": (relations / trials) if trials and relations is not None else None,
```

— `crypto:scripts/build_lab_browser.py:702`

The decomposition literature in the repository uses the same object:

> `"decomposable fraction" = fraction of R with N(R) >= 1 (equivalently
> U(R) >= 1).`
> — `crypto:research/ecdlp_weakness_census_20261104/pf_yield/README.md:15`

> "Pr[a uniform point decomposes] = |{R : R decomposes}| / r, which is a
> **set size, not a heuristic**, and exact on small fields."
> — `crypto:docs/ecdlp-hardness-corpus/WEAKNESS_TRIAGE.md:140-142`

### 1.4 The "exponent" reading

The card asks:

> "For each IC arm with committed relation records, what is its
> decomposable-fraction exponent delta (and 1/delta), and how does it compare
> with the matched rho reference?"
> — `crypto:backlog/XP-20261201-sggm-delta-census/card.json:21`

No committed file inspected defines δ as the exponent in `f = N^{−δ}`.
The thesaurus calls δ a fraction ("decomposable targets over sampled targets",
`structure-generic.md:314`; "decomposable fraction exceeds 2^−60.8",
`structure-generic.md:426`), and the audit's table calls it a fraction
(`table.json:3-4`). The exponent reading is a **derived descriptor**:

```text
f = N^(−δ_exp)   ⇔   δ_exp = −ln f / ln N
```

Written with the card's symbol, `δ_literal = −ln f / ln N`; the output field
is `delta_exponent` to avoid colliding with the SGGM fraction. `N` is the
subgroup order `r`, because the SGGM group is the order-r subgroup. `1/δ_exp` is dimensionless and has no operational meaning; it must
not be printed in the "beside matched rho" column.

### 1.5 Candidate definitions and recommendation

| # | symbol | definition | source | measurable from committed records? |
|--:|:--|:--|:--|:--|
| 1 | `δ_paper` | fraction of labels constrained by ⋆ (Def 3.1) | `lit2026_.../README.md:40-42` | no; EC labels are not enumerated |
| 2 | `δ_capacity` | `min(1, c·Σ_{j=1..m} C(B+j−1,j)/r)`, `c = h` | `lit2026_.../README.md:63-69`; code `examples/lit2026_w3_ggm_audit.rs:89-95` | yes, from `B`, `m`, `h`, `r` |
| 3 | `δ_measured` | `f = relations/attempts` | `lit2026_.../README.md:70`; `table.json:4`; `build_lab_browser.py:702` | yes, where both counts exist |
| 4 | `δ_used` | `max(δ_capacity, δ_measured)` | `lit2026_.../README.md:70`; `table.json:4`; code `:238` | yes, when 2 and 3 exist |
| 5 | `δ_exp` | `−ln f / ln N` | only the card's wording, `card.json:21`; no committed definition | derived from 3 |

**Recommendation.** The output field `delta` is candidate **4**,
`delta_used`; `one_over_delta` is `1/delta_used`. Reasons:

1. It is the only value that reproduces the committed audit table
   (`table.json`, 208 rows), so it is independently checkable.
2. It is the value that enters `min(√N, 1/δ)`, so `1/δ` is comparable to the
   matched rho scale and to `√N`.
3. It is conservative: `δ_used ≥ δ_capacity ≥ δ_paper` under the lab's
   mapping, so a kill cannot come from an optimistic δ.

Candidate 3 is emitted as `fraction` and `delta_measured`; candidate 2 as
`delta_capacity`; candidate 5 as `delta_exponent` and
`one_over_delta_exponent`. No field called `delta` ever means the exponent.

### 1.6 Lemma T: why the target-connected fraction is the right object

Lemma T bounds any relation source that produces relations among factor-base
points only, with no non-generic attachment of the target:

> "Any such algorithm that outputs `log_G R` with constant probability makes
> `q = Ω(min(√n, n/B))` group operations involving `R`. Hence the total cost
> satisfies `C_base + q ≥ c·B + n/(2B) ≥ √(2cn)`."
> — `crypto:research/non_semaev_decomposition_20261113/README.md:136-139`

> "**Exponent.** It stays at `1/2` whatever the relations cost."
> — `crypto:research/non_semaev_decomposition_20261113/README.md:155-156`

The SGGM δ is the fraction of labels the target-connected structure actually
constrains. An arm whose δ is so small that `1/δ > √N` is indistinguishable,
at the exponent level, from a relation source with no target connection: the
structure covers `o(1/√N)` of the group, so the model's bound collapses to
the generic `√N`. The two statements are consistent: Lemma T is the
non-generic target-connection obstruction; the census measures how far below
`1/√N` the target-connected fraction sits.

### 1.7 What the definition does not claim

The paper's EC statement was not extracted:

> "The abstract says the paper proves 'similar lower bounds' for EC points.
> The copy that was read has no such section … *Gap, stated.*"
> — `crypto:research/lit2026_w3_ggm_audit_20261011/README.md:53-55`

> "Unique factorization does not hold for EC sums. … *Interpretation, not a
> theorem of the paper.*"
> — `crypto:research/lit2026_w3_ggm_audit_20261011/README.md:72-74`

The thesaurus records the same limit:

> "**2026/384 EC coverage.** The SGGM abstract claims EC lower bounds, but the
> copy the lab read had no EC section (`lit2026_w3_ggm_audit_20261011/README.md`).
> Statements here that "2026/384 binds EC IC" rest on the lab's own mapping,
> not the paper."
> — `isogeny-labs/workspace:docs/ic-thesaurus/structure-generic.md:420`

So every `kill` verdict is a statement about **the lab's mapping of 2026/384
to EC IC**, not about a published EC theorem. This must appear in the output's
`definitions` block and in the tool's `--help`.

---

## 2. Data sources

### 2.1 Inventory

All counts below were taken at the pinned commit. "Supplies f?" means: can a
per-arm `relations/attempts` be formed **without reconstructing it from a
rounded ratio**.

| # | source | path pattern | fields carrying the census | supplies f? |
|--:|:--|:--|:--|:--|
| A | IC leaderboard | `docs/ic/leaderboard.json` → `.board[].recipes[]` | `variant`, `m`, `base_points`, `trials`, `relations`, `repetitions`, `s`, `ratio_rho`; per curve `slug`, `log2_r`, `cofactor`, `reference`, `reference_s`, `targets` | **yes**, 116 of 122 recipes |
| B | Curve registry | `docs/curves/registry.json` → `.curves[]` | `slug`, `representations[0].curve.subgroup_order`, `cofactor`, `family` | N and h only, not f |
| C | ecbench yield ledger (`ic_yield` view) | `docs/browser/data.json` → `.yields[]` | `run_id`, `session_id`, `arm`, `status`, `curve`, `log2_r`, `target_index`, `method_id`, `fb_id`, `oracle`, `trials`, `relations`, `yield`, `matrix_rank` | **yes**, but a mirror |
| D | ecbench session records | `research/*/sessions/*/records.jsonl` | `schema`, `arm`, `warmup`, `method.family`, `workload.curve.{slug,r}`, `outcome.status`, `counters.targets_tried`, `counters.relations_found`, `factor_base.signed_points` | **only if** both counters are present |
| E | ecbench session metadata | `research/*/sessions/*/session.json`, `spec.json`, `plan.json` | `session_id`, `status`, `status_counts`, `records_sha256`; spec `targets_per_curve` | no f |
| F | artifact manifests | `research/*/sessions/*/.artifacts.json` | `files.records.jsonl.{sha256,bytes}` | no; the body is in the artifact store, not git |
| G | boundary charged ledger | `docs/ic/boundary_targets.json` → `.supplementary_charged_ledger.data.regimes.koblitz.records.vs_rho.current.metrics.operation_counted_whole_process_2026_09_22_round5.by_instance[]` | `instance`, `log2_r`, `cofactor`, `variant`, `signed_points`, `S`, `rho_S`, `yield_over_ceiling_exact` | **derived only**: `f = yield_over_ceiling_exact · p_exact` |
| H | next-ten pricing summaries | `research/ic_next10_20261014/*/raw/summary.json` | `rows[].arms.*.trials`, `S_charged`, `S_executed` | no relations field |
| I | per-study summaries | `research/*/summary.json` (1,254 files) | heterogeneous; no uniform `trials`/`relations` schema | no by default |
| J | compact-orbit probes | `experiments/koblitz-*/ic_targets.jsonl` | `probes`, `target_ms`, `relation_checks`, `recovered_scalar` | no (probes, not relations) |
| K | audit table (golden) | `research/lit2026_w3_ggm_audit_20261011/reports/run-20261011T2012Z/table.json` | `rows[].{id,delta_measured,delta_counting_upper,delta_used,inv_delta,r,sqrt_r_over_aut}` | yes, as a derived cross-check |

### 2.2 Leaderboard (Tables A–C)

Schema: top-level `board` array; each entry is one curve and its `recipes`.

Concrete row (`mitm_m2_negfold_walk_balanced` on `icv1-fp10-t5-192cb216`):

```json
{
  "slug": "icv1-fp10-t5-192cb216",
  "log2_r": 9.68474862042,
  "cofactor": 1,
  "reference": "matched rho, negation map (A = 2), one target",
  "reference_s": 3.604878385,
  "targets": 1,
  "variant": "mitm_m2_negfold_walk_balanced",
  "m": 2,
  "base_points": 10,
  "trials": 92.0,
  "relations": 5.66666666667,
  "repetitions": 3,
  "s": 22.8490996547,
  "ratio_rho": 6.33838293956
}
```

— `crypto:docs/ic/leaderboard.json:6149-6182`

`trials` and `relations` are **means over `repetitions` runs**, not raw
counts: `build_ic_leaderboard.py` stores `mean(lambda x: x["trials"])` and
`mean(lambda x: x["relations_found"])`
(`crypto:scripts/build_ic_leaderboard.py:485-486`), with `repetitions: 3` on
this row (`leaderboard.json:6180`). The census therefore treats them as
`f64` and reports `repetitions`; it does not pretend they are integers.

The exact subgroup order and cofactor come from the registry, not from
`log2_r` and not from the leaderboard's `cofactor` (which is `null` on the
Koblitz entries):

```json
"slug": "icv1-fp10-t5-192cb216",
"order": "823",
"representations": [ { "curve": { "subgroup_order": "823", "cofactor": 1 } } ]
```

— `crypto:docs/curves/registry.json:12399-12411, 12446-12447`

Coverage: 28 board entries, 24 unique curves, 122 recipes, 116 with both
`trials` and `relations`, 6 with both `null` (all six `koblitz_one_target`
rows). Of the 116, 107 are one-target and 9 are 32-target batches
(`koblitz_batch`).

### 2.3 The browser yield ledger (`ic_yield`)

`docs/browser/data.json` (88,364,533 bytes) is generated from committed files
by `scripts/build_lab_browser.py`; the yield view is one row per IC run:

> "the **yield ledger**: one row per index-calculus run with its curve,
> target, factor base, oracle, solver, trials, relations, yield, lookups,
> matrix rank and the record's `solver` block … which the `ecbench` database
> exposes as the `ic_yield` view."
> — `crypto:AGENTS.md:1605-1609`

The row constructor is `yield_row` at
`crypto:scripts/build_lab_browser.py:653-719`; the key line is
`"yield": (relations / trials)` at `:702`. The reader must use the array
`.yields[]`; `yield` is a Rust keyword, so the struct field is
`#[serde(rename = "yield")] yield_fraction`.

Concrete row (same session as the independent check in §4.6; fields not used
by the census are elided):

```json
{
  "run_id": "ECM1h2366207a48c4W433a5935ba85R2",
  "session_id": "ECBS1hdb581ed962a0",
  "arm": "ic-p20-abscissa",
  "status": "verified",
  "curve": "icv1-fp20-t727-cd198a38",
  "log2_r": 19.073,
  "target_index": 0,
  "trials": 7274,
  "relations": 25,
  "yield": 0.003436898542755018
}
```

Counts at the pinned commit: 16,998 yield rows, 16,365 with both `trials`
and `relations`; among those, 1,549 unique `(session_id, curve, arm)` groups,
184 distinct arm names, across 257 sessions. The reader may filter `status == "verified"`; for
the sessions checked, the mirror excludes `warmup: true` records (verified
for prime20 below). The view's
`log2_r` is the 3-dp approximation from `bits()`
(`crypto:scripts/build_lab_browser.py:443-447`), not an exact logarithm; the
census must take `N` from the registry or the record, never from `log2_r`.

**Mirror caveat.** The browser view is not the raw record stream. For the
prime20 session it contains 4 of the 6 IC records per arm: the two `round: 0`
records are `warmup: true` and are omitted. That is the correct statistical
choice, but it means the mirror and a naive `records.jsonl` sum differ. The
census uses `warmup == false` on the raw side and records which side it used.

### 2.4 ecbench session records

A session directory is `research/<study>/sessions/<name>/` with
`session.json`, `spec.json`, `plan.json`, optional `records.jsonl`, and an
`.artifacts.json` manifest. Counts at the pinned commit: **2,188** files
named `session.json` under `research/` (all harnesses, not only ecbench);
**308** committed `records.jsonl`; **6,397** `.artifacts.json`; and
**1,704** manifests that declare a `records.jsonl` body. Most record bodies
therefore live in the artifact store, not in git; `data.json` is the
committed mirror for those.

For an ecbench session, `session.json` is `ecbench.session/v1`; it carries
`session_id`, `status`, `status_counts`, `records_sha256`, `git_commit`. When the records come from
the ecbench harness, `records.jsonl` rows are `ecbench.record/v1`; the fields
the census needs are:

```text
arm
warmup                       (bool; must be false)
method.family                ("ic" for the census)
workload.curve.slug
workload.curve.r             (subgroup order, not #E)
outcome.status               ("verified")
counters.targets_tried
counters.relations_found
factor_base.signed_points    (B)
detail.decomposition.summands (m; preferred)
method.params.oracle         (fallback, e.g. "mitm:m=2" -> m = 2)
cost.total_gae, cost.s
```

Concrete record (prime20, round 0 warmup, excluded; fields not needed by the
census are elided):

```json
{
  "schema": "ecbench.record/v1",
  "arm": "ic-p20-abscissa",
  "warmup": true,
  "round": 0,
  "workload": { "curve": { "slug": "icv1-fp20-t727-cd198a38", "r": 562427 } },
  "outcome": { "status": "verified" },
  "counters": { "targets_tried": 4338, "relations_found": 23 },
  "factor_base": { "signed_points": 64 }
}
```

— `crypto:research/ecbench_factor_bases_20261013/sessions/prime20/records.jsonl:1`

Non-warmup sums for the two IC arms in that session:

| arm | records | attempts | relations | f |
|:--|--:|--:|--:|--:|
| `ic-p20-abscissa` | 4 | 22,946 | 82 | 0.003573607600453 |
| `ic-p20-glv` | 4 | 59,096 | 47 | 0.000795316095844 |

— computed from `.counters.targets_tried` / `.counters.relations_found`,
`research/ecbench_factor_bases_20261013/sessions/prime20/records.jsonl:1-18`
(18 records: 6 IC + 6 GLV + 6 rho; 12 IC/GLV, of which 4 are warmups).

The koblitz17 session has four IC arms with the same counters:

| arm | B | attempts | relations |
|:--|--:|--:|--:|
| `alg-std` | 11 | 200 | 0 |
| `alg-subspace` | 10 | 200 | 0 |
| `mitm-std` | 11 | 13,540 | 5 |
| `mitm-subspace` | 10 | 13,540 | 4 |

— `crypto:research/ecbench_factor_bases_20261013/sessions/koblitz17-algebraic/records.jsonl:1-4`

### 2.5 Boundary charged ledger (derived only)

The 72 Koblitz round-5 rows carry cost and a **ratio**, not raw counts:

```json
{
  "instance": "a GF(2^11) Koblitz curve",
  "log2_r": 9.953,
  "cofactor": 2,
  "variant": "mitm_m3_signed_orbit_columns",
  "signed_points": 45,
  "S": 38.98,
  "rho_S": 17.39,
  "yield_over_ceiling_exact": 0.8222
}
```

— `crypto:docs/ic/boundary_targets.json`,
`.supplementary_charged_ledger.data.regimes.koblitz.records.vs_rho.current.metrics.operation_counted_whole_process_2026_09_22_round5.by_instance[0]`

The producer defines `measured_yield = relations_found / trials` and
`yield_over_ceiling_exact = measured_yield / p_exact`
(`crypto:src/cryptanalysis/ic_boundary.rs:17500, 17532`), where `p_exact` is
the counting ceiling `C(B+m−1,m)/space` with `space = #E = h·r`
(`:552-555`; `:17883` sets `space = inst.group_order`, and `:7597` sets
`group_order = n·h`). Therefore

```text
f = yield_over_ceiling_exact · p_exact
```

is recoverable, but only from a ratio rounded to four decimals (the row above
gives `0.8222`). The census may include these rows under
`--include-derived`, with `fraction_source: "derived_from_yield_over_ceiling"`
and flags `derived_rounded` and `raw_counts_not_committed`; it must not put
them in the same evidence class as raw records. All 72 rows have non-null
`yield_over_ceiling_exact`, `signed_points`, `log2_r` and a variant whose
`m` (2 or 3) is parseable.

### 2.6 `research/ic_next10_20261014` and per-study `summary.json`

The next-ten pricing summaries carry attempts but not relations. Example:

```json
"d4": { "trials": 3460.0, "S_charged": 177639907.44, "S_executed": 129.89, ... }
```

— `crypto:research/ic_next10_20261014/01-fp4-ladder/raw/summary.json`,
`.rows[0].arms.d4`

The file has 21 rows and four arm names (`d4`, `dlp`, `dlp-null`, `plain`);
there are 10 subprojects under `research/ic_next10_20261014/`. None of the
inspected summaries has `relations` or `relations_found`, so they cannot
supply `f`.

The 1,254 `research/*/summary.json` files are heterogeneous study summaries,
not a uniform relation-record schema. The inspected IC-specific ones
(`04-kummer-fourier/summary.json`, `08-quasi-subfield/decomp_summary.json`)
are arrays of per-row results without a `trials`/`relations` pair. The reader
does not scan this glob by default; doing so would produce false joins.

### 2.7 Source precedence and reconciliation

1. **Raw non-warmup session records** (`records.jsonl` with
   `counters.targets_tried` and `counters.relations_found`) are primary.
2. **Leaderboard recipe means** are primary for the ranked board, but are
   means over repetitions.
3. **Browser yields** are a mirror; use them when the record body is only in
   the artifact store. They drop warmups.
4. **Boundary `yield_over_ceiling_exact`** is derived and rounded; use only
   with `--include-derived`.
5. **Audit `table.json`** is never an input to a row; it is the golden
   cross-check.

If two primary sources for the same `(curve, arm)` disagree, the tool emits
both rows with `source` and `flags: ["source_disagreement"]`, and does not
average. The prime20 abscissa case is the worked reconciliation: 127/33,272
over all six records (includes warmups) versus 82/22,946 over the four
non-warmup records; the latter equals the browser mirror exactly.

---

## 3. Arms and references

### 3.1 Census universe

| class | count | measurable f | note |
|:--|--:|--:|:--|
| leaderboard recipes | 122 | 116 | 6 `koblitz_one_target` rows have `trials = relations = null` |
| direct session IC arms | 6 | 6 | prime20 ×2, koblitz17 ×4 |
| boundary round-5 rows | 72 | 72 derived | optional `--include-derived` |
| compact-orbit rungs | 14 | 0 | probes only, not relations |
| next-ten arms | 21 rows in `01-fp4-ladder` | 0 | `trials` only |
| audit table | 208 | 116 | golden reference |

Default output: **122 rows** (116 leaderboard + 6 session). With
`--include-derived`: **194 rows**.

### 3.2 The six direct-record arms

`N` is the subgroup order from the record (`workload.curve.r`) or the
registry's `subgroup_order`; `h` is the registry cofactor. `δ_cap` uses
`B` from `factor_base.signed_points` and `m` from the oracle string.
`1/δ` is `1/max(δ_cap, f)`.

| arm | source path | N | h | B | m | attempts | relations | f | δ_cap | 1/δ | √N | verdict |
|:--|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|--:|:--|
| `ic-p20-abscissa` | `research/ecbench_factor_bases_20261013/sessions/prime20/records.jsonl` | 562,427 | 1 | 64 | 2 | 22,946 | 82 | 0.003573608 | 0.003812050 | 262.33 | 749.95 | permissive |
| `ic-p20-glv` | same | 562,427 | 1 | 32 | 2 | 59,096 | 47 | 0.000795316 | 0.000995685 | 1,004.33 | 749.95 | **kill** |
| `alg-std` | `research/ecbench_factor_bases_20261013/sessions/koblitz17-algebraic/records.jsonl` | 65,587 | 2 | 11 | 2 | 200 | 0 | 0 | 0.002348026 | 425.89 | 256.10 | **kill** (capacity) |
| `alg-subspace` | same | 65,587 | 2 | 10 | 2 | 200 | 0 | 0 | 0.001982100 | 504.52 | 256.10 | **kill** (capacity) |
| `mitm-std` | same | 65,587 | 2 | 11 | 2 | 13,540 | 5 | 0.000369276 | 0.002348026 | 425.89 | 256.10 | **kill** |
| `mitm-subspace` | same | 65,587 | 2 | 10 | 2 | 13,540 | 4 | 0.000295421 | 0.001982100 | 504.52 | 256.10 | **kill** |

The rho reference for both prime20 arms is the same-session `rho-neg` arm:
four non-warmup records with mean `cost.total_gae = 690.75` (individual
values 655, 715, 720, 673), in the same `records.jsonl`. The measured cost of
the two IC arms is 8,496 and 16,791.75 GAE, so `IC/rho = 12.30×` and
`24.31×`. The `kill` for GLV is therefore consistent with the measured loss;
the permissive abscissa is not a claim of a gain.

For koblitz17 the same-session rho arm is `rho-frob`; its records have no
`targets_tried` counters, so the census reports its `cost.total_gae` mean
with `rho_S_unit: "GAE"` and does not form a ratio unless `cost.s` exists.

### 3.3 One-target vs multi-target

* **One-target:** all 107 measurable prime/char2 leaderboard arms, the 6
  session arms, the 72 boundary rows, and the 14 compact-orbit rungs.
* **Multi-target:** the 9 `koblitz_batch` leaderboard arms, each `targets:
  32` (`docs/ic/leaderboard.json`, `board[].targets`; e.g.
  `icv1-f2m19-tm797-9c54981b`). Their `f` is a batch average and their rho
  reference is batch rho, not one-target rho.

The audit itself treats multi-target figures as secondary
(`crypto:research/lit2026_w3_ggm_audit_20261011/README.md:10-12`). The census
sets `target_mode: "batch32"`, `verdict: "batch_secondary"`, and excludes
these rows from the primary kill count unless `--include-batch` is passed.
Their `1/δ` is still printed, because it is a valid per-label fraction; what
does not transfer is the comparison to a one-target rho.

### 3.4 Full per-curve arm enumeration

Appendix A lists every one of the 122 leaderboard recipes by curve, with the
subgroup order, cofactor, target mode, each variant's attempts/relations, and
the rho-reference code. `P1`, `K1` and `B32` are defined in Appendix A.1.
The six session arms are enumerated in §3.2; they are not in the leaderboard.

### 3.5 What the dry run says

Using the formula of §4.4 over the 116 measurable leaderboard rows, with `N`
and `h` from the registry:

```text
kills (1/δ > √N)                 0
vacuous (δ_capacity >= 1)       44      (of which 8 are batch rows)
permissive (1/δ < √N)           72      (of which 1 is a batch row)
min 1/δ                          1.000
max 1/δ                        437.788   (icv1-fp24-t1577-77336155 /
                                          mitm_m2_negfold_walk_balanced)
```

No leaderboard arm is killed. That is not a failure of the census: the
ranked bases are optimised so that `B^m/N` is of order 1, which drives
`δ_capacity` up and `1/δ` down. The kill test bites on the small-base
exploratory arms of §3.2, where `B^2/N` is `10^-3` or smaller.

If the audit's `sqrt_r_over_aut = √(N/A)` is used as the **threshold**
(`1/δ > √(N/A)`; `A = 2` for prime/char2, `A = 2n` for Koblitz; see
`examples/lit2026_w3_ggm_audit.rs:102-107`), the count is still **0** on the
116 rows. This threshold is part of "our extension, not a theorem of
2026/384" (`:103-104`); the primary verdict must use `√N`, with
`kill_under_automorphism_extension` as a secondary flag.

The choice `δ = max(δ_capacity, f)` also matters. Using `f` alone would kill
two rows, `icv1-f2m15-t131-ed7256f0/mitm_m2_negfold_walk_balanced`
(`1/f = 361` vs `√N = 128`) and
`icv1-f2m18-t393-d2c04152/mitm_m2_negfold_walk_balanced`
(`1/f = 278` vs `√N = 181`), because their cofactors `h = 2` and `h = 8`
inflate `δ_capacity` above `f`. The census flags these as
`kill_measured_only` but does not promote them: `f` is a sample, and the
audit's convention is the capacity upper bound. The flag is the honest
middle ground; a reader who distrusts the `h` multiplier can see the
disagreement without the tool silently choosing a side.

### 3.6 Arms that cannot be censused

| class | count | why | evidence path |
|:--|--:|:--|:--|
| `koblitz_one_target` leaderboard rows | 6 | `trials` and `relations` are `null`; the rule-v8 `analysis.json` has `online_trials_mean` but no relation count | `docs/ic/leaderboard.json`; `research/ic_tool_program/rule/v8/analysis.json` |
| boundary round-5 rows | 72 | raw counts not committed; only a 4-dp `yield_over_ceiling_exact` | `docs/ic/boundary_targets.json` |
| compact-orbit rungs | 14 | `probes` and `relation_checks`, not relations | `experiments/koblitz-*/ic_targets.jsonl` |
| next-ten arms | 21 rows | `trials` only, no `relations` | `research/ic_next10_20261014/*/raw/summary.json` |
| artifact-only record bodies | 1,704 manifests | `records.jsonl` body is in the artifact store, not git; only the browser mirror is readable | `research/*/sessions/*/.artifacts.json` |

The six Koblitz one-target rows are the six `koblitz` entries of
`docs/ic/leaderboard.json` (`f2m47`, `f2m57`, `f2m41`, `f2m53`, `f2m59`,
`f2m61`); their costs and matched-rho ratios exist, but no relation record
does.

---

## 4. Tool design

### 4.1 Binary and CLI

Proposed path: `src/bin/sggm_census.rs`. The repository already has
`src/bin/*.rs` with explicit `[[bin]]` entries; add:

```toml
[[bin]]
name = "sggm_census"
path = "src/bin/sggm_census.rs"
```

Build: `cargo build --release --bin sggm_census`.

```text
sggm_census [OPTIONS]

  --repo-root <PATH>     Repository root (default: current directory)
  --out <PATH>           Output JSON (default: stdout; "-" means stdout)
  --arm <SUBSTR>         Repeatable; keep rows whose arm or arm_id contains it
  --source <LIST>        leaderboard,sessions,yields,boundary (default:
                         leaderboard,sessions)
  --include-derived      Include boundary rows reconstructed from ratios
  --include-batch        Include 32-target batch rows in the kill count
  --include-capacity-only Include rows with delta_capacity but no measured f
  --uniform-landing      Also emit the c = 1 (uniform-landing) capacity variant
  --check                Run the checks of §4.6 and exit 0/3
  --audit <PATH>         Golden table for --check (default:
                         research/lit2026_w3_ggm_audit_20261011/reports/
                         run-20261011T2012Z/table.json)
  --format <json|table>  Output format (default: json; table to stdout)
  --strict               Turn schema tolerances into errors
```

Defaults are deliberately narrow: `--source leaderboard,sessions` reads no
88 MB browser file. `--source yields` is opt-in. `--out` is the only write;
the tool never writes anywhere else.

### 4.2 Modules

Single file, four internal modules (keeps the bin reviewable and avoids
touching the 1,348-line audit example):

```text
model   : ArmRow, Verdict, Source, Definitions, Census
read    : load_json, load_jsonl, RegistryIndex, LeaderboardReader,
          SessionReader, YieldsReader, BoundaryReader, AuditReader
calc    : delta_upper, delta_exponent, wilson_interval, verdict
emit    : write_json, write_table, summary
check   : check_session_vs_yields, check_manual, check_audit
```

`delta_upper` is a line-for-line port of
`examples/lit2026_w3_ggm_audit.rs:89-95`, including the `min(1, …)` cap and
the `ln C` accumulation. The golden check in §4.6 guarantees the port.

### 4.3 Readers and structs

All structs use `serde` + `serde_json`; no new dependency is needed
(`clap`, `serde`, `serde_json` are already in `Cargo.toml:319-321`). Use
`#[serde(default)]` for optional fields and ignore unknown fields: the
records are append-only and gain fields.

```rust
#[derive(Deserialize)]
struct Leaderboard { board: Vec<BoardEntry> }

#[derive(Deserialize)]
struct BoardEntry {
    regime: String,
    slug: String,
    log2_r: f64,
    #[serde(default)] cofactor: Option<f64>,
    reference: String,
    reference_s: f64,
    #[serde(default = "one")] targets: u32,
    recipes: Vec<Recipe>,
}

#[derive(Deserialize)]
struct Recipe {
    variant: String,
    m: u32,
    base_points: f64,
    #[serde(default)] trials: Option<f64>,
    #[serde(default)] relations: Option<f64>,
    #[serde(default = "one")] repetitions: f64,
    s: f64,
    #[serde(default)] ratio_rho: Option<f64>,
    #[serde(default)] verified: Option<bool>,
}

#[derive(Deserialize)]
struct Registry { curves: Vec<Curve> }
struct Curve { slug: String, representations: Vec<Repr> }
struct Repr { curve: CurveRepr }
struct CurveRepr {
    subgroup_order: String,          // u128, parse with str::parse
    #[serde(default)] cofactor: Option<f64>,
    #[serde(default)] automorphisms_available: Option<u32>,
}

#[derive(Deserialize)]
struct Browser { yields: Vec<YieldRow>, #[serde(default)] sessions: Vec<SessionRow> }

#[derive(Deserialize)]
struct YieldRow {
    run_id: String, session_id: String, arm: String, status: String,
    curve: String,
    #[serde(default)] log2_r: Option<f64>,
    #[serde(default)] target_index: Option<u32>,
    #[serde(default)] trials: Option<f64>,
    #[serde(default)] relations: Option<f64>,
    #[serde(rename = "yield", default)] yield_fraction: Option<f64>,
}

#[derive(Deserialize)]
struct Record {
    schema: String, arm: String, #[serde(default)] warmup: bool,
    #[serde(default)] round: u32,
    method: Method, workload: Workload, outcome: Outcome,
    #[serde(default)] counters: Option<Counters>,
    #[serde(default)] factor_base: Option<FactorBase>,
    #[serde(default)] cost: Option<Cost>,
}
struct Counters {
    #[serde(default)] targets_tried: Option<u64>,
    #[serde(default)] relations_found: Option<u64>,
}
struct Method { family: String, #[serde(default)] params: serde_json::Value }
struct Workload { curve: RecordCurve }
struct RecordCurve { slug: String, r: u64 }   // r is the subgroup order
struct Outcome { status: String }
struct FactorBase { #[serde(default)] signed_points: Option<u64> }
struct Cost { #[serde(default)] total_gae: Option<f64>, #[serde(default)] s: Option<f64> }
```

`N` is parsed as `u128` from the registry string, then converted to `f64`
only for `ln`/`sqrt`. `N ≤ 2^61` on the board; `f64` has 53 bits of mantissa,
which is ample for a logarithm but **not** for exact integer equality, so
the output prints `N` as a JSON integer (u128) and all derived values as
`f64`.

Session grouping key: `(session_id, curve, arm)`. Sum only
`schema == "ecbench.record/v1"`, `warmup == false`,
`method.family == "ic"`, `outcome.status == "verified"`, and rows where both
counters are present. Lines whose `schema` is anything else are skipped with
a `skipped_schema` counter, not treated as an error: `records.jsonl` is not
uniform across studies (for example the n83 control records have no
`ecbench.record/v1` wrapper). The record's `workload.curve.r` is the subgroup order;
this is essential for binary curves, where `#E = h·r` (e.g. `f2m17`:
`#E = 131,174`, `r = 65,587`, `h = 2`;
`docs/curves/registry.json`, `representations[0].curve`).

Yields grouping key: `(session_id, curve, arm)`. Sum only
`status == "verified"` and both `trials` and `relations` present. Because
the mirror already omits warmups, this sum must equal the raw non-warmup sum
for the same session; §4.6 asserts it.

Boundary reader: read `.by_instance[]`, parse `m` from `variant` (`m2`/`m3`/
`m4`; `semaev_s4_pairs_and_solve_m3` → 3), compute
`#E = h·r`, `p_exact = min(1, C(B+m−1,m)/#E)`, and
`f = yield_over_ceiling_exact · p_exact`. The denominator is `#E`, not `r`:
the producer sets `space = inst.group_order`
(`crypto:src/cryptanalysis/ic_boundary.rs:17883`) and `group_order = n·h`
(`:7597`). Reject rows with `m` unparseable or `p_exact` non-finite.

Audit reader: `rows[]` with `id`, `delta_used`, `inv_delta`,
`delta_measured`, `delta_counting_upper`. Used only by `--check`.

### 4.4 Arithmetic

```text
N  = subgroup order r (u128)                       # not #E
B  = |F| signed points
m  = number of summands
h  = cofactor (torsion classes)
c  = h                                            # strict; c = 1 variant reported

δ_capacity = min(1, h · Σ_{j=1..m} C(B+j−1, j) / N)
f          = relations / attempts
δ_used     = max(δ_capacity, f)                    # audit convention
1/δ        = 1 / δ_used
δ_exp      = −ln(f) / ln(N)                        # only if 0 < f < 1
1/δ_exp    = −ln(N) / ln(f)                        # only if 0 < f < 1
sqrtN      = sqrt(N)
sqrtN_A    = sqrt(N / A),  A = 2 (prime/char2), 2n (Koblitz)
bound      = min(sqrtN, 1/δ)                       # primary
bound_A    = min(sqrtN_A, 1/δ)                     # secondary, not a theorem
bound_aut  = min(sqrtN_A, 1/(A·δ))                 # audit's stronger form, not a theorem
```

`delta_exponent = −ln f / ln N` is the card's exponent arithmetic
(`card.json:21`); it is computed and printed as `delta_exponent`. The field
named `delta` is `δ_used`, not `delta_exponent`; §1.5 gives the reason. If a
consumer wants the literal exponent reading, it must read `delta_exponent`.

The audit also reports the uniform-landing variant `c = 1` (its
`delta_uniform_landing`); the census emits it as
`delta_capacity_uniform` and `bound_group_ops_uniform` when
`--uniform-landing` is passed. The default stays `c = h`, matching
`table.json`.

The binomial is computed in log space exactly as the audit does:

```rust
fn ln_multiset(f: f64, j: u32) -> f64 {
    let mut acc = 0.0;
    for i in 0..j { acc += (f + i as f64).ln() - (i as f64 + 1.0).ln(); }
    acc
}
fn delta_upper(f: f64, m: u32, r: f64, c: f64) -> f64 {
    let mut s = 0.0;
    for j in 1..=m { s += (ln_multiset(f, j) + c.ln() - r.ln()).exp(); }
    s.min(1.0)
}
```

— exact port of `crypto:examples/lit2026_w3_ggm_audit.rs:72-95`

Guards:

| condition | action |
|:--|:--|
| `attempts` null or `≤ 0` | no row; add to `unmeasurable` with `reason: "no_attempts"` |
| `relations` null | no row; `reason: "no_relations"` |
| `relations > attempts·(1+1e-9)` | error `E_REL_GT_TRIALS`; do not clamp |
| `f == 0` | `δ_measured = 0`; `δ_exp = null`; `1/δ_exp = null`; flag `zero_hits`; use `δ_capacity` if present, else `verdict: "provisional"` |
| `f == 1` | `δ_exp = 0`; `1/δ_exp = null`; flag `fraction_at_ceiling`; `δ_used = 1`; `verdict: "vacuous"` |
| `δ_capacity ≥ 1` | cap at 1; flag `capacity_capped`; `verdict: "vacuous"` |
| `N ≤ 1` | error `E_BAD_N` |
| `m` missing or 0 | `δ_capacity = null`; flag `no_capacity_bound`; `verdict: "provisional"` |
| `h` missing | use 1.0, but flag `cofactor_defaulted`; never silently |
| `A` missing | use 2.0, flag `A_defaulted` |
| `f` outside `(0,1)` | exponent null; flag per the cases above |

A zero count is not proof that δ = 0. For `f = 0` the tool reports the
one-sided 95 % upper bound `1 − 0.05^(1/T)` (equivalently `≈ 3/T` for large
`T`) as `fraction_upper_95`, and never emits a finite `1/δ` from `f = 0`
alone. For `T = 200` that bound is `0.0149`, so `1/f_upper > 67`, which is
still below `√65587 = 256`; the koblitz17 algebraic arms are killed by
**capacity**, not by their zero counts.

Read `m` from `detail.decomposition.summands` first; fall back to
`method.params.summands`, then to parsing `method.params.oracle`. If none is
present, set `δ_capacity = null` and flag `no_capacity_bound`; do not guess.

For nonzero `f`, report the Wilson 95 % interval `[f_lo, f_hi]` with
`n = attempts` (for leaderboard means, `n = trials·repetitions` and
`x = f·n`). Flag `ci_crosses_kill_threshold` when `f_lo < 1/√N < f_hi`. The
point verdict stays audit-compatible; the flag tells the reader when the
sample cannot separate kill from permissive.

### 4.5 Output schema

`sggm-census/v1`, one JSON object. No timestamp by default (determinism);
`--stamp` may add one.

```json
{
  "schema": "sggm-census/v1",
  "tool": "sggm_census 0.1.0",
  "repo": {
    "root": ".",
    "commit": "c85b2ff94874ed9655e21a4e5fbd39c7327282cd",
    "dirty": false
  },
  "definitions": {
    "delta": "fraction of subgroup labels constrained by star; used as max(capacity, measured)",
    "delta_used": "max(counting upper bound, measured relations/trials): the weakest bound any record admits",
    "one_over_delta": "1/delta_used; group-operation coefficient, comparable with sqrt(N)",
    "delta_exponent": "-ln(fraction)/ln(N); derived descriptor, not the SGGM delta",
    "ec_scope": "lab mapping of ePrint 2026/384 to EC IC; the paper's EC statement is unextracted"
  },
  "rows": [
    {
      "arm": "icv1-fp10-t5-192cb216/mitm_m2_negfold_walk_balanced",
      "arm_id": "icv1-fp10-t5-192cb216/mitm_m2_negfold_walk_balanced",
      "source": "leaderboard",
      "source_path": "docs/ic/leaderboard.json",
      "source_pointer": "board[slug=icv1-fp10-t5-192cb216].recipes[variant=mitm_m2_negfold_walk_balanced]",
      "family": "prime",
      "curve": "icv1-fp10-t5-192cb216",
      "N": 823,
      "N_source": "docs/curves/registry.json:12446",
      "cofactor": 1.0,
      "m": 2,
      "base_points": 10.0,
      "attempts": 92.0,
      "relations": 5.66666666667,
      "repetitions": 3.0,
      "fraction": 0.06159420289858696,
      "delta": 0.07897934386391253,
      "one_over_delta": 12.66153846153846,
      "delta_measured": 0.06159420289858696,
      "delta_capacity": 0.07897934386391253,
      "delta_capacity_capped": false,
      "delta_exponent": 0.415195249,
      "one_over_delta_exponent": 2.408505,
      "A": 2.0,
      "sqrt_N": 28.688,
      "sqrt_N_over_A": 20.285,
      "bound_group_ops": 12.66153846153846,
      "bound_group_ops_A": 20.285462775100793,
      "bound_group_ops_aut": 6.33076923076923,
      "verdict": "permissive",
      "flags": [],
      "target_mode": "single",
      "targets": 1,
      "rho_reference": "matched rho, negation map (A = 2), one target",
      "rho_reference_path": "docs/ic/leaderboard.json board[slug=icv1-fp10-t5-192cb216].reference",
      "rho_S": 3.604878385,
      "rho_S_unit": "s",
      "arm_S": 22.8490996547,
      "ratio_rho": 6.33838293956
    }
  ],
  "summary": {
    "rows": 122,
    "kills": 5,
    "permissive": 72,
    "vacuous": 36,
    "provisional": 0,
    "batch_secondary": 9,
    "by_source": { "leaderboard": 116, "sessions": 6 }
  },
  "unmeasurable": [
    {
      "source": "leaderboard",
      "arm": "icv1-f2m47-t22705043-f4e44623/koblitz_one_target",
      "reason": "no_attempts",
      "path": "docs/ic/leaderboard.json"
    }
  ],
  "checks": [
    { "check": "session_vs_yields", "arm": "ic-p20-abscissa", "ok": true,
      "detail": "records 22946/82 == yields 22946/82" },
    { "check": "audit_table", "rows": 208, "ok": true,
      "detail": "all overlapping ids match delta_used and inv_delta to 1e-12" }
  ]
}
```

`--format table` prints one line per row, in this column order, which is the
"1/δ beside matched rho" view the thesaurus asks for:

```text
arm  N  attempts  relations  fraction  delta  1/delta  sqrt_N  rho_S  rho_S_unit  verdict
```

Field notes:

* The sample summary is a full default run (116 leaderboard + 6 session), so
  its 5 kills are the session kills of §3.2; the leaderboard-only counts are
  in §3.5. A row is counted under exactly one verdict, so the 8 vacuous batch
  rows appear in `batch_secondary`, not in `vacuous`.
* `delta` is `delta_used`; `one_over_delta` is its reciprocal (the audit's
  `inv_delta`). There is deliberately no bare `delta_exponent` alias.
* `bound_group_ops` is the primary `min(√N, 1/δ)`;
  `bound_group_ops_A` is the audit's non-theorem extension
  `min(√(N/A), 1/δ)`; `bound_group_ops_aut` is its stronger form
  `min(√(N/A), 1/(Aδ))`.
* `rho_S` always carries `rho_S_unit`; the census never compares seconds
  with GAE. `arm_S` is the arm's own `s` or mean `total_gae` with the same
  unit implied by `rho_S_unit`.
* `N_source` cites the registry line when the order came from there; for
  session rows it cites the record's `workload.curve.r`.
* `flags` is a sorted string array, so output is stable.
  `kill_measured_only` means `1/f > √N` while `1/δ_used ≤ √N`; it is a
  disagreement flag, not a verdict (see §3.5).

Verdicts:

| verdict | condition | meaning |
|:--|:--|:--|
| `kill` | `1/δ > √N` | `min(√N,1/δ)=√N`; no sub-`√N` exponent gain in the lab's mapping |
| `permissive` | `1/δ < √N` and `δ_capacity < 1` | the bound is below `√N`; a gain is not excluded (not a claim of one) |
| `vacuous` | `δ_used ≥ 1` | bound is 1; certifies nothing |
| `provisional` | no `δ_capacity` | measured only; a kill cannot be certified |
| `batch_secondary` | `targets > 1` and no `--include-batch` | reported, not counted |
| `no_data` | no attempts/relations | see `unmeasurable` |
| `censored_zero` | `f = 0`, no capacity | only `f_upper_95` is reported |

### 4.6 Independent checks

The tool's `--check` mode performs three checks and exits 3 on any failure.

**Check 1 — two readers, one arm, exact equality.**

Arm `ic-p20-abscissa` in
`research/ecbench_factor_bases_20261013/sessions/prime20/`:

```text
records.jsonl, warmup == false:
  attempts  = 7274 + 4506 + 3347 + 7819 = 22946
  relations = 25 + 16 + 11 + 30         = 82

docs/browser/data.json, session_id = ECBS1hdb581ed962a0:
  attempts  = 7274 + 4506 + 3347 + 7819 = 22946
  relations = 25 + 16 + 11 + 30         = 82
```

Each arm's six records include two `warmup: true` round-0 records; the
six-record totals are 33,272/127 (abscissa) and 71,440/61 (GLV), which are
**not** the right numbers. The check asserts the non-warmup equality, not the
six-record sum.

**Check 2 — by-hand arithmetic from the session record.**

```text
f        = 82 / 22946            = 0.003573607600453
δ_cap    = (64 + C(65,2)) / 562427
         = (64 + 2080) / 562427  = 0.003812050274969
δ_used   = max(δ_cap, f)         = 0.003812050274969
1/δ      = 1 / 0.003812050274969 = 262.326026119403
√N       = √562427               = 749.95
δ_exp    = −ln(0.003573607600453) / ln(562427) = 0.425541736
1/δ_exp  = 2.349946
```

The tool asserts these to 1e-9 relative. The capacity term uses
`B = 64` signed points (`factor_base.signed_points`), `m = 2`
(`detail.decomposition.summands`; the oracle string is
`"mitm:negation_folded=1"`), `h = 1`.

**Check 3 — golden audit table.**

For `id = icv1-fp10-t5-192cb216/mitm_m2_negfold_walk_balanced`,
`table.json` has:

```json
"delta_counting_upper": 0.07897934386391253,
"delta_measured": 0.06159420289858696,
"delta_used": 0.07897934386391253,
"inv_delta": 12.66153846153846
```

— `crypto:research/lit2026_w3_ggm_audit_20261011/reports/run-20261011T2012Z/table.json:558-566`

The tool recomputes `5.66666666667 / 92 = 0.06159420289858696`,
`(10 + 55)/823 = 0.07897934386391253`, and `1/0.07897934386391253 =
12.66153846153846`; all match. It then repeats this for every overlapping id
in the 208-row table and asserts `delta_used` and `inv_delta` to 1e-12
relative. This is the regression gate that makes the Rust port trustworthy
without modifying the audit example.

**Optional Check 4 — no double counting.** Assert that
`(session_id, curve, arm)` groups from `--source yields` are disjoint from
the leaderboard rows unless `--check-overlap` is passed; overlaps are
reported as `source_disagreement`, not summed.

### 4.7 Errors, exit codes, determinism, performance

| exit | meaning |
|--:|:--|
| 0 | success |
| 2 | input/schema error (`E_BAD_N`, `E_REL_GT_TRIALS`, unreadable file) |
| 3 | `--check` mismatch |
| 4 | no rows after filters |

* No network, no database, no artifact-store access. Missing artifact bodies
  are an expected `unmeasurable` entry, not an error.
* Deterministic: rows sorted by `(family, curve, arm_id)`; flags sorted;
  no timestamps unless `--stamp`; `serde_json` uses shortest round-trip
  float formatting.
* Memory (estimated, not measured): leaderboard + registry path is small
  (registry 22.5 MB, leaderboard 10.3 MB; typed parse ≲ 150 MB).
  `--source yields` reads the 88.4 MB `data.json`; typed parse of
  `.yields`/`.sessions` peaks around 300–400 MB, within the card's 8 GB.
* Time (estimated): leaderboard path < 1 s; yields path a few seconds; no
  heavy jobs.

### 4.8 Tests

Unit:

1. `delta_upper(10.0, 2, 823.0, 1.0) == 0.07897934386391253` (1e-15).
2. `1.0 / delta_upper(...) == 12.66153846153846`.
3. `delta_exponent(0.06159420289858696, 823.0) == 0.415195249` (1e-9).
4. Guards: `f=0` → exponent null + `zero_hits`; `f=1` → exponent 0 +
   `fraction_at_ceiling`; `relations > attempts` → `E_REL_GT_TRIALS`.
5. `delta_upper` cap: `B=274, m=3, N=2097533, h=8` → 1.0 and
   `capacity_capped`.

Integration:

6. `--repo-root . --source leaderboard --out /tmp/census.json` produces 116
   rows; `--arm mitm_m2_negfold_walk_balanced` filters to the expected 13.
7. `--check` on prime20 reports `records 22946/82 == yields 22946/82`.
8. `--check --audit …/table.json` matches all 208 ids.
9. `--source sessions` finds the six arms of §3.2 (prime20 ×2, koblitz17
   ×4) among the committed session records.
10. `--include-derived` adds 72 boundary rows, all with
    `fraction_source: "derived_from_yield_over_ceiling"`.

Golden test data: the prime20 and koblitz17 session directories, the
leaderboard fp10 row, and the audit table. Do not commit a generated census
under `docs/`; the card's `land` is `research/sggm_census_20261201`.

### 4.9 Build and landing

```sh
cargo build --release --bin sggm_census
target/release/sggm_census --repo-root . --out /tmp/census.json
target/release/sggm_census --repo-root . --check
```

The card's run argv is `target/release/sggm_census --out {out}/census.json`
(`card.json`, `run.argv`). The tool writes only `--out`; it must refuse to
overwrite a tracked file. A safe default is to require `--out` outside the
repository, or to allow only the card's land directory
`research/sggm_census_20261201/` under the root.

---

## 5. What is not measurable, and what the census cannot conclude

### 5.1 Coverage gaps

1. **Six Koblitz one-target leaderboard arms.** `trials` and `relations` are
   `null` (`docs/ic/leaderboard.json`, `koblitz` entries). Their cost and
   matched-rho ratios exist, but no relation record does. The rule-v8
   `analysis.json` carries `online_trials_mean` and no relation count.
2. **Seventy-two boundary round-5 rows.** Raw counts are not committed; only
   `yield_over_ceiling_exact` (4 dp) is. The census can reconstruct `f` but
   cannot verify it against counts.
3. **Fourteen compact-orbit rungs.** `ic_targets.jsonl` carries `probes`,
   `relation_checks` and `target_ms`, not relations; the audit marks them
   `unit_not_group_operations` and supplies no `δ_measured`.
4. **Next-ten arms.** `trials` only; no `relations`.
5. **1,704 artifact-only record bodies.** The manifests declare a
   `records.jsonl`, but the body is in the artifact store; only the browser
   mirror is committed. Without the store, the census cannot see warmups,
   dropped rounds, or record-level fields the mirror omits.
6. **1,254 per-study `summary.json` files.** No uniform relation schema was
   found in the files inspected; the tool does not scan them by default.

### 5.2 Statistical and modelling limits

* `f = R/T` is a **target-sampling** fraction. It does not see structure used
  in linear algebra, verification, oracle setup, or the descent stage. The
  SGGM δ is a label-constrained fraction; the audit's `max(count, measured)`
  is a mapping choice, not an identity.
* `δ_capacity` is an upper bound under the lab's m-sum mapping. It assumes
  the factor base is the constrained set and that torsion contributes `h`
  classes. A different oracle (algebraic, SAT, pair-and-solve) may constrain
  a different set; the census inherits the audit's assumption and flags it
  `mapping_assumption`.
* A zero count is not δ = 0. With `T = 200`, the 95 % upper bound is
  `1 − 0.05^(1/200) = 0.0149`; the data are compatible with a small but
  non-zero δ. The koblitz17 algebraic arms are killed by capacity, not by
  their zero counts.
* The leaderboard's `trials`/`relations` are means over the row's
  `repetitions` (3 on the fp10 row; `build_ic_leaderboard.py:485-486`); a
  Wilson interval on the mean is an approximation, flagged
  `interval_on_means`.
* Toy-scale `f` is not a deployed-scale δ. `δ_capacity` depends on `B(N)`
  and `m`; extrapolating to n = 131 or 256 requires a base-size model. The
  thesaurus's ECC2K-130 use (`δ > 2^−60.8`, `structure-generic.md:426`) is
  not supported by any committed relation record at that size.
* The paper's EC statement is unextracted; the whole exercise is the lab's
  mapping (`structure-generic.md:420`). A `kill` is in-model, not a theorem
  about ECDLP.

### 5.3 Conclusions the tool must refuse

* **"This arm is dead."** A `kill` says the SGGM model, as mapped, gives no
  sub-`√N` exponent bound. It does not say the measured cost is wrong, nor
  that a constant-factor win or a different model cannot apply.
* **"This arm is fast."** A `permissive` verdict says only `1/δ < √N`; the
  bound is below rho, so a gain is not excluded. It is not evidence of one.
* **"δ = 0."** Zero hits are censored; report `fraction_upper_95`.
* **"The batch result transfers to one target."** Batch rows have
  `target_mode: batch32` and `verdict: batch_secondary`.
* **"The Koblitz n=131 / P-256 row is killed."** No committed relation
  record in this census covers it.
* **"1/δ_exp is the cost."** The exponent is descriptive; `1/δ_exp` has no
  group-operation meaning.
* **"The paper proves this for EC."** It does not, in the copy the lab read.

### 5.4 What would change the answer

1. Commit `relations_found`/`trials` for the six Koblitz one-target runs
   (the rule-v8 producer already computes `online_trials_mean`).
2. Commit raw counts alongside `yield_over_ceiling_exact` for the 72
   boundary rows.
3. Add `counters.relations_found` to the compact-orbit target records.
4. Extract the EC statement of ePrint 2026/384, or prove the lab's mapping
   (the 2026/384 EC section is the stated gap).
5. Instrument the artifact-store sessions so their `records.jsonl` bodies are
   readable at the pinned commit, not only through the browser mirror.

---

## Appendix A — every leaderboard recipe

Values are the committed means over repetitions, rounded to 2 dp for this
listing; the tool reads the unrounded JSON numbers. `-` means `null`.
`N` is the **subgroup order** (`representations[0].curve.subgroup_order`),
not `#E`; `h` is the cofactor. Each row's source is
`docs/ic/leaderboard.json` → `board[slug=<curve>].recipes[variant=<arm>]`;
each curve's rho reference is the same object's `reference` and
`reference_s`.

<!-- BEGIN GENERATED APPENDIX A -->
| family | curve | N (subgroup order) | h | targets | arms (attempts/relations, means) | rho ref |
|:--|:--|--:|--:|--:|:--|:--|
| prime | `icv1-fp10-t5-192cb216` | 823 | 1 | 1 | mitm_m2_negfold_walk_balanced(92/5.67), mitm_m3_negfold(14.33/14.33), mitm_m2_negfold_walk(28/11.67), mitm_m3_negfold_walk(12.67/12.67), mitm_m3(14.33/14.33), mitm_m2_negfold(30.67/14.33), semaev_s3_roots_m2(30.67/14.33), mitm_m2(30.67/14.33), direct_subtraction_m2(30.67/14.33) | P1 |
| prime | `icv1-fp12-t19-d4a315df` | 3889 | 1 | 1 | mitm_m2_negfold_walk(95/14), mitm_m2_negfold_walk_balanced(242/7.33), mitm_m3_negfold_walk(17/13.67), mitm_m3_negfold(18/14.33), mitm_m3(18/14.33), mitm_m2_negfold(94.67/12), mitm_m2(94.67/12), semaev_s3_roots_m2(94.67/12), direct_subtraction_m2(94.67/12) | P1 |
| prime | `icv1-fp14-tm43-158b6914` | 16231 | 1 | 1 | mitm_m2_negfold_walk_balanced(500/11.67), mitm_m2_negfold_walk(166.67/22), mitm_m3_negfold_walk(29/27.33), mitm_m3_negfold(27.67/26.67), mitm_m3(27.67/26.67), mitm_m2_negfold(161.33/24), mitm_m2(161.33/24), semaev_s3_roots_m2(161.33/24), direct_subtraction_m2(161.33/24) | P1 |
| prime | `icv1-fp16-t351-d433f24e` | 65003 | 1 | 1 | mitm_m2_negfold_walk_balanced(1210.33/16.33), mitm_m2_negfold_walk(314.33/44.67), mitm_m3_negfold_walk(52.67/52), mitm_m3_negfold(53/52.67), mitm_m3(53/52.67), mitm_m2_negfold(359.67/42), mitm_m2(359.67/42), direct_subtraction_m2(359.67/42), semaev_s3_roots_m2(359.67/42) | P1 |
| prime | `icv1-fp18-t175-45770ebc` | 261673 | 1 | 1 | mitm_m2_negfold_walk_balanced(1913.67/18.33), mitm_m2_negfold_walk(1293.67/38.67), mitm_m3_negfold_walk(79.67/56.67), mitm_m3_negfold(78.33/58.67), mitm_m3(78.33/58.67), mitm_m2_negfold(1067.67/33), mitm_m2(1067.67/33), semaev_s3_roots_m2(1067.67/33), direct_subtraction_m2(1067.67/33) | P1 |
| prime | `icv1-fp20-t1293-3c2999ba` | 1046999 | 1 | 1 | mitm_m2_negfold_walk_balanced(6195.67/30.67), mitm_m2_negfold_walk(2260.67/70), mitm_m3_negfold_walk(120.33/113), mitm_m3_negfold(117.67/109.33), mitm_m3(117.67/109.33), mitm_m2_negfold(1746/65.67), mitm_m2(1746/65.67), semaev_s3_roots_m2(1746/65.67), direct_subtraction_m2(1746/65.67) | P1 |
| prime | `icv1-fp22-tm1267-a5acaf6d` | 3291679 | 1 | 1 | mitm_m2_negfold_walk_balanced(15105.67/49), mitm_m2_negfold_walk(3485/129.33), mitm_m3_negfold_walk(209.67/209.33), mitm_m3_negfold(218.33/218), mitm_m3(218.33/218), mitm_m2_negfold(3118/124.33), mitm_m2(3118/124.33), semaev_s3_roots_m2(3118/124.33), direct_subtraction_m2(3118/124.33) | P1 |
| prime | `icv1-fp24-t1577-77336155` | 10933753 | 1 | 1 | mitm_m2_negfold_walk_balanced(30007/68.33), mitm_m2_negfold_walk(12837/150.67), mitm_m3_negfold_walk(258.67/229.33), mitm_m3_negfold(265.33/232), mitm_m3(265.33/232), mitm_m2_negfold(11612/137), mitm_m2(11612/137), direct_subtraction_m2(11612/137), semaev_s3_roots_m2(11612/137) | P1 |
| char2 | `icv1-f2m15-t131-ed7256f0` | 16319 | 2 | 1 | mitm_m2_negfold_walk(543.33/9.67), mitm_m2_negfold_walk_balanced(2530/7), mitm_m3_negfold_walk(149.33/15), mitm_m3_negfold(106.33/15.33), mitm_m3(106.33/15.33), mitm_m2_negfold(631.33/8), semaev_s4_pairs_and_solve_m3(116.67/15.67) | P1 |
| char2 | `icv1-f2m18-t393-d2c04152` | 32719 | 8 | 1 | mitm_m2_negfold_walk_balanced(2225.67/8), mitm_m2_negfold_walk(800.67/13.67), mitm_m3_negfold_walk(106.67/32), mitm_m3_negfold(97.33/26), mitm_m3(97.33/26), mitm_m2_negfold(908.33/14.33), semaev_s4_pairs_and_solve_m3(97.33/24.33) | P1 |
| char2 | `icv1-f2m21-t2591-de54d72e` | 1047281 | 2 | 1 | mitm_m2_negfold_walk_balanced(21732/22.67), mitm_m2_negfold_walk(11589.33/35.33), mitm_m3_negfold_walk(476.33/58), mitm_m3_negfold(406.67/57.67), mitm_m3(406.67/57.67), mitm_m2_negfold(10149.33/36.33), semaev_s4_pairs_and_solve_m3(407.67/57.67) | P1 |
| char2 | `icv1-f2m24-tm3047-2d0c0e8c` | 2097533 | 8 | 1 | mitm_m2_negfold_walk_balanced(32454.67/40.33), mitm_m2_negfold_walk(18468/85), mitm_m3_negfold_walk(386/129.67), mitm_m3_negfold(365/131), mitm_m3(365/131), mitm_m2_negfold(16513.67/72), semaev_s4_pairs_and_solve_m3(365.33/131) | P1 |
| char2 | `icv1-f2m27-t12543-569dca8b` | 22367531 | 6 | 1 | mitm_m2_negfold_walk_balanced(153867.67/39.67), mitm_m2_negfold_walk(86132.67/90.33), mitm_m3_negfold_walk(1481.67/240.67), mitm_m3_negfold(1497.67/245), mitm_m3(1497.67/245), mitm_m2_negfold(112779/122.33), semaev_s4_pairs_and_solve_m3(1499.33/245) | P1 |
| koblitz | `icv1-f2m47-t22705043-f4e44623` | 106781081677 | 1318 | 1 | koblitz_one_target(-/-) | K1 |
| koblitz | `icv1-f2m57-tm747311035-c1f545af` | 275295876199 | 523492 | 1 | koblitz_one_target(-/-) | K1 |
| koblitz | `icv1-f2m41-tm2308219-7f48b14a` | 549756390943 | 4 | 1 | koblitz_one_target(-/-) | K1 |
| koblitz | `icv1-f2m53-tm56619371-dac20a85` | 21044858204113 | 428 | 1 | koblitz_one_target(-/-) | K1 |
| koblitz | `icv1-f2m59-tm943548413-98844ecc` | 25179555920633 | 22894 | 1 | koblitz_one_target(-/-) | K1 |
| koblitz | `icv1-f2m61-t158598901-ab42b6c5` | 162888033982417 | 14156 | 1 | koblitz_one_target(-/-) | K1 |
| koblitz_batch | `icv1-f2m19-tm797-9c54981b` | 262543 | 2 | 32 | koblitz_collection_m3_aimed(16/15) | B32 |
| koblitz_batch | `icv1-f2m23-tm5197-1f85e9e1` | 4196903 | 2 | 32 | koblitz_collection_m3_aimed(48/11) | B32 |
| koblitz_batch | `icv1-f2m45-tm6236725-40939294` | 29264761 | 1202278 | 32 | koblitz_collection_m3_aimed(32/8) | B32 |
| koblitz_batch | `icv1-f2m37-tm534059-32aad96b` | 230603167 | 596 | 32 | koblitz_collection_m3_aimed(684/8) | B32 |
| koblitz_batch | `icv1-f2m43-tm998717-e2e742b0` | 4644189029 | 1894 | 32 | koblitz_collection_m3_aimed(2280/16) | B32 |
| koblitz_batch | `icv1-f2m47-t22705043-f4e44623` | 106781081677 | 1318 | 32 | koblitz_collection_m3_aimed(2460/56) | B32 |
| koblitz_batch | `icv1-f2m41-tm2308219-7f48b14a` | 549756390943 | 4 | 32 | koblitz_collection_m3_aimed(9968/86) | B32 |
| koblitz_batch | `icv1-f2m53-tm56619371-dac20a85` | 21044858204113 | 428 | 32 | koblitz_collection_m3_aimed(16224/267) | B32 |
| koblitz_batch | `icv1-f2m61-t158598901-ab42b6c5` | 162888033982417 | 14156 | 32 | koblitz_collection_m3_aimed(66576/336) | B32 |
<!-- END GENERATED APPENDIX A -->

### A.1 Rho-reference codes

| code | exact `reference` string | path |
|:--|:--|:--|
| `P1` | "matched rho, negation map (A = 2), one target" | `docs/ic/leaderboard.json` → `board[slug=<curve>].reference`; `reference_s` in the same object |
| `K1` | "one-target matched rho on the same point, its set-up plus its walk (§23's rule; rule v8's batched canonicalisation, at main)" | same |
| `B32` | "batch rho, signed Frobenius and negation, the same 32 targets (a 32-target batch: a historical diagnostic under AGENTS.md's one-target rule)" | same |

For the six session arms of §3.2 the reference is the same-session rho arm
in `records.jsonl` (`rho-neg` for prime20; `rho-frob` for koblitz17), and
`rho_S` is the mean `cost.total_gae` over its non-warmup records.

---

## Appendix B — source index

| claim / datum | source |
|:--|:--|
| SGGM δ is a fraction; `T = Ω(min(√q,1/δ))` | `crypto:research/lit2026_w3_ggm_audit_20261011/README.md:19-22, 40-46` |
| IC mapping `δ ≤ c·Σ C(|F|+j−1,j)/r`; `δ = max(count, measured)` | same, `:60-71`; `report.typ:32-33` |
| Exact δ definitions and the 208-row table | `crypto:research/lit2026_w3_ggm_audit_20261011/reports/run-20261011T2012Z/table.json:3-4`; row example `:558-566` |
| Rust δ producer | `crypto:examples/lit2026_w3_ggm_audit.rs:72-95, 216-299, 302-358` |
| EC gap and "interpretation, not a theorem" | `crypto:research/lit2026_w3_ggm_audit_20261011/README.md:53-55, 72-74` |
| Thesaurus SGGM entry, action, rank 1, EC caveat, ECC2K-130 | `isogeny-labs/workspace:docs/ic-thesaurus/structure-generic.md:308-314, 377, 420, 426` |
| T23 task definition and "decomposable targets over sampled targets" | `crypto:RESEARCH_IC_LEADS_ASSESSMENT_20261018.md:156, 229-237` |
| Card's exponent wording and TODO | `crypto:backlog/XP-20261201-sggm-delta-census/card.json:10, 21-22` |
| Native requirement; Python ban | `crypto:AGENTS.md:936-953`; card `:10`; addendum `crypto:research/summation_polynomial_alternatives_20261130/ADDENDUM_lab_thesaurus_20261201.md:141-143` |
| Lemma T | `crypto:research/non_semaev_decomposition_20261113/README.md:128-181` (key `:136-139, 155-161`) |
| `decomposable fraction` definition | `crypto:research/ecdlp_weakness_census_20261104/pf_yield/README.md:15`; `docs/ecdlp-hardness-corpus/WEAKNESS_TRIAGE.md:140-142` |
| Leaderboard schema and fp10 row | `crypto:docs/ic/leaderboard.json:6146-6182` |
| Trials/relations are means; trials semantics | `crypto:scripts/build_ic_leaderboard.py:485-486, 7004` |
| Registry order/cofactor/subgroup_order | `crypto:docs/curves/registry.json:12399-12411, 12446-12447` |
| `ic_yield` view and browser generation | `crypto:AGENTS.md:1605-1609, 1614-1618` |
| Yield row definition `yield = relations/trials` | `crypto:scripts/build_lab_browser.py:653-719` (key `:702`) |
| prime20 record fields and sums | `crypto:research/ecbench_factor_bases_20261013/sessions/prime20/records.jsonl:1-18`; `session.json`, `spec.json` |
| koblitz17 record fields and sums | `crypto:research/ecbench_factor_bases_20261013/sessions/koblitz17-algebraic/records.jsonl:1-4` |
| Artifact manifests for record bodies | `research/*/sessions/*/.artifacts.json` (`artifacts.manifest/v1`) |
| Boundary row and derived fraction | `crypto:docs/ic/boundary_targets.json` `.supplementary_charged_ledger…by_instance[0]`; `src/cryptanalysis/ic_boundary.rs:552-555, 17500, 17532` |
| Next-ten trials only | `crypto:research/ic_next10_20261014/01-fp4-ladder/raw/summary.json` `.rows[0].arms.d4` |
| Compact-orbit probes | `crypto:experiments/koblitz-n37-single-target-20261004/ic_targets.jsonl:1` |

All line numbers are in the file as read at the pinned commits in the
Provenance note. JSON pointers are given instead of line numbers where the
file is large or generated.
