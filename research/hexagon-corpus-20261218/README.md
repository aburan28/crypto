# The Hexagon corpus, ingested and triaged for ECDLP relevance

**Search round** `hexagon-corpus-20261218` · 2026-12-18 · `crypto` at
`032aa80bb2`, branch `claude/hexagon-corpus-ingest-20261218`;
`cryptanalysis` at `7dae277555`, read only.
Owner's question: *"ingest details on hexagon for math and import into our
knowledge base and see where we should spend our time? I suspect some other
math development has widely opened up a new ecdlp algorithm or drastically sped
up an integral step."*

**Scope.** A literature search and a catalog ingest. No experiment was run, no
method was measured, no leaderboard row and no benchmark record follow from it.
Every claim relayed from Hexagon below is **reported by its source**, not
verified here, and is `[pcc:unverified]` unless this repository already holds
its own evidence. Hexagon runs no peer review: its operations page states that
acceptance "is not a judgment about its correctness, quality, or novelty."

---

## 1. Answer

**The suspicion is half right, and the useful half is not the half that looks
exciting.**

There *is* a December 2026 wave of subexponential and polynomial-time discrete
logarithm claims on Hexagon — eleven papers in twelve days, including a **second**
L[1/2] ECDLP paper that improves the constant of the one this lab already
imported. **Ten of the eleven were unknown to this repository and to
`cryptanalysis`** (checked by `git grep` over both; only Zhang `2612.02490` was
imported, on 2026-12-16). The constants and improvements named in this paragraph
are their authors' claims, relayed from the Hexagon records. `[pcc:unverified]`

But the break is not there. On 2026-12-18 a third party published a
verification of **both** L[1/2] ECDLP papers (`2612.03686`) and its findings are
specific and damaging:

* Zhang's Lean archive is kernel-clean — 522 modules, 22,294 constants, 15,653
  theorems, hashes matching, `#print axioms` giving only `propext`,
  `Classical.choice`, `Quot.sound` — but **the theorem it proves is an
  existential `L_q[1/2, c]`**. "Neither type specifies a numerical `c`";
  "neither explicit constant is certified". For the `sqrt 12` release,
  `LocalTape.lean` *assumes* the run stays in its region and
  `RateSqrtTwelve.lean` *assumes* the schedule bounds, "leaving the machine and
  its end-to-end time bound unformalized".
* "**No part of Kiltz's algorithm is certified by the Lean results above.**"
* The modelled cost of **one** core call at a 256-bit subgroup is
  **2^6,997.17** bit operations, and 2^8,695.17 at 384 bits.
* Even the **weight-table preprocessing alone** is about **2^132.33** at 256
  bits — already above matched rho's 2^128 — and 2^162.01 at 384 bits.
* "The evidence reviewed here demonstrates **no operational break** of NIST
  P-256, secp256k1 or NIST P-384."
* Every bullet above is quoted from `2612.03686` and relayed, not checked in this
  lab: no Lean archive was built in this container. `[pcc:unverified]`

Kiltz's own abstract agrees: *"Large hidden constants currently make this attack
impractical for NIST P-256 and secp256k1."*

That matches this lab's own independent reading from 2026-12-16 — Zhang's bound
at `D* = 1` is 2^168 at 256 bits and first falls below rho at 488 bits
(`cryptanalysis:ecdlp-ideas/zhang-l-half-sphere-sums-20261216/ASSESSMENT.md`).

**The half that is right, and worth time, is the second one: a step the lab
already measures has a sharper bound.** Two Lean-formalised, unconditional
papers bear directly on the *decomposition* stage of this lab's own
index-calculus cost model — not on the headline algorithm. See §4.

![Reported cost exponents](figures/reported-cost-exponents.svg)

*Figure 1 — reported base-two cost exponents, 256- and 384-bit, against matched
rho. Source: `2612.03686` §"What the cost estimates measure" (Layer 2 accounting
check and Appendix A), and this lab's own 2026-12-16 reading for the `D*=1` row.
Nothing in this figure is measured here; each bar is the exponent its source
reports or derives. Editable source:
[`scripts/make_figures.py`](scripts/make_figures.py). `[pcc:unverified]`*

---

## 2. What was ingested, and how to redo it

Hexagon exposes a documented read API (`/api/v1`), which makes this cheap and
repeatable: `/api/v1/works` with cursor pagination, plus `/subjects`, `/msc`,
`/tags`, an arXiv-compatible `/api/query`, and an MCP endpoint at
`https://hexagonmath.org/mcp`.

```
python3 scripts/crawl_hexagon.py                      # 57 pages, 5,670 records
python3 scripts/screen_corpus.py works.jsonl catalog/ # profile + shortlist
python3 scripts/make_figures.py                       # figures/
```

Committed here:

| file | what it is |
|---|---|
| [`catalog/screened.json`](catalog/screened.json) | the 48 works scoring ≥ 7 on the topic screen, with full abstracts and provenance labels |
| [`catalog/corpus-profile.json`](catalog/corpus-profile.json) | aggregates behind Figure 2, over all 5,670 works |
| [`scripts/`](scripts/) | crawler, screen, figures |
| [`figures/*.svg`](figures/), `figures/*.pdf` | the three figures, vector |

**Not in Git, by policy.** The full 5,670-record catalog
(`catalog/catalog-20261218.json.gz`, 667 KB) and the PNG renderings of the figures
are data files that `.artifacts/config.json` sends to the artifact store rather
than Git ([`docs/artifacts.md`](../../docs/artifacts.md)); `.gitignore` here keeps
them out. **Blocker, recorded:** they could not be pushed to the store from this
container — the AWS CLI was absent and the credentials in the environment are
rejected (`InvalidClientTokenId`), so `artifacts.py push` cannot run here. Until
someone with store access pushes them, both are reproduced from the committed
scripts: the crawl takes about 90 seconds, and the figures and profile are then
regenerated offline. Nothing in this note depends on a file that is missing.

The same ingest is registered as a `research-kb` source so the next catalog
refresh indexes Hexagon rather than leaving this a one-off (see §6).

---

## 3. What Hexagon is

![Corpus profile](figures/corpus-profile.svg)

*Figure 2 — the whole corpus (population: all 5,670 published works,
2026-09-01 to 2026-12-18; December is incomplete). Counts are exact from the
API, so no interval applies. `[pcc:unverified]` as to Hexagon's own labelling.*

The character of the archive matters more than its size, because it sets the
prior on everything below:

* **5,670 works in 3.5 months**, accelerating hard: 38 → 529 → 1,452 → 3,651.
* **241 of 5,670 (4.3%) claim a human author.** 3,745 (66%) are
  `no-human-author-claimed`.
* **1,730 (30.5%) carry `humanUnderstanding: none`** — by the depositor's own
  label, no part has been checked and understood by a human. Only 1,179 (21%)
  are labelled `all`.
* `math.NT` is the largest primary subject (1,341), so the overlap with this
  lab's subject matter is real, not incidental.
* Longest work: 3,370 pages. Median: 18.

Hexagon's AI-provenance labels are therefore the most useful triage field in the
catalog, and they are used as such throughout §4–§5.

---

## 4. Where the time is worth spending

![Pipeline attachment](figures/pipeline-attachment.svg)

*Figure 3 — where each finding attaches to the lab's index-calculus pipeline.
No statement in the diagram is verified by this lab. `[pcc:unverified]`*

### Tier 1 — cheap, decisive, and in the lab's own lane

**(1a) `2612.00647` — "Factorial coverage and additive energy of short
elliptic-curve intervals across primes of reduction"** (2026-12-07, 12 pp,
`humanUnderstanding: some`, tags include `Lean 4`, `formal verification`,
`standard-axioms`, `unconditional`; MSC 11G05/11B13/11G20/68V20).

For `F` the points of `E(F_p)` with abscissa in `[1, floor(p^{1/m})]`, it claims
an **unconditional** `|mF| = (1+o(1)) p/m!` in prime density, on a density-one
set of primes, whenever `m! >= v(p) 64^m log(2p)`.

**(1b) `2612.02823` — "Counting zero sums on elliptic curves by valuations of
Semaev polynomials"** (2026-12-16, 8 pp, `humanUnderstanding: some`, Lean +
ChatGPT + Codex). Same lane, and it **improves the sufficient condition from
`m! >= v(p) 64^m log(2p)` to `m! >= v(p) 4^m log(2p)`**, uniformly for
`2 <= m <= K log log p`. It also gives a sharp bound of `2 ord_p N` on the number
of ordered zero sums with prescribed abscissas, where `N` is the integer value of
the `n`th Semaev polynomial. Both are the paper's claims, relayed. `[pcc:unverified]`

**Why this is the item to work first.** This is exactly the *decomposition
success probability* knob in the lab's own bottleneck model — whether a target
decomposes over a small-abscissa factor base — stated unconditionally, with a
constant that moved by a factor of 16 in the exponent base, and formalised in
Lean. It is checkable against measurements this lab already has, it needs no new
mathematics to evaluate, and it is the one place in this sweep where a *bound the
lab relies on* has demonstrably sharpened. It is also the nearest thing in the
corpus to the owner's "drastically sped up an integral step": not a new ECDLP
algorithm, but a tighter bound on a step already in the pipeline.
*Status: reported by its source, not verified here.* `[pcc:unverified]`

**(1c) `2612.02872` — "Finite tests for valuations of summation polynomials over
local fields"** (2026-12-16, 35 pp, Lean + ChatGPT + Codex, same sponsor as 1b).
Local valuations of Semaev's summation polynomials, with a sharp inequality
formalised in Lean for short integral models at `p > 3`. Directly adjacent to
this lab's own last-fall-degree manuscript on summation systems.

**First concrete step for 1a–1c:** run the lab's `lean-instance-gate` statement-
fidelity check on the three Lean developments before reading the prose. The
verification paper's finding about Zhang — kernel-clean, but the certified
statement is weaker than the headline — is the failure mode to look for, and it
is the lab's own standing competence.

### Tier 2 — import and close out, do not build on

**(2a) `2612.03048` — Kiltz, "Elliptic Curve Discrete Logarithms in L[1/2, 2]
Time"** (2026-12-16, 55 pp, `no-human-author-claimed`,
`humanUnderstanding: none`, Codex 6.3). Improves Zhang's `L_q[1/2, sqrt 12]` to
`L_q[1/2, 2]` on arbitrary `E/F_q`; sums a product of four theta functions over
`[l]Z + H` in `E^4`. Its claim, relayed. `[pcc:unverified]`

**(2b) `2612.03686` — the verification paper** (2026-12-18, 8 pp, `mixed`,
`humanUnderstanding: some`, Gemini + Codex + SageMath). Quoted in §1. This is the
highest-value single document in the sweep and the cheapest to read.

Importing both closes the L[1/2] question for now with a third-party result
rather than this lab's own unaided judgement. Neither reaches T1 of
[`docs/ic/SUCCESS_CRITERIA.md`](../../docs/ic/SUCCESS_CRITERIA.md) at any size
the lab measures.

### Tier 3 — watch, do not touch

The finite-field DLP cluster: `2612.00587`, `2612.01628`, `2612.02048`,
`2612.02168`, `2612.02475`, `2612.02709`, `2612.03004`, `2612.03533`. These claim
up to **deterministic polynomial-time DLP in `F_{p^n}`**. Two observations
temper them:

* **Four of the eleven DLP-cluster papers share one sponsor** (Kaiyi Zhang:
  `2612.01628`, `2612.02048`, `2612.02475`, `2612.02490`), and `2612.02709`
  builds on Zhang's binary-field claim as established. The apparent
  corroboration is substantially one depositor, not independent confirmation.
  This is the same pattern the lab's own pre-submission review flagged for F4
  "independent agreement".
* `2612.00587` reaches its unconditional form only "building on Anthropic's
  Apache-2.0 Lean 4 formalization of its counting engine", after Version 2 had
  been conditional "on the counting theorems of Anthropic's refutation of the
  Exponential Time Hypothesis" — a premise chain worth noting before any of it
  is relied on.

The one technically interesting member is **`2612.01628`, "Deterministic discrete
logarithms in finite fields via lattice Gaussian sums"** — `L_q[1/2, 2 sqrt 6]`
with **no smoothness tests and no search for smooth integers or polynomials**, by
Poisson summation on a selected sublattice. Smoothness-free is a genuinely
different shape from index calculus, and *lattice Gaussian sums are missing
primitive #6 in this lab's own gap list* for the Zhang route
(`crypto:research/elliptic_net_implementation_assessment_20261216/ASSESSMENT.md`
§5). Worth reading. Not worth building: these are finite-field DLP, not ECDLP,
and nothing in the sweep transfers them to a prime-field elliptic curve.

---

## 5. What not to do

* **Do not build the Gaussian-sum / theta evaluator.** The 2026-12-16 assessment
  already said so on the ground that Zhang's own bound does not reach rho until
  488 bits. The new numbers strengthen it: on the Kiltz formulation the
  *preprocessing alone* is 2^132.33 at 256 bits, above matched rho, before any
  core call is made, and one modelled core call is 2^6,997.
* **Do not treat a kernel-clean Lean archive as a certified claim.** The
  verification paper's Zhang finding is the canonical counterexample: 15,653
  theorems, only the three standard axioms, and still no certified constant and
  an unformalised end-to-end machine.
* **Do not count these as corroborating each other** without checking the
  sponsor field first.
* **No leaderboard row, no benchmark record, no validation-gate entry** follows
  from anything in this note. Nothing here is a measurement.

---

## 6. Knowledge-base import

The research-kb catalog was last refreshed **2026-11-20**. It does hold a Hexagon
snapshot — `docs/web-sources/hexagonmath.org/cs-cc-20261030.md` — but that one
covers **`cs.CC` only, from 2026-10-30, 22 works**, which is why a corpus that
began on 2026-09-01 and now holds 1,341 `math.NT` papers had produced exactly one
import here.

`isogeny-labs/research-kb` PR #44 adds the companion
`docs/web-sources/hexagonmath.org/ecdlp-20261218.md`: the discrete-logarithm and
summation-polynomial bibliography from this sweep, with per-work PDF digests and
Hexagon's own provenance labels. It lands inside the **already-registered**
`web-sources` source, so the next `research-kb refresh` on the KB host indexes it
with no `sources.toml` change. The same PR records, in `docs/kzoacn-math/`, the
third-party assessment of the `ec-dlog-sqrt12-v1` release that the KB's own note
already said was required — it had written that the certified export "leaves c
existential" and that "the separate square-root-of-12 result requires its own
assessment". `2612.03686` is that assessment.

The committed catalog above is the payload for an offline ingest in the meantime.

**Blocker, recorded.** The `research-kb` MCP server is unavailable in this
container (the same blocker the 2026-12-16 Zhang assessment and the
implementation assessment both recorded: the server resolves to
`https://kb.${TUNNEL_DOMAIN}` with no `TUNNEL_DOMAIN`, and `scripts/research-kb`
reports `no executable found`). Prior art was therefore checked by `git grep`
across the `crypto` and `cryptanalysis` checkouts on disk, not by KB query.

---

## 7. Method, limits and negatives

**Method.** Full crawl of `/api/v1/works` (57 pages, 5,670 records, 0.25 s
between requests); aggregate profile; a weighted keyword screen over title,
abstract, tags, MSC, subject and cross-lists, keeping works scoring ≥ 7;
manual reading of the abstracts of the eleven DLP-cluster works, the two
summation-polynomial works, `2612.01188`, `2612.00647` and `2612.01640`
(sixteen in all); retrieval and reading of the LaTeX source of
`2612.03686` (`src.zip` SHA-256
`4d249da8bbbe994ad5e9f106df959fb44978883cc6cc5518c351814ae170dd9f`);
`git grep` of both checkouts for all eleven identifiers.

**Negatives, recorded.**

* **Nothing new on the solver or linear-algebra stages.** The screen's
  `groebner` bucket returned 15 works and every one is a false positive for this
  lab: commutative algebra, the plane Jacobian problem, sphere packing,
  tropical Grassmannians. `2612.01640` ("Unbounded degree of regularity for
  equations in 24 variables") is Ramsey theory — "degree of regularity" in the
  partition-regularity sense, unrelated to the Gröbner quantity.
* **No index-calculus paper at all.** A regex for `index calculus|decomposition
  attack|relation search` over the whole corpus returns **zero** works.
* **One `rho` hit, `2612.00527`, is a π digit-extraction paper** — a false
  positive.
* The word `integral` was deliberately excluded from the screen: in a
  math.AG-heavy corpus it matches about 600 works for algebro-geometric reasons
  and carries no signal about the ECDLP pipeline.

**Limits.**

* The screen is keyword-based over metadata. A paper that bears on ECDLP without
  naming any of the 16 patterns would be missed; the catalog is committed so the
  screen can be rerun with different patterns at no network cost.
* No paper in §4 was read beyond its abstract except `2612.03686`. The Lean
  archives were **not** built or audited here — no `elan`/`lake` in this
  container — so every statement about what they certify is relayed from
  `2612.03686`, not checked.
* Hexagon's provenance labels are depositor-supplied and unaudited.
* The corpus is a snapshot at 2026-12-18 and the archive is growing by roughly
  200 works a day.

## Sources checked

* `https://hexagonmath.org/api/v1/works` (full crawl, 2026-12-18), `/api/v1`,
  `/api/v1/subjects`, `/api/v1/msc`, `/api/v1/openapi.json`
* `https://hexagonmath.org/src/2612.03686v1` (LaTeX source, read)
* Hexagon records `2612.00587`, `2612.00647`, `2612.01188`, `2612.01628`,
  `2612.02048`, `2612.02168`, `2612.02475`, `2612.02490`, `2612.02709`,
  `2612.02823`, `2612.02872`, `2612.03004`, `2612.03048`, `2612.03533`,
  `2612.03686` (abstracts and catalog metadata)
* `crypto:research/elliptic_net_implementation_assessment_20261216/ASSESSMENT.md`
  (§4, §5, §7, §8)
* `crypto:research/elliptic_net_lhalf_20261216/README.md` and `upstream/`
* `cryptanalysis:ecdlp-ideas/zhang-l-half-sphere-sums-20261216/ASSESSMENT.md`
  (via the assessment above)
* `crypto:docs/ic/SUCCESS_CRITERIA.md` (claim tiers T0–T3)
* `git grep` over `crypto` and `cryptanalysis` for the eleven DLP identifiers —
  ten absent, one present (`2612.02490`)
