# The November–December 2026 tensor-geometry corpus: what is established, and what it changes here

**Date:** 2026-12-14 · **Runtime:** Claude Code · **Branch:** `claude/great-mccarthy-4c4637` · **PR:** #8142

Every number and status in this report is `[pcc:unverified]` unless it carries a
citation to a primary source that was fetched and read during this task. Nothing
here is a measurement taken by this lab.

**Artifacts.** `REPORT.pdf` (this report with the figure);
`figures/claim-evidence-map.svg` (Figure 1, claim/evidence map) with its
editable source `figures/claim_evidence_map.py`; `figures/build_pdf.py`
(PDF layout). The figure plots statuses recorded by hand from the sources in
§5; neither script computes a result.

![Figure 1 — claims by evidence tier](figures/claim-evidence-map.svg)

*Figure 1. Every claim in the circulating dependency graph, coloured by the
evidence actually available to this session. Solid arrow = dependency stated in
an abstract that was read; dashed = reconstruction asserted by no source read.
Only `Vojta → abc` is a stated dependency.*

---

## 0. Why this was written

A social-media thread was brought in claiming that a framework called
"arithmetic tensor geometry" had settled the matrix-multiplication exponent,
the Extended Riemann Hypothesis, `abc`, and a chain of transcendence
conjectures, and had been used to solve open Erdős problems. The thread's
dependency graph is reproduced faithfully by the corpus's actual December 11
release, so the claims are not invented — but the thread collapses four very
different evidence levels into one. This report separates them and then asks
the only question that matters here: **what, if anything, changes for this
repository's index-calculus and ECDLP program.**

The short answer is that the headline result (`ω ≤ 9/4`) is real, is
independently reproved, and **changes none of our costs**; while the result
that *would* matter to us (ERH for Dedekind zeta functions) is three days old,
unreviewed, and would — if it survives — unconditionalise a specific,
enumerated set of our class-group results. Neither is a reason to change a
cost model today.

## 1. Method and limits of this assessment

Fetched and read during this task (primary sources):

- `openai/math` `README.md` and `CONTENTS.md` (the latter read verbatim in
  chunks covering families ~1–120 and ~376–384; **families ~120–375 were read
  only in model summary and are not reliable**).
- `mathcommunity.github.io/oai-math-revised/` index and two paper landing pages.
- The community-revised LaTeX source of *Euclidean geometry in the asymptotic
  spectrum of tensors* (`intro.tex`, `prices.tex` in full; Parts II–III, where
  the central proof lives, **not read**).
- arXiv `2611.09716`, `2610.28627`, `2611.04175` (abstract pages in full; HTML
  full text for roughly the first 40 k characters of each; **remainders are
  model summary only**).

Could not be read:

- **Every OpenAI preprint PDF.** They return FlateDecode binary that the fetch
  tool cannot extract. Every statement below about a corpus paper's *content*
  therefore comes from its `CONTENTS.md` abstract or a landing page, **not from
  its proof**. This is the single largest limit of this report.
- `erdosproblems.com` (HTTP 403) and `researchgate.net` (HTTP 403).

**Blocked, and recorded as required:** the `research-kb` MCP server is not
running in this session, and the documented fallback `scripts/research-kb`
fails with `no executable found` because it resolves to
`../crypto-autoresearcher/research-kb/.venv/bin/research-kb` and that sibling
checkout is absent (`/home/user/crypto-autoresearcher` does not exist). The
lead atlas (`tools/lead_atlas.py`) is likewise absent from this checkout. The
prior-art step required by `AGENTS.md` "Knowledge base first" was therefore
performed against the **local** corpora instead — `docs/ecdlp-hardness-corpus/`
and a full-tree inventory of the repository — which is a weaker check. Novelty
is not claimed anywhere in this report.

## 2. Claim inventory, by evidence tier

Tiers used below:

| Tier | Meaning |
|---|---|
| **T-A** | Independently reproved in a separate, human-authored paper |
| **T-B** | Lean files exist *and* a named outside expert re-ran them; statement-vs-paper correspondence still unchecked |
| **T-C** | Lean files exist, nobody has checked they say what the paper says |
| **T-D** | Preprint assertion only |
| **T-E** | Social or secondary claim not traced to any paper |

### 2.1 `ω ≤ 9/4` for square matrix multiplication — **T-A**

This one is solid, and it is the only one in the set that is.

**Provenance note.** This bound is **corpus family 107**, and it is *older* than
the November 24 Euclidean-geometry family — this repository's own review of the
corpus dates to 2026-10 (`matmul_exponent.rs` module doc, "the two corpus
bounds (review of 2026-10)"), and Pass's v1 is 20 Oct 2026. The social-media
framing that bundles `ω ≤ 9/4` with the December number-theory drop is wrong
about the chronology as well as the evidence.

Three separate, human-authored arXiv papers derive the bound:

- **Doğan, Lysikov, Sakabe, Walter** (LMU Munich), arXiv `2611.09716`, 6 Nov
  2026. A self-described *exposition* that gives "a simplified variant of their
  proof that avoids spectral points", and extends the result from ℂ to **every
  field**. States a Lean formalization in a footnote (not checked here).
- **Rafael Pass** (Cornell Tech / Technion / TAU), arXiv `2610.28627`, v1 20
  Oct 2026, v2 30 Oct 2026. An **independent constructive** proof: Theorem 1.1
  gives an algorithm multiplying two `n×n` integer matrices in
  `O(n^{9/4+γ})` integer arithmetic operations for every `γ > 0`. Pass states
  the algorithm "remains 'galactic': the constants hidden in the `O(·)`
  notation are enormous."
- **Baitian Li** (Columbia), arXiv `2611.04175`, 3 Nov 2026. An exposition with
  a streamlined proof.

**Important qualification.** None of the three is *independent of OpenAI's
construction*; all three say so. Doğan et al. simplify OpenAI's proof; Pass
"isolates and generalizes a construction of OpenAI". They are independent
**verifications and simplifications**, not independent discoveries. That is
still a far stronger evidence state than any other claim in this corpus, and it
is what earns tier T-A.

None of the three disputes the bound or reports an error.

### 2.2 `ω = 9/4` *exactly* — **T-C, and the model is not what the headlines say**

This is where the public discussion goes wrong, and it is worth being precise.

- **No independent paper addresses a lower bound on `ω` above the trivial 2.**
  Doğan et al. state only `2 ≤ ω ≤ 3`. Pass gives none. Li gives none.
- The corpus landing page does claim both directions, and frames the work
  mainly as a lower bound.
- But the Lean scope note narrows the formal statement to **division-free
  circuits computing formal polynomial identities**, and the landing page's own
  summary phrases the lower bound as a count of nonscalar multiplication or
  division gates — i.e. **a lower bound in a restricted circuit model, which is
  not `ω` in the standard sense.**
- The landing page also carries the flat admission: *"Nobody has checked
  whether the Lean statements say what the paper claims."*

A genuine `ω ≥ 9/4` would be the first nontrivial lower bound on `ω` ever
proved and would be a far bigger result than the upper bound. Treating it as
established on the current evidence is not defensible. **Record it as T-C with
a model mismatch flagged.**

### 2.3 The December 11 number-theory drop — **T-C/T-D, three days old**

The thread's dependency graph is an accurate map of real corpus families, all
dated **2026-12-11**:

| Family | Title | Preprints relevant here |
|---|---|---|
| 382 | Arithmetic tensor geometry, periods and transcendence | *Arithmetic tensor geometry*; *Adelic comparison for tensors and Hodge filtrations*; *Monodromy and algebraic relations among periods*; *Schanuel's conjecture*; *The Mumford–Tate conjecture for abelian varieties*; *Algebraic independence of odd zeta values*; *The conjectures of Leopoldt and Gross–Kuz'min*; *The p-adic Schanuel conjecture* |
| 383 | Diophantine problems | *The abc conjecture*; *Vojta's conjecture and strong Bombieri–Lang*; *Effective Zilber–Pink for mixed Shimura varieties* |
| 384 | The extended Riemann hypothesis for Dedekind zeta functions | *The extended Riemann hypothesis for Dedekind zeta functions* |

What the abstracts actually claim (read from `CONTENTS.md`; **proofs not read**):

- **384 / ERH.** For every number field `K`, every zero of `ζ_K(s)` in
  `0 < Re s < 1` has real part `1/2`. The abstract states no dependence on the
  tensor papers.
- **383 / abc.** The `abc` conjecture over every fixed number field, with an
  explicit bound for `c / rad(abc)^{1+ε}`, computable for rational `ε`. The
  abstract states its input is an **effective truncated Vojta inequality** —
  this is the one dependency arrow actually asserted in any abstract.
- **382 / Arithmetic tensor geometry.** The paper of that name does *not* claim
  ERH or abc. Its abstract claims a **wire-capacity lower bound** — sharing `n`
  bits among the vertices of a unit equilateral triangle needs at least
  `3n/2 − o(n)` bits of wire capacity in some summand — applied "to limit the
  accuracy of simultaneous approximations at archimedean places and at places
  above a fixed prime."
- **382 / Schanuel's conjecture.** Claims a full proof, with the four
  exponentials conjecture as a consequence; says it "uses arithmetic estimates
  for periods", **not** that it uses the tensor papers.

**Correction to the social-media framing.** The arrows in the circulating
dependency graph are, with one exception (`Vojta → abc`), **not asserted in the
abstracts.** Whether the number-theory proofs actually run on tensor-geometry
machinery cannot be determined without reading the PDFs, which this session
could not do. The graph should be read as someone's reconstruction, not as a
stated dependency structure.

### 2.4 Verification status and provenance of the corpus as a whole

From the corpus's own `README.md` and the community site — these are the
corpus's words about itself, and they are the most important context:

- The manuscripts were "produced by an unnamed internal OpenAI model"; roughly
  4,000 problems were posed; on average "three hours of ChatGPT Pro thinking
  compute" per result. They are described as "raw research data, rather than
  polished academic papers."
- "This collection includes results at different stages of verification. Not
  all have accompanying Lean formalizations." / "Some of the unformalized
  results could have issues." / roughly "42% top-line results formalized."
- The community site: "The manuscripts are not peer reviewed… The effort is
  entirely independent and is neither sanctioned nor sponsored by OpenAI."
- On families 382–384: "Lean files exist for this result; the Lean statements
  have not been checked by people against the paper."

Reported outside reaction (secondary sources, **not verified here**; the
*Scientific American* piece is the most reliable of those retrieved):

- **Andrew Sutherland** (MIT) re-ran the Lean files and reported the ERH family
  passing — but independent checking so far "has only confirmed that the formal
  statements match the challenge files, not that they match the theorems
  claimed in the papers." That distinction is the whole ballgame, and it keeps
  family 384 at **T-B at best**.
- **Hector Pasten** (PUC Chile) called the Schanuel proof particularly
  interesting and said it had been verified.
- **David Loeffler** (NYU): the work "doesn't seem to use any of the methods of
  contemporary number theory at all."
- **Abhishek Saha**: the proof bears "little resemblance to recognisable human
  mathematics."
- **Levent Alpöge** (Anthropic) announced Claude-aided `abc` and Vojta results
  on 7 Dec 2026; coverage frames the episode as a competitive scramble, which
  is a reason for more caution about all of it, not less.
- Terence Tao sits on an outside advisory panel; his published criticism
  concerned the **October** release, not this one. He has not been reported as
  assessing the December papers.

### 2.5 The Erdős 943 / 886 claim — **T-E, unverifiable here**

The thread's claim that a radical bound from the abc paper was fed to a model
which then solved Erdős 943 (and 886) **could not be checked**:
`erdosproblems.com` returns HTTP 403 to automated fetches. No status, solver or
citation was obtained. It is recorded as an untraced social claim, and nothing
in this report depends on it.

---

## 3. What this changes for this repository

This section is the point of the task. It is based on a full read-only
inventory of the repository performed during this task; file:line citations
below come from that inventory.

### 3.1 `ω ≤ 9/4` changes **none** of our costs — and the repo already knew

The repository already ingested these corpus bounds, in
`src/cryptanalysis/matmul_exponent.rs`, which registers `ω` **with its
provenance** rather than as a bare float. It already carries:

- `CORPUS_2_258` (`ω < 2.258`), `ExistenceOnly` / `Unverified` /
  `ZeroExceptUncomputedPrimes`;
- `CORPUS_FAMILY_107` (`ω ≤ 9/4`), `ExistenceOnly` / `Unverified` / `All`.

and its module doc already states the operative conclusion:

> "Neither bound yields an algorithm: both prove that a fast decomposition
> exists. So neither changes what any solver in this repository costs."

That conclusion stands, for three independent reasons:

1. **Our relation-solve linear algebra is sparse, not dense.** The production
   engines are CADO-style filtering plus block Wiedemann and Lanczos
   (`src/cryptanalysis/ic_framework/linalg.rs`, `koblitz_sparse_la.rs`,
   `pq_wiedemann.rs`, `large_prime_graph/block_wiedemann.rs`; and in the
   `cryptanalysis` repo, `src/linalg.h` — structured Gaussian elimination then
   Lanczos). Dense Gauss–Jordan is the *reference* path
   (`ec_index_calculus.rs:2821-2829`), not the default. `ω` does not appear in
   any of them; `block_wiedemann.rs` mentions `Õ(N b^{ω−1})` only as a
   footnote describing a fast polynomial-matrix generator **that is not
   implemented**.
2. **The ecbench cost model uses an exponent in the factor-base size, not
   `ω`.** `ecbench/complexity_model.rs:127` defaults
   `linear_algebra_b_exponent: 2.0` ("two for the fixed-arity sparse Wiedemann
   work model, three for cubic dense elimination").
3. **Where `ω` genuinely enters — the Macaulay/F4 Gröbner cost models — the
   repository uses Strassen**, `MACAULAY_OMEGA = 2.807`
   (`degree_reduction.rs:921`), precisely because the faster bounds are not
   runnable. And the new 9/4 algorithm is explicitly galactic by its own
   author.

**Conclusion: a near-null result, reported as such.** No leaderboard row, no
ecbench cost and no committed benchmark depends on an assumed `ω`. The
inventory found no occurrence of `ω = 2.37` as a repo-wide default.

### 3.2 What *is* now correctable: the provenance of `CORPUS_FAMILY_107`

Two fields of that record are now **factually out of date**, and this is the
one concrete code change this task lands:

| Field | Current | Correct, with citation |
|---|---|---|
| `construction` | `ExistenceOnly` — "no algorithm can be written down from it" | **`Galactic`** — Pass, arXiv `2610.28627` Thm 1.1, constructs an `O(n^{9/4+γ})` algorithm and calls its constants "enormous" |
| `proof` | `Unverified` — "a manuscript whose proof nobody here has verified" | **independently reproved** — three human-authored arXiv papers derive it; Doğan et al. extend it to every field |

The module doc sentence "Neither bound yields an algorithm" is now false for
the 9/4 bound and is corrected in the same change.

**What this change deliberately does *not* do.** It does not promote the bound
to `ProofStatus::Published`. Doing so would make `in_characteristic` return
`Established`, which would make `best_established(2)` return 2.25 instead of
Alman et al.'s 2.371339, silently moving every cost model that calls it
(`ic_engine.rs:168`). Three one-month-old arXiv preprints, two of them
self-described expositions of the very manuscript in question, are not the same
evidence state as a peer-reviewed SODA paper. A new `ProofStatus` variant is
added that records the stronger evidence **while mapping to `Conditional`**, so
no cost model moves, and a test pins `best_established(2)` to Alman et al. to
catch any future silent shift.

**Open decision for the owner (not taken here):** whether `ω ≤ 9/4` should ever
reach `Established` in this registry, given that the only algorithm realising
it is galactic. Note that `ALMAN_ET_AL_2024` is *also* `Galactic` and *is*
`Established`, so the registry's existing policy would admit it on peer review
alone. That is a policy question about what `best_established` is for, and it
belongs to the owner.

### 3.3 The consequence that would actually matter: ERH for Dedekind zeta

If family 384 survives, it is the one result in this corpus that touches our
program — not through ECDLP itself, but through the **class-group and isogeny
tooling**.

**The derivation (mine, stated so it can be checked).** Family 384 claims ERH
for `ζ_K` of *every* number field `K`. For a number field `K` with Hilbert
class field `H`, class field theory gives
`ζ_H(s) = ∏_χ L(s, χ)` over the characters `χ` of `Cl(K)`. Every zero of each
factor `L(s, χ)` is a zero of `ζ_H(s)`. So ERH for `ζ_H` forces every zero of
every `L(s, χ)` onto the critical line. The same argument runs through ray
class fields and through the Galois closure used in effective Chebotarev. Hence
family 384, *if correct*, delivers exactly the GRH inputs that Bach's bound,
Lagarias–Odlyzko effective Chebotarev, and Jao–Miller–Venkatesan need. This is
a standard argument, not a novel one; it is spelled out so the contingency map
below is auditable rather than asserted.

Confirmed by search: Bach's bound (class group generated by primes of norm
`≤ 12 log²|Δ_K|`, GRH-conditional) **has no known unconditional analogue**; the
unconditional fallback remains the Minkowski bound, which is vastly larger.
Successive refinements (Belabas–Diaz y Diaz–Friedman 2008; Grenié–Molteni 2018;
Grenié 2022 `4 − 1/(3n)`) are all still GRH-conditional.

*Discrepancy, flagged not adjudicated:* the literature search returned Bach's
bound as `12 log²|Δ_K|`, while this repository's
`src/isogeny/class_group_subexp.rs:12-14` uses `6 ln²|D|`, also citing Bach
1990. Both forms circulate (they differ by the constant and by which
logarithm, and the imaginary-quadratic case is often quoted separately).
Nothing in this report depends on which is right, but anyone acting on the
contingency map should settle it first, because it is the factor-base bound.

**Contingency map — what would become unconditional.** Classified by the
inventory as (i) runtime-only, (ii) correctness-conditional, (iii)
parameter-choice:

| Item | Where | Class | Effect if 384 holds |
|---|---|---|---|
| `h = N` certificate for exact class numbers | `src/bin/classgroup.rs:163-166` | (ii) | Reported "exact `h`" stops being GRH-conditional |
| Exact `h` of the five P-192 fields | `research/split_prime_ecdlp_20261107/rationales/README.md:433-438, 519`; `PROTOCOL-exact-p192.md:34-36` | (ii) | Acceptance rule `N/h* ∈ [0.95,1.05]` becomes unconditional |
| PARI `quadclassunit` outputs | `research/iso1_weak_classes_20261007/.../REPORT.md:325`; `research/ghs_ipsec_isogeny_class_20261023/README.md:44-49` | (ii) | Class numbers and full-class coverage become unconditional |
| Bach generating bound `6 ln²|D|` | `src/isogeny/class_group_subexp.rs:12-14, 1804` | (iii) | Factor-base bound stops being a conditional choice |
| Class-number intervals for P-224 / P-256 | `src/cryptanalysis/class_number_estimate.rs:488-499`; `research/p224_hypothesis_ranking_20261008/README.md:66,153` | (iii) | GRH band becomes unconditional — **but** the named explicit constant `c` is a *separate* assumption and does **not** go away |
| JMV random self-reducibility | `docs/ecdlp-hardness-corpus/corpus.json:534-538` (`THEOREM-JMV-ISOGENY-REDUCTION`, `"status": "conditional"`) | (i) | Status could move from `conditional` to unconditional |
| Bridge-lemma Cor. S2 smoothing | `research/class_group_bridge_lemma_20261202/THEORY.md:231-237` | (i) | Overhead statement unconditional — **but** the step remains *unpriced*, which is a cost-accounting gap ERH does not touch |

**What it does *not* do — stated plainly.** ERH does not make ECDLP easier.
The hardness of ECDLP over `F_p` is not GRH-conditional, and the inventory
confirms **no GRH dependence anywhere in the main index-calculus path** —
relation collection, smoothness, or linear algebra
(`src/cryptanalysis/ec_index_calculus.rs`, `ic_framework/*`). Every GRH
dependency in this repository is in class-group and class-number tooling. So
the correct characterisation is: **a bookkeeping upgrade to our conditional
results, not a step toward the pinned goal.**

**And it is not actionable yet.** Family 384 is three days old, unreviewed,
with Lean files nobody has checked against the paper, and the one named expert
re-run confirmed only statement-to-challenge-file matching. Nothing in the
table above should be re-tagged until the mathematical community reaches a
verdict. The table is a *contingency map*, prepared so that if the verdict
comes, the work is already scoped.

### 3.4 One speculative lead, flagged as speculative

The *Arithmetic tensor geometry* paper's actual claimed theorem is a
communication-style lower bound — sharing `n` bits among three points costs at
least `3n/2 − o(n)` of wire capacity — which is then used to limit the accuracy
of simultaneous Diophantine approximation. That direction (an information
lower bound deployed as an arithmetic obstruction) is structurally unusual.

The reverse direction is what would interest this lab. Our current pinned work
is the affine degree of regularity of split point-decomposition encodings: we
are measuring the *unavoidable solving cost created by an information-sharing
constraint* — `m` points sharing one sum constraint through a Semaev summation
polynomial — which is at least rhyming with "geometric cost of shared
information". Our own measurements already show the shape of such an
obstruction: the split `[2,1]` plan sat 29 above its limit from degree 10 to
the censoring degree 17 (`docs/ACTIVE.md`, PR #8118).

**This is a resonance, not a result, and it should be treated as such.** Two
reasons for strong caution before spending on it:

1. The transfer direction is wrong for us. That machinery produces **lower**
   bounds; we want faster algorithms. A sharper lower bound on decomposition
   cost would tell us a lane is closed — useful for pruning, not for beating
   rho.
2. The barrier literature is not addressed. Efremenko–Garg–de Oliveira–Wigderson
   (ECCC TR17-162) show rank methods cannot prove 3-tensor rank lower bounds
   much beyond `8n`. Neither the intro nor the prices section of the Euclidean
   paper mentions that barrier at all. Until someone establishes how the
   framework gets around it, assume it does not.

**Cheapest discriminating test, if it is ever pursued:** take one of our
already-measured split encodings with a known Macaulay limit and ask whether
the triangle wire-capacity bound, instantiated on the `m = 3` summation
constraint, reproduces the measured gap. If it does not reproduce a gap we
already measured, the analogy is decorative. That test costs one afternoon
against existing data and should precede any further investment.

---

## 4. Recommendations

1. **Change no cost model.** `ω ≤ 9/4` is real and irrelevant to us; the
   algorithm realising it is galactic and our linear algebra is sparse.
2. **Land the provenance correction** to `CORPUS_FAMILY_107` (§3.2), with the
   guard test, and leave `best_established` untouched.
3. **Do not re-tag any GRH-conditional result.** Hold the §3.3 contingency map
   until the community reaches a verdict on family 384.
4. **Treat `ω = 9/4` exactly, abc, Schanuel, ERH as open.** Cite them, if at
   all, as T-C/T-D claims with their dates — never as settled mathematics.
5. **Do not spend on the tensor-geometry analogy** (§3.4) before the one-afternoon
   discriminating test against data we already have.

## 5. Sources

Primary (fetched and read this session):

- `https://github.com/openai/math` — `README.md`, `CONTENTS.md`
- `https://mathcommunity.github.io/oai-math-revised/` and its paper landing pages
- `https://raw.githubusercontent.com/mathcommunity/oai-math-revised/main/preprints/Euclidean-geometry-in-the-asymptotic-spectrum-of-tensors-November-24-2026/build/` — `intro.tex`, `prices.tex`
- `https://arxiv.org/abs/2611.09716` — Doğan, Lysikov, Sakabe, Walter
- `https://arxiv.org/abs/2610.28627` — Pass
- `https://arxiv.org/abs/2611.04175` — Li
- `https://eccc.weizmann.ac.il/report/2017/162/` — Efremenko, Garg, de Oliveira, Wigderson (barrier; cited, not re-read here)

Secondary (reported, not verified here):

- `https://www.scientificamerican.com/article/math-war-erupts-as-openai-undercuts-anthropic-proof-claims/`
- Bach-bound literature: `https://arxiv.org/pdf/1607.02430`, `https://arxiv.org/pdf/2212.09461`, `https://www.ams.org/mcom/2008-77-262/S0025-5718-07-02003-0/`

Internal (read during this task): `src/cryptanalysis/matmul_exponent.rs`,
`src/cryptanalysis/ec_index_calculus.rs`, `src/cryptanalysis/ic_framework/linalg.rs`,
`src/cryptanalysis/ecbench/complexity_model.rs`, `src/cryptanalysis/degree_reduction.rs`,
`src/isogeny/class_group_subexp.rs`, `src/bin/classgroup.rs`,
`src/cryptanalysis/class_number_estimate.rs`, `docs/ecdlp-hardness-corpus/corpus.json`.

Could not be read: all `openai/math` preprint PDFs; `erdosproblems.com` (403);
`researchgate.net` (403); `research-kb` (server down, CLI fallback broken).
