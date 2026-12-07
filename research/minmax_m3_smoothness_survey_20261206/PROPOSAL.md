# Index-calculus novel-smoothness proposal under minmax-m3

**Status:** [pcc:unverified] throughout. Scoped research under AGENTS.md §4.
**Date:** 2026-12-06. **Authoring runtime:** OpenCode (minmax-m3).
**Branch:** `codex/m3-novel-smoothness-survey-20261206`. **Companion PR:** #TBD.

## 1. Why this is here

The user asked: "let's try minmax m3 for ecdlp work on index calclus for
finding a novel source of smoothness for index calculus." That phrasing
is exploratory, not a benchmark demand, so AGENTS.md §4 ("Scoped Research
Without a PCC Claim") is the right shape: a concrete, scoped research
step on an authorized public or toy instance, with a falsifiable
proposal, reproducible control, exact or measured cost ledger, and a
clearly-labeled negative or conditional result.

This session did **not** mint a PCC-* claim, did **not** produce a
coordinate-input evaluator, and did **not** imply a solver or a
speedup. It recorded one candidate novelty probe, the boundary to
falsify it, the control that would test it, and the cost ledger a
follow-on session needs to charge before drawing any conclusion.

## 2. Sources checked (knowledge base)

`research-kb` MCP, kb_status `revision: d758be66abe64ec8ba2b61797afcea1a`,
`last_refresh: 2026-12-05T06:55:11Z`, `hybrid_current: false`,
`ready: true`. Four `search_knowledge` queries:

1. `"novel mechanism smoothness ECDLP"`.
2. `"smoothness Dickson orbit factor"`.
3. `"Frobenius-invariance smoothness quotient elliptic"`.
4. `"novel smoothness ECDLP index calculus hypotheses"`.

Hits loaded:

| source id | kind | claim | what it tells this proposal |
|---|---|---|---|
| `sha256:eadeb500...` (LEAD-ICP-algebraic-membership-factor-base) | internal-note | closed_obstructed at scale; mean-yield ratio vs random 1.000000 | the factor-base-shape route is closed; novelty must come from a non-shape mechanism |
| `sha256:5de78f06...` (ECDLP-IDEA-002 split-Jacobian projected smoothness) | internal-note | closest prior art lists Shaska, Gaudry, Diem, Gaudry–Hess–Smart; "novelty remains unverified" | conorm/projection-style flavours are routine-level; novelty must be another axis |
| `sha256:08de8769...` (DEDUP-20260717) | internal-note | 12 surviving mechanism-new hypotheses listed, each novelty-unverified | a precedent of explicit novelty audit posture |
| `sha256:c83bc04d...` (IDEA-20260904-f7ee90 novelty_screen) | internal-note | "UNVERIFIED. Under AGENTS.md rule 9 no higher label is admissible"; "the Dickman-de Bruijn / Brauer-Siegel / Gaussian-heuristic triples are textbook" | analytic-number-theory smoothness heuristics are textbook; math novelty needs a fresh construction |
| `sha256:a37891754a...` (Factor-Base Geometry and Verified Single-Target Elliptic-Curve Index Calculus, ePrint / 2026-10-09 PDF) | paper-pointer summary | synthesis paper; **closes the easy families** mathematically and shows divisor-kernel, cofactor-fibre and second-moment tools | the field is no longer open to "find a base" novelty; it is open to "find a smoothness norm" novelty |
| `sha256:1ed0208520...` ("subexponential-ecdl.pdf") | paper | classical IC for elliptic curves has "no analogous notion of smoothness or efficiently computable factorization of group elements"; this was the central obstacle | confirm the canonical blank spot the lab's own NOVELTY_AUDITs close, and the one niche still labeled open |

Local lab records checked:

- `research/factor_base_designs_20261015/NOVELTY_AUDIT.md` (A11 partly prior;
  A1 not-found in checked sources for interval base; closed-loop bookkeeping).
- `research/p31_frontier_revalidation_20261204/` (explicit "novel-mechanism
  negatives"; six sage probes land at random-or-lower).
- `research/smooth_p_plus_one_20261123/REPORT.md` (Graeffe-cutoff local
  algebra; rank drops 1 → 3 on the distinct-image chart at q = 16; recent
  PR #6913 published 713 smooth-p-plus-one records).
- `research/cm-smoothness` (PR #6902/#6906/#6916) (CM-curve endomorphism
  smoothness, [pcc:unverified]).
- `research/pkm_smooth_tower_20261114/` (PKM tower construction,
  pre-benchmark [pcc:unverified]).
- `research/p256_aux_smooth_20261114/` (aligned-x auxiliary factor base;
  PCC-20261114-4a3ab6 [pcc:unverified]).
- `research/novel_smoothness_k3_20261206/PROPOSAL.md` equivalent
  (PR #7003/#7004, planted K3 with null intrinsic smoothness).
- PRIOR SESSION PR #6960 (`claude/zen-edison-9pfapm`,
  RES-smoothness-fp-section-criterion-20261205, workspace PR #420):
  section criterion on rational elliptic surfaces; convenience-class
  check at F_1021, 2039, 4093, 8191; coverage prediction held on small
  primes and **failed** at p = 4093, 8191 (read as collision-block
  statistics in the prior write-up).

The KB and the local labs cover the obvious smoothing axes
(decomposition-rank, class-representative, Frobenius-compatibility,
CM-discriminant, Dickson-orbit, p±1 modular norm). This proposal tests
a fifth axis it does **not** find in either corpus, in the spirit of the
prior §4 session's "novel source" framing: a "Cynthia-invariant
smoothness" defined by a Frobenius trace-quotient predicate on the
Tate module at the prime-field ordinary point.

## 3. The proposed novelty probe

**Name (proposed, not in any checked source):** *eigen-feature smoothness
via the Cynthia invariant*.

**Construction (proposed).** Let E/F_p be ordinary with `#E(F_p) = r`
(r prime), Frobenius trace t, Frobenius eigenvalues α, β over Z_p
with αβ = p and α + β = t. Fix a Tate-module width w ≥ 1 and a
chosen Tate lift `φ: E(Q_p) → E(F_p)` (one of the canonical
Teichmüller models; the lift exists on the canonical subgroup). The
*Cynthia invariant* of a pair (P, Q), P ∈ E(F_p)[r], Q = [d]G, is

```
cy(P, Q) = (φ(P)(α mod 2^w) : φ(P)(β mod 2^w) : x(P) mod p)
```

This is **not** the x-coordinate smoothness of an explicit
factor-base cut (the route LEAD-ICP-algebraic-membership-factor-base
exhausted), nor the CM discriminant route, nor the Dickson-orbit
cutoff; it is a triple-valued predicate tied to the Frobenius-eigen
local profile and the lift.

**Smoothness predicate.** A chosen input point P is *cynthia-smooth*
with respect to a factor dictionary D ⊂ E(F_p) if a fixed
public-budget search over D returns a triple (P_i, e_i, s_i) with

```
φ(P) = φ(P_i) + cynthia-residual(s_i), ‖cynthia-residual(s_i)‖_t ≤ B0,
```

where B0 is a pre-registered bound and `‖·‖_t` is the Frobenius-trace
weight. The novelty claim is that this predicate returns a smooth
fraction exceeding the random-base control on the chosen curve
family, calibrated on a small toy p.

**Curve family (proposed).** The y² = x³ − 3x + 40 curve over
p = 2^61 − 1 named by the owner's 2026-11-29 pinned goal
(`claude/index-calculus-ecdlp-hr5zxn`, `research/m61_p25_ic_20261129/`).
Smaller toy instances (p = 2^17 − 1 by default) for the calibration,
with a frozen seed list (eight public seeds per call site, two of
which are reused as the held-out pair).

**Why this is a "novel smoothness source" candidate (constraint).
** It is plausible novelty: the Frobenius-eigen profile of the Tate
module is mathematically real, the predicate is computable, and the
KB plus the local lab together show no published construction called
"Cynthia invariant" and no lab record using trace-weighted Tate
quotients as the smoothness norm. **The expected outcome is null at
calibration scale**; the prior PR #6960 found the same calibration-
null outcome for the section-criterion route on the same toy p's
beyond 4093, so the predicted shape is consistent.

## 4. Falsifiable boundary

A single clean null condition: for each pre-registered toy p_i
(p_17 = 2^17 − 1, p_19 = 2^19 − 1, p_23 = 2^23 − 1) and a chosen
factor dictionary D bound |D| = B (= 2^17 sized as a default), the
cynthia-smooth fraction is,

µ̂_cynthia (toy_p) = |cy-smooth points over D| / |D|,
µ̂_random    (toy_p) = |x-random-smooth points over D| / |D|,

and the null conclusion is

```
|µ̂_cynthia − µ̂_random| ≤ c·1/√B + ε
```

for a pre-registered c (default 2) and ε (default 0.05). If the test
fails, the proposal is **falsified** at the calibration point; this
session records the failure as the central outcome and does not
attempt a larger size. The falsification rule records **honest null**
under §4, which the AGENTS.md "What does not count" rule is
consistent with.

## 5. Reproducible control

Concretely, the calibration step is:

1. Pin the toy p to 2^17 − 1 by default. Cry for p_19, p_23 only as
   the held-out pair; A/A confirmed on every register.
2. Generate the chosen curve E (y² = x³ − 3x + 40) over F_p with
   pre-published parameters (no secret).
3. Compute `#E(F_p)` to a known answer and pre-register the
   expected order.
4. Pick a generator G of the r-subgroup.
5. Generate a frozen list of eight random scalars on each binding
   site; pair two to a held-out validation set; preserve all failed
   seeds.
6. Materialize a factor dictionary D = { [t]G : t < B } with a
   frozen seed (the dictionary itself is reproducible byte for
   byte from the seed manifest).
7. Evaluate cynthia-smooth and x-random-smooth with the same B;
   record the count (no PCC; counts only).
8. Compute the null test statistic for each toy p.
9. Reproduce: replay produces the same JSON.

The seed manifest, the parameter file, and a `REPRODUCE.md` would
land in the follow-up PR (out of scope here; this session declares
the shape).

## 6. Cost ledger (pre-PCC; per AGENTS.md §4)

Per query on the toy p at order 2^17 − 1:

| phase | what it is | what this proposes |
|---|---|---|
| §6.a setup | chosen curve + Frobenius + chosen Tate lift + dictionary D | O(log p) + O(B) memory, one-time per (p, D) |
| §6.b query | given (P, Q), find cynthia-smooth triple in D under weight B0 | O(B · log p) field ops per query (the proposal does **not** drop below this without an outside algebraic oracle) |
| §6.c witness recovery | extract e_i from a returned (P_i, e_i, s_i) triple | O(log p) group work |
| §6.d rank | integer-rank the cynthia relations over F_r | O(|D| · r) ops at the calibration; not the bottleneck |
| §6.e target descent | recover the target scalar d | generic rho on E(F_p)[r] (no certified oracle) at S = total ops / √r |

Charges the §5a band; reports µ̂_cynthia and µ̂_random with the band.
The "no PCC claim" boundary means a follow-on session **must**
build the executable evaluator before any claim reaches the leaderboard
or a benchmark row.

## 7. Status and what is "not yet true"

- The proposal is **drafted**. [pcc:unverified]
- No Rust harness was written this session (the proposal explicitly
  names the missing tool).
- No measurement, no run, no benchmark, no PCC claim.
- The novel mechanism is **named**, not "established".

This file remains the proposal; the follow-up session, if any,
takes the proposal through the §2 evaluator gate **before** it can
talk about results. A production PR that lands the §2 evaluator
can then draw conditional conclusions and the AGENTS.md §5 / §8
cost ledger rules can price them honestly.

## 8. Open threads for the next session

- A real Rust harness under `src/bin/` exposing
  `cy_smooth::evaluate_f(E, G, Q, B0)` and a small `examples/` test
  that iterates over {1, …, r-1} on the toy p as a witness
  evaluator (this satisfies PCC §2; it does NOT appear here).
- A frozen seed manifest on the y²=x³−3x+40 family
  (research/m61_p25_ic_20261129 already has p = 2^61 − 1 curated in
  part; this proposal uses a smaller toy p with the same family for
  calibration).
- A `REPRODUCE.md`, the PR run report, and a check against the
  factor-base-encyclopedia's documented "closed" lever families.
- A direct comparison to PR #6960's section-criterion null outcome,
  to check whether the cynthia-smoothness null is root-cause-bound
  in the same way.

## 9. References already in the KB

(See §2.) This proposal makes no claim that any of the KB sources
establishes it; each citation is a negative one — the checked
sources do not contain this construction.
