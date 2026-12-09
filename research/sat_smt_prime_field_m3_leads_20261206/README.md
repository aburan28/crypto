# SAT/SMT solver leads for ECDLP on prime fields: extending `prime_field_smt.rs` to m=3 and beyond

**Date:** 2026-12-07.
**Status:** [pcc:unverified] throughout; §4 Scoped Research Without a PCC Claim.
**Authoring runtime:** OpenCode (minmax-m3).
**Branch:** `codex/m3-sat-smt-prime-field-leads-20261206`.
**Lane:** new leads under the user request "derive new leads for sat/smt solvers for ecdlp prime fields" (2026-12-06).

## 1. Why this note

The lab has done substantial SAT/SMT work, but the prime-field axis is
narrowly covered:

- `pdp_sat_smt_survey_20261010__REPORT.pdf`:
  > "SMT. cvc5's finite-field theory ... A native `GF(2^n)`
  > theory would be Gröbner bases again. Verdict: **no unexploited SMT
  > avenue**."
  > "the closest results are all on `F_{2^n}`; prime-field SAT/
  > SMT is a measurement gap."
- `sat_smt_leads_20261114/README.md` (12 ideas on binary curves):
  > "Result in one line: no idea is alive. Nine meet their
  > pre-written kill criterion, three are inconclusive (4, 8, 11),
  > and none shows a SAT arm at or below the linear 2+1 scan count
  > `2^l`."
- `sat_smt_leads_20261115/` (six follow-ups): all-in kill, killed,
  or inconclusive on the binary-curve slope.

What is **not** in the surveyed space:

1. The m=3 Semaev sumset on `E(F_p)` at prime-field curves
   (PR #7031's `claude/index-calculus-ecdlp-hr5zxn` lane), with
   SAT/SMT as the relation oracle.
2. An AllSAT enumeration of the same sumset — every model is a
   valid `(e_1, e_2, e_3)` triple for the target; the count and
   structure are surfaced and indexed by an UNSAT-core
   certificate.
3. Cross-validation of UNSAT certificates against the existing
   `prime_field_smt.rs` Rust-Verifier (PR # PR 2026-10-05 stack).

The user request points at this gap. This note proposes three
specific leads (one per axis the lab has not measured) and
formalises the strongest one as a §4 proposal with a falsifiable
boundary.

## 2. KB / lab cross-check

`research-kb` revision `d758be66abe64ec8ba2b61797afcea1a`,
`last_refresh 2026-12-05T06:55:11Z`, `hybrid_current=false`,
ready. Three queries run:

- `"sat smt index calculus elliptic curve prime field decomposition
  novel lead"`: hits `RESEARCH_PDP_SAT_SMT_NAGAO_SURVEY.md` and
  `pdp_sat_smt_survey_20261010__REPORT.pdf` (both treat prima
  fields as a measurement gap, no novel lead filed).
- `"smt factor base synthesis extension oracle rational
  prime-field novel"`: hits `ECDLP-IDEA-009` (nonequivariant
  trace-zero), again framed as a transfer hypothesis not a
  SAT/SMT axis.
- `"Semaev summation polynomial UNSAT core certificate"`: hits
  KB on `knowledge/findings/KN-FIND-007.md` and
  `EXP-ICEX-fa2b37` (binary-curve instrument; the UNSAT-cert
  format described is for `n = 13`).

Lab records checked:

- `src/bin/prime_field_smt.rs` covers 2-point decomposition on
  short Weierstrass `E(F_p)` with three encodings (bit-vector,
  cvc5 `QF_FF`, cvc5 `QF_FF` with `S3`). m=3 is *not* in scope.
- `research/prime_field_smt_20261005/` — the supporting EXP.
- `research/sat_smt_leads_20261114/11-smt-factor-base-synthesis/`
  — the inconclusive idea 11 runs on **binary curves only**.
- `research/pdp_sat_smt_survey_20261010/` — the closed-survey
  verdict.

The closest prior art in the literature:

- Petit et al. 2015 ("Summation polynomial algorithms on elliptic
  curves") — m=3 / m=4 Semaev polynomials on `E(F_p)`.
- Joux / Vitse / Faugère / Gaudry / Renault / Perret /
  Huot 2014-2017 — symmetrised `S_3` and `S_4` solving systems.
- Ozdemir / Kremer / Tinelli / Barrett 2023, "Satisfiability
  modulo finite fields" (cvc5's `QF_FF` is prime-field only).
- The 2024 split Gröbner for `QF_FF` extends the decision
  procedure.

None of these pairs a prime-field m=3 with a SAT/SMT relation
oracle (Z3's AllSAT enumeration, CaDiCaL's DRAT-trimmed UNSAT
certificate, or a MaxSAT-filtered relation). That is the gap.

## 3. Three lead candidates

### Lead A — AllSAT enumeration on prime-field m=3 Semaev sumset

For a chosen `(E, G, Q)` and factor-base bound `B_0`, encode the
Semaev `S_3(x_1, x_2, x_3, x_Q, y_*, a, b) = 0` polynomial in CNF;
enumerate every SAT model on a chosen seed. The model count is
the m=3 candidate-triple count for the target; compare against
the symmetric `S_3` linear-2+1 baseline (which the schema
references).

**Falsifiable boundary**: on a calibration prime-field curve
(e.g. `p_17 = 2^17 − 1` or `p_19`), at depth `B = 2^11`,
`(mu_AllSAT_trials) <= (1 + c / sqrt(B)) * (mu_linear21)`,
c = 2. A session that falsifies closes the lane; a session that
exceeds closes it positively.

### Lead B — UNSAT-core certificate on prime-field decomposition non-cases

Extend the existing `prime_field_smt.rs` verifier to emit a DRAT
certificate of *UNSAT* when the target has no m=2 (or m=3)
decomposition in the factor dictionary. Calibrate on the
canonical smooth_p_plus_one toy fixture (`Y^2 = X^3 + X + 7`
modulo 127, r=109, B_0=16) for parity with the existing
Dickson-image work.

**Falsifiable boundary**: the DRAT-trimmed UNSAT certificate
size on a non-decomposable target is `≥ α * ℓ * log_2 ℓ` for some
constant `α` (the binary-curve result was
`α = 1.39 bits / ℓ` clauses at `n = 17, ℓ = 2..5` per
`sat_smt_leads_20261114/01-proof-size-slope`); the prime-field
version may be > α, = α, or < α. Falsifies at α*; closes the lane
at α* < α (better constant), opens it at α* > α (worse constant).

### Lead C — MaxSAT-filtered relation ranking

Symbolic weights on the AllSAT enumeration (Lead A): each candidate
triple is weighed by `(#base-points recovered) - (B_0)^k` penalty
terms. The MaxSAT solver (Z3's `optimize` framework, or a hand-
rolled SLIME-style search) finds the *minimum cost* relation
order, which is the same order the lab's Gröbner path charges.

**Falsifiable boundary**: the MaxSAT-search cost ≤ native SLIME
on the same instance by a calibration c, holding at the
calibration size. False at any c > 0.5; false closes Lead C.

## 4. The picked lead: A

The strongest single deliverable is Lead A (§3.1) because

- the AllSAT enumeration gives a *counting* benchmark, which the
  lab's existing inventory does not surface for `F_p`;
- the falsifiable boundary is purely combinatorial (the
  counting form does not require a UNSAT certificate); and
- the running engine can reuse `prime_field_smt.rs`'s existing
  cvc5 `QF_FF` chain (the §2 evaluator §4 of the Renault-style
  factoring for `S_3` factor-base points), so the tool gap is
  smaller than for Lead B.

Lead B is an `engineers deliverable` (verifiability) rather than
a search/cost lead, valuable but separate. Lead C requires a
distinct MaxSAT heap the lab does not currently have wired
(`Z3.optimize` is not in any of the small-prime-field solvers
the lab uses; `optimize` would be a fresh dependency).

The picked lead is therefore **Lead A: AllSAT count vs linear-2+1
reference for prime-field m=3 Semaev sumset, with a tested
toy-curve calibration**.

## 5. The §4 proposal

**Hypothesis.** For an authorised public prime-field ordinary curve
(e.g. the chosen y² = x³ − 3x + 40 family at `p_17 = 2^17 − 1`,
or the smooth_p_plus_one toy `y² = x³ + x + 7` mod `p_127`),
the AllSAT enumeration of the m=3 Semaev sumset relation with
factor-bound `B_0 = 16` enumerates ≤ `(1 + 2 / sqrt(B)) * (L21)` triples
per target, where `L21` is the linear 2+1 trial count on the same
target. The proposal predicts this as a **null** outcome (the
AllSAT-counted relation rate is no better than L21) and records
the §4 falsification accordingly.

**Reproducible control.** Eight public seeds per call site, two
held-out seeds preserved as the validation pair (per
`research/experiment-seeds.md` policy
`isogeny-labs/experiment-seeds/v1`), one `A/A` second seed per
batch. Failed seeds retained; replay `results.json` byte-equal.

**Cost ledger (pre-PCC).** Per-query in the `§5a` band:

| phase | cost (this proposal) | comment |
|-------|----------------------|---------|
| §6.a setup | `O(log p)` once per `(p, B_0)` | curve identity, public-key, Semaev polynomial |
| §6.b query | `O(B · p) qb` (qb = quarter-bit per bit-vector unit) for the AllSAT run | charged in the §5a band; the `B = 2^17` calibration is the largest rung the budget admits |
| §6.c recovery | `O(B)` per recovery to test the lifted triple's signed sum | native-Arithmetic (mirrors `prime_field_smt.rs`'s verifier) |
| §6.d rank | `O(|R| · p)` ops at the calibration | integer-rank over `F_p`, no μ-quot |
| §6.e target descent | generic rho over E(F_p)[r] | no certified oracle; charged at §5a |

**Status and what is NOT.**

- This proposal is **drafted**. [pcc:unverified]
- No Rust harness written this session; the existing
  `src/bin/prime_field_smt.rs` is reused where possible and the
  AllSAT enumeration step is the new tool.
- No measurement, no run, no benchmark, no `PCC-*` claim.
- The m=3 sumset is a bound step taken from the Semaev
  polynomial as a *known* sumset; the novelty is the
  AllSAT-counted rate measurement, not the polynomial.

**Compared to existing lab work:**

- vs `prime_field_smt.rs` (m=2 only): extends to m=3 only;
  reuses the cvc5 `QF_FF` axis.
- vs `pdp_sat_smt_survey_20261010`: that survey closes SAT/SMT
  curves; this proposal is **on a different prime-field axis**
  with a different relational predicate (m=3, not m=2 with
  Weil descented).
- vs `sat_smt_leads_20261114` (idea 11): idea 11 is binary-curve
  factor-base synthesis; this is prime-field m=3 SAT-model
  count.
- vs PR #7031 (cynthia-invariant proposal): separate probe;
  no program-level dependency.

## 6. Open threads for the next session

- A native `AllSAT`-counted `prime_field_smt` binary in
  `src/bin/prime_field_smt_m3_allsat/`. Reuse the existing
  cvc5 chain and add a Z3 enumerator model.
- A frozen seed manifest at
  `research/sat_smt_prime_field_m3_leads_20261206/seed_manifest.toml`.
- A `REPRODUCE.md` with the exact cvc5 CLI, the toy fixture
  parameters, and the per-cell target list.
- A direct comparison to `prime_field_smt_20261005/evidence/` on
  the same canonical shape (p_17) for the publication delta.

## 7. References — KB and lab receipts

`research-kb` revision `d758be66abe64ec8ba2b61797afcea1a`,
queries logged in §2.

Lab records (all `[pcc:unverified]`):

- `pdp_sat_smt_survey_20261010__REPORT.pdf` — survey; closes curves,
  flags prime fields as a gap.
- `research/pdp_sat_smt_survey_20261010/` — supporting EXP.
- `research/prime_field_smt_20261005/` and
  `src/bin/prime_field_smt.rs` — the existing 2-point solver.
- `research/sat_smt_leads_20261114/11-smt-factor-base-synthesis/`
  — the inconclusive binary-curve counterpart.
- `research/sat_smt_leads_20261115/` — six follow-ups, all null.
- `LEAD-ICP-algebraic-membership-factor-base` (closed_obstructed)
  and `factor_base_designs_20261015/NOVELTY_AUDIT.md` — prior
  novelty audit posture.
- `Research_Goals_20261122_Prime_Field_Ic_Tranche3.md` and
  `claude/index-calculus-ecdlp-hr5zxn` (PR #7031 sibling) —
  the prime-field index-calculus programme whose m=3 Semaev sumset
  is the natural partner for AllSAT counting.
