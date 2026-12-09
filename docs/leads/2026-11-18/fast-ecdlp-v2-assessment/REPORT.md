# Kaarelson v2 "A Fast Algorithm for ECDLP": full-paper assessment

2026-11-18 UTC · Main base `9ec88b7637` · [Assessment PR #4672](https://github.com/isogeny-labs/crypto/pull/4672) · extends the [2026-11-17 subexponential-ecdlp-goal lead](../../2026-11-17/subexponential-ecdlp-goal/REPORT.md) (PR #4627)

2026-12-09 update · Finite-size comparison with the two S59 fixtures and review of the assumptions in Table 5.

**Scope.** This is a literature assessment of one external preprint. Every
claim about the method is attributed to the paper. The December update checks the printed inequalities, Table 5 and S59 arithmetic. No solver was timed. `[pcc:unverified]`

**Source.** Kaarel Kaarelson, *"A Fast Algorithm for Elliptic-Curve Discrete
Logarithms"*, version 2, 2026-11-01. Repository
`github.com/kaarelkaarelson/fast-ecdlp`. The paper states it was produced by the
author directing Claude agents (coordinating model Claude Opus 5.5; sub-agents
Opus, Sonnet, Haiku), with the main results obtained 2026-10-30/31, and that its
reviewers were AI agents in the same environment rather than human referees
(its §"Limits of this process").

![Verification map: what the paper states as Lean, as paper proof, and as engine-conditional](verification-map.svg)

## What the paper claims, and at what standing

The paper states four results. The honest reading turns on which of them touch
the unrefereed October-2026 counting engine, and on the enormous constants.

- **Theorem 1 (main).** For every fixed `m ≥ 2`, a Las Vegas algorithm that
  claims to solve the ECDLP on *every* curve over `F_p`, of any group order and
  structure, in expected time `p^{2/m+o(1)}`; with a lower exponent than
  Pollard's rho for `m ≥ 5` (the paper's claim). The paper states its decomposition oracle is a Lean
  theorem (Theorem 2(ii)) and that Theorem 1 does **not** assume the Anthropic
  engine statements (E): the engine enters only through a Lean-formalized engine
  (Rudich–Rousseau [24]) that the paper's development imports. The coverage
  bound, point counting and factoring, the sparse linear algebra, and
  Lemmas 3.8/3.9 are stated as **paper proofs** checked by the authors'
  AI adversarial review and numerics, not by machine.
- **Theorem 2 (fast decomposition).** The search over `x`-strings with sign
  bits (Theorem 2(ii), Lean module `L104_Final.subexponentialRate_all`) and its
  counting form (Theorem 2(i), `L132_Final.countingRate_all`) are stated as Lean
  theorems with **no hypotheses, engine included**, with the axiom check
  reporting only `propext, Classical.choice, Quot.sound`. The paper discloses one
  deliberate `sorry` in `ECDLP.subexponentialRate` (module `L35_Challenge`),
  stating it is never used as a lemma and its type is checked separately. This is
  the part the paper offers as machine-checked.
- **Theorem 3 (coverage — unconditional).** On a uniformly random isomorphic
  model `E_u` of any curve, a fraction at least `c_m(κ)` of points have a generic
  decomposition into points with `x`-coordinate in `[1, X]`, `X = ⌊p^{1/m}⌋`. The
  paper states this **uses no engine and no heuristic**: it is a Kummer-theory
  second-moment argument (Lemmas N′, F, 5.4, 5.5, Proposition 5.6), replacing the
  standard `1/m!` decomposition assumption. Its probabilistic skeleton is stated
  as a Lean proof with the analytic lemmas as **named hypotheses**
  (`DilationNondeg`, `FactorBaseVar`, `SemaevNondeg`). This is the result that is
  worth reading regardless of the engine's fate.
- **Theorem 7 (growing `m`, conditional).** Letting `m` grow as
  `(log_2 L)^{α′/2}` gives expected time `p^{o(1)}`, **conditional on (E)** (the
  Anthropic engine's published statements) **and (N)** (Proposition N). The paper
  states this is the only discrete-log result that uses the engine, that it has
  had one adversarial review, and that it "says nothing at any size anyone could
  compute: `m* ≥ 2` already requires `log_2 L ≥ 6.25·10^4`."

**What is genuinely new, in the paper's own terms.** Two ideas carry the work.
(i) Averaging over isomorphic models `E_u : y² = x³ + u⁴Ax + u⁶B` replaces the
`1/m!` decomposition heuristic by a second-moment bound (Theorem 3); the
interval factor base `{x < p^{1/m}}` becomes a dilated box whose `m`-fold
additive energy is controlled by a Kummer/Weil argument. (ii) The counting
engine makes the decomposition *search* cost `p^{o(1)}` because a decomposition
is witnessed by `O(m)` field elements, so the shared-information budget is
`U = O(mL)` rather than `Θ(L²)`. The paper argues (its §9) that this refutes a
prior conjecture that any succinct factor base of size `√p` needs `p^{1/2−o(1)}`
per decomposition: Theorem 2(ii) at `m = 2`, a Lean theorem, is offered as the
counterexample. In the program's language, this is the claim that interval
factor bases over `F_p` are not inherently useless.

## What Table 5 measures

The table compares the leading cost exponent of the paper's model with a square-root field-size reference at **m = 5**. Its axis is log₂ L, where L = ⌈log₂ p⌉. A 256-bit prime has log₂ L = 8. The fixed-m asymptotic time expression in Theorem 1 has leading exponent 1/3 at **m = 6**. Table 5 reports no measurement of that exponent. [Paper, pp. 22 and 50–51](https://github.com/kaarelkaarelson/fast-ecdlp/blob/d1deb5abe008e981206ed58cbd83012b6afc3740/v2/paper.pdf#page=50) · [Scope of the formal checks](https://github.com/kaarelkaarelson/fast-ecdlp/blob/d1deb5abe008e981206ed58cbd83012b6afc3740/v2/README.md#L24)

![Table 5 thresholds and their input assumptions, with a 256-bit field reference](crossover-thresholds.svg)

| Network / schedule (paper Table 5) | threshold `log_2 L ≥` | status the paper gives |
| --- | --- | --- |
| V8x, block clustering, accelerated base case, free schedule | `4.372·10^7` | adds assumption (R1); schedule arithmetic in Lean, base-case lemma on paper |
| V8x, block clustering, Anthropic schedule | `6.292·10^7` | without (R1); schedule arithmetic in Lean, base-case lemma on paper |
| V8x, block clustering of Lemma 8(ii) | `1.693·10^8` | under (R1); clustering paper + 221-network check |
| same, without (R1) | `2.52·10^8` | schedule reproduced by a red-team agent |
| V8x, `c1(5) ≤ 91.8` | `2.014·10^9` | value numeric only; sizes extrapolated beyond `L = 2^400` |
| X network | `4.027·10^9` | value paper + 292-instance check |
| Compact network (§3.1) | `5.154·10^11` | value and sizes paper + checked |
| Edge network | `6.756·10^16` | value and size bounds are Lean theorems |

The accelerated paper-schedule row (6.292·10⁷) inherits the numerical V8x checks and other qualifications of the 2.52·10⁸ row. The free-schedule row (4.372·10⁷) adds assumption (R1). In both rows Lean checks schedule arithmetic. For the edge-network row the paper identifies the network value and size bounds as Lean theorems.

There is also a direction-of-inequality issue. Equation (3) on p. 22 gives an **upper bound** on the logarithm of engine work. On p. 50 the paper cites (3) for a **lower bound** when discussing a necessary condition to beat the square-root benchmark. The upper bound alone cannot justify that inference. Table 5 records thresholds for the specified model and inputs. The table supplies neither an observed crossover nor a lower bound on the actual work at smaller fields. [Paper, pp. 22 and 50–51](https://github.com/kaarelkaarelson/fast-ecdlp/blob/d1deb5abe008e981206ed58cbd83012b6afc3740/v2/paper.pdf#page=50) · [Scope of the formal checks](https://github.com/kaarelkaarelson/fast-ecdlp/blob/d1deb5abe008e981206ed58cbd83012b6afc3740/v2/README.md#L24)

### The two S59 fixtures

Both fixtures use p = 288230445959117953, so L = 59 and the exact table coordinate log₂ 59 is approximately **5.882643**. Using log₂(log₂ p) gives the approximation 5.857981. The largest prime subgroup orders r differ. This changes even the ordering of the nominal scales. [S59 fixture orders](../../../../research/generalized_jacobian_degree_two_census_20261208/RESULTS.md)

| S59 fixture | Prime subgroup order r | p^(1/3) | r^(1/3) | √r | p^(1/3) / √r |
|---|---:|---:|---:|---:|---:|
| Rosetta | 263904811 | 660,562 | 641 | 16,245 | 40.6621 |
| Archived F4 | 313634869916971 | 660,562 | 67,942 | 17,709,739 | 0.03730 |

The powers are rounded scale values with unit coefficient. The exact ordering is reproducible without rounding by comparing p² with r³. Rosetta has p² > r³, while archived F4 has p² < r³. A field-size cube-root claim and a subgroup-size cube-root claim have different numerical targets on both curves. Neither column assigns operation costs, constants or timings to a solver. [pcc:unverified]

Against the lab's success criterion (iterative, measured progress over the
index-calculus baseline, reported as gap to matched rho), this paper is **not a
success-criterion row**: it is an asymptotic existence result with galactic
constants and no measured arm against the lab's baseline. The paper's own
measured comparison (§10) reports that a full index calculus at `m = 3` loses to
rho with the negation map at every size from 10 to 40 bits — consistent with the
program's repeated negative results at instantiable sizes.

## Provenance and the review it has had

The foundations are unrefereed and the checking was overwhelmingly done by AI,
which the paper states plainly and treats as its main risk.

- **The engine is unrefereed.** (E) consists of statements from the Anthropic
  preprint [22], formalized in Lean by its authors; the paper quotes them and did
  not rebuild that development. The Lean pipeline for Theorems 1 and 4–6 uses the
  Rudich–Rousseau Lean engine [24] instead — also an unrefereed preprint. The
  paper notes that if (E) fails, Theorem 7 and the deterministic `y`-digit
  extension lose their proofs, but Theorems 1 and 3–6 do not depend on (E).
- **The reviewers were AI agents.** The paper's own "Limits of this process"
  states the reviewers are AI agents in the same environment, not human referees,
  that the engine papers are recent and unrefereed (Anthropic's produced with an
  internal Claude model), and that agents can share blind spots.
- **Review did catch real errors.** The paper lists errors found and fixed by
  review before this version: a `2^m`-vs-`4^m` sign-choice constant exposed by the
  Lean formalization; a vacuous average-over-curves density statement; an
  unsatisfiable hypothesis in an intermediate Lean theorem; and a wrong Lemma N′
  statement missing `X < p/3`. That the process surfaced these is the strongest
  reassurance in the document.
- **Reproducibility is partial.** The paper states `scripts/` recompute the
  numerical checks but that the Poisson fit, the plain-box `u = 1` comparison, the
  appendix networks, and the Theorem 7 / block-clustering / `c1` computations
  cannot be checked from the repository.

## What the program can take from this

The engine-free kernel is adoptable and testable with the lab's existing
prime-field machinery; the engine-dependent claims are an audit target, not an
input to rely on.

1. **Coverage theorem (Theorem 3) — independent re-derivation and measurement.**
   The averaging-over-models second moment is engine-free and lands squarely on
   the lab goal. The paper reports mean coverage `0.39–0.42` at
   `p ∈ {1009, 4099, 10007}`, `m = 2`, and `E_2/X² ≈ 4`. The lab's native
   coverage harness (`research/prime_field_followup_20261117/coverage`, the
   `synthetic-coverage-rank` leads) can reproduce these exact small-prime numbers
   and check the Lemma N′ / Proposition 5.6 bound without touching the engine.
2. **The plain box `u = 1` (paper's open problem 1).** Whether `{x ≤ p^{1/m}}` on
   the *given* model, with no dilation, already has coverage bounded below is left
   open; the paper reports that on its data `u = 1` matches the average over `u`.
   The lab's interval-factor-base work
   (`research/curve25519_leads_wave3_20261103/t11_ecbench_interval_base`,
   `src/cryptanalysis/semaev_projection.rs`) is the natural place to measure
   `u = 1` coverage at the lab's own primes.
3. **Independent audit of the Lean engine claim.** Theorem 2(ii)
   `subexponentialRate_all`, the disclosed `sorry` in `L35_Challenge`, and the
   Rudich–Rousseau [24] dependency are a `lean-instance-gate` and
   independent-validator target, sibling to the existing item that audits the
   Boolean tensor-contraction theorem D.1 behind the *Bochum* engine (a different
   engine). Rebuilding or re-checking `subexponentialRate_all` against Mathlib is
   the one check that would move the machine-checked part from "stated" to
   independently re-checked here.
4. **Fold the honest conclusion into the lead atlas.** Record that this paper is
   a galactic existence result with no bearing on deployed curves, so later
   sessions do not over-read it, and that its `m = 3` measured negative
   corroborates the program's own instantiable-size negatives.

## Next technical step

Re-derive and measure Theorem 3 coverage at `p ∈ {1009, 4099, 10007}`, `m = 2`,
with the lab's native coverage harness, as an engine-free check of the one claim
the program can actually use; compare the measured mean coverage and
`E_2/X²` against the paper's `0.39–0.42` and `≈ 4`. The material remaining
dependency for the full Theorem 1 claim — the Lean engine `subexponentialRate_all`
and its Rudich–Rousseau import — stays an open audit obligation and is not relied
on here.

## Sources checked

- Primary: the uploaded PDF (Kaarelson v2, 66 pp.), read in full — abstract,
  Theorems 1–3 and 7, §5 (index calculus and coverage), §8 (formal
  verification), §10 (limitations), §11 (conclusion), and the acknowledgments /
  AI-use declaration.
- Lab prior art: [`docs/leads/2026-11-17/subexponential-ecdlp-goal/REPORT.md`](../../2026-11-17/subexponential-ecdlp-goal/REPORT.md)
  (PR #4627); `research/prime_field_followup_20261117/` (coverage, Split4, RR9);
  `research/curve25519_leads_wave3_20261103/t11_ecbench_interval_base`.
- `research-kb` MCP: no executable in this runtime (`scripts/research-kb
  kb_status` → "no executable found"), matching the 2026-11-17 report's note;
  fallback was the local lead atlas and the pinned primary source above.
