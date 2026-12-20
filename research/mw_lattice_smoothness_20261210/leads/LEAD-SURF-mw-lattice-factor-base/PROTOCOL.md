# LEAD-SURF-mw-lattice-factor-base

## Lead record

- **Family**: lift/transfer + representation-changing factor base (elliptic
  surface, Mordell–Weil section lattice).
- **Disposition**: `designed, not run`; high risk; novelty-unverified;
  `[pcc:unverified]`.
- **Title**: Bounded-height Mordell–Weil-lattice sections as an ECDLP factor
  base, priced against matched Semaev, with a second-fibration arm.
- **Expected prior** (stated before any run): Lemma-B collapse — no gain. A
  measured `C/R ≤ 0.90` would be the surprise; the run's job is to confirm the
  collapse or surface a genuine constant, and to settle the Lemma-C collision
  residue.

## Mechanism

See `../../MATHEMATICS.md`. Factor base `F = { τ(σ) : σ ∈ Λ, ĥ(σ) ≤ H }` from
the sections of an elliptic surface with a reduced Mordell–Weil lattice `Λ`;
the section `s(Q)` is the bounded-coefficient (CVP/BDD) decomposition of a
target `Q` over `τ(σ_i)` after cofactor projection. Arm A2 repeats on a second
elliptic fibration of the same surface. The tangent cone at `O` of section
differences (Lemma C) is the structural diagnostic for collisions = relations.

## Surface and curve panel (frozen)

- **S0 — rational elliptic surface, MW lattice `E8`** (`ρ = 8`): the surface used
  by `research/smoothness_fp_20261205/NOTE.md` (26,641 section classes to height
  8, `E8` theta series `1 + 240 Σ σ_3(k)`). Primes `p ∈ {1021, 2039, 4093,
  8191}`.
- **S1 — elliptic K3 with two fibrations** (arm A2): an elliptic K3 whose second
  fibration exists per arXiv:2404.06844, with both section lattices recorded.
- **S2 — control: elliptic K3 lacking a second fibration** (from the same
  classification) to contrast A2.
- All curves public/toy/synthetic; the specialization `t0` and reduction prime
  recorded per surface; good-reduction and rank checks logged.

## Seed and stream manifest (experiment-seeds/v1)

- One frozen `seeds.json`: a named PRNG, a per-`(surface, prime, arm)` stream
  key, and `≥ 5` independent replicate seeds for the relation-collection and
  target-sampling streams. Numeric seeds alone are insufficient — materialize
  the replayable target stream and the factor-base selection stream and record
  their SHA-256.
- Matched public inputs: the **same** targets, factor-base support and ordered
  relation stream feed the MW-lattice arm and the Semaev arm. Field modulus `p`
  kept distinct from subgroup/scalar modulus `r`.
- Retain all trials, refusals, timeouts and exclusions with reasons; no reroll
  after seeing outcomes; fresh held-out seeds for any post-tuning validation.

## Arms

| arm | description |
|---|---|
| A1 | MW-lattice factor base + bounded-coefficient (CVP/BDD) decomposition |
| A2 | same, on the **second** fibration of S1 |
| B  | matched **Semaev** summation system on the identical base/targets (reference) |
| A/A | Semaev vs Semaev, same inputs, different scheduling seed (noise floor) |
| C+ | planted control: a target placed exactly on a known short lattice combination (A1/A2 must recover it) |
| C0 | random null: a uniform target with no short combination (must refuse, not false-accept) |

Interleaved / counterbalanced A/B order, `≥ 5` rounds, matched threads, time and
memory limits, compiler flags; one-thread and many-thread checks for any
parallel stage.

## Observables (measured, not asserted)

- Factor-base size `B`; section-height histogram; `τ` support (closed-point /
  coordinate degree) vs height, to see where low-support breaks (cf.
  `gj_section_smoothness` degree-by-level).
- Per arm: monomial support, Macaulay rank and solving degree of the
  decomposition system; decomposition cost `c_D`, success probability `ρ`,
  independent-relation yield; sparse linear-algebra weight.
- **Fully-charged cost `C`**: factor-base/lattice construction (reduction,
  short-vector enumeration), per-target decomposition including misses, witness
  recovery by curve arithmetic, verification. `R` = matched Semaev reference.
  Report cold one-target and reusable setup separately.
- Collision multiset vs the tangent-cone prediction (Lemma C); the NOTE's
  coverage-vs-random-base test on the reduced basis at `p = 4093, 8191`,
  classified as collision-block statistic vs decomposition-cost signal.
- Matched-rho gap at each size (the distance remaining; §5a band when priced).

## Decision conditions

- **Positive**: C+ recovered; `s` recovers exact decomposition witnesses checked
  by curve arithmetic; fully-charged `C/R ≤ 0.90` on both the development and a
  held-out size, for A1 or A2, surviving A/A. (Then, and only then, the
  validation gate, a benchmark record, a replay certificate and a matched-rho
  band precede any leaderboard row.)
- **Negative for this protocol**: the MW-lattice (or second-fibration)
  decomposition is no smaller than Semaev beyond the A/A floor, or Lemma C forces
  A2 to carry the same decomposition information as A1 — i.e. Lemma-B collapse
  confirmed.
- **Obstructed**: lattice reduction / short-vector enumeration, or a rank jump on
  reduction, dominates the budget so no fair comparison is reached at the panel
  sizes.
- **Inconclusive**: C+ not recovered, or the two systems cannot be put on
  identical inputs.

## Tooling (for the run; no code added in this PR)

- Reduced-lattice, automorphism and short-vector work in the Brandhorst–Kirschmer
  hyperbolic-lattice style (OSCAR/Sage) or a native Rust port; theta series for
  the section census.
- Rank oracle (the L13 blocker) via a light 2-descent or a small-coefficient
  (Mestre/Nagao) lift family, **not** PARI `ellrank` with a default stack.
- Rust-first: the decomposition and the matched comparison are implemented in
  `suite/src/cryptanalysis/` and driven by `ca-icx`, with unit tests and the
  clippy gate, before any measured row (AGENTS.md "Rust first").
- Resume checkpoint (`scripts/checkpoint.sh init`) and a `bench.record/v1`
  record are required before the first actual run launcher; they are **not**
  part of this preregistration.

## Boundary

A reduced Mordell–Weil lattice, a section, or a collision formula is enabling
mathematics, not a cheap section. By Lemma B the expected result is no gain;
by Lemma A no homomorphic surface coordinate on a non-anomalous curve can
expose a scalar. This lead claims none of smoothness, a speedup or an exponent;
it is a frozen measurement to retire the last non-closed crack of "smoothness
via elliptic surfaces" or to find the constant hiding in it. `[pcc:unverified]`
