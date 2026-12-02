# Finding the next tensor–Boolean breakthrough

**Decision brief — 2026-10-31**

## Recommendation

Finish the canonical IR coverage gate, then run a boundary-tensor rank census. Test SAT immediately afterward as a mechanism triangulation, not as an unstructured solver race.

The strongest actionable hypothesis is that the natural hashed ECDLP network emits lower-dimensional boundary messages than a close rewired null. This is where tensor contraction, SAT propagation, BDD width, and variable elimination meet: each benefits when the information crossing a cut is compressible. Measuring the invariant first makes a later solver or contraction win interpretable. If E1 passes, E1S exports the same natural/null pairs to parsimonious CNF, CNF-XOR, and an exact BDD path, then asks whether complete solver work tracks the measured rank.

![Gated experiment funnel](figures/experiment-funnel.png)

*Figure 1. The critical path has an explicit stop branch at each stage. E1S is a parallel SAT/BDD triangulation after E1, not a prerequisite for the mathematical basis census.*

## The first falsifiable test

At a frozen semantic cut, contract one side of the Boolean network exactly and leave its cut edges open. The resulting integer tensor counts internal completions for each boundary assignment. Reshape that tensor across balanced partitions and compute exact integer matrix ranks.

Natural instances are paired with nulls made by degree-preserving edge swaps inside fixed cut-edge classes. The null preserves every local predicate, degree, edge count, interface, pin, evaluator, cut width, and per-vertex cut degree while disrupting the global arithmetic alignment. An exact solution-count stratum blocks the easiest satisfiable/unsatisfiable confound. A known-rank positive control tests the rank code; a fresh-process A/A control must agree bit for bit.

The experiment advances only on held-out sizes if the natural network has both a material normalized-rank gap and a lower rank-growth slope. If it is full-rank like the null with adequate completion, this route stops.

## What a positive result buys

A positive E1 result chooses the next basis search:

| E1 signature | Next mechanism test | Candidate engine |
|---|---|---|
| Sparse Walsh/Fourier spectrum | Character-basis composition | Fourier message passing |
| Low balanced partition rank | Exact factor certificates | Rank-factored contraction |
| Repeated equal rows/columns | State minimization | BDD/automaton quotient |
| Gap only after arithmetic rewrites | Certified rewrite search | Hybrid algebraic–Boolean elimination |
| No reproducible gap | Stop this route | Return to a different representation hypothesis |

The SAT suspicion receives a sharp falsifier in E1S: natural and rewired instances have the same local predicates and a matched model-count stratum, and each frozen solver sees a parsimonious export from the same IR. A same-sign work reduction in CaDiCaL and CryptoMiniSat, together with a held-out association between rank and log work, nominates those bundles for E4. A solver-only win without the association remains an implementation result, not the tensor mechanism.

Local structure does not count unless it composes. E2 therefore requires a checked composition certificate predicting lower global exact work. E3 then searches rewrites and orders on training instances only; E4 tests the frozen engine on untouched holdouts.

## E0 implementation status

The graph originally recorded predicate behavior only behind `Arc<dyn Predicate>`, so shape-only serialization could silently lose semantics. E0 now supplies `BTNIR001`: construction-order incidence, ordered ports and interface, pins, provenance, tags, and exact semantic bodies share stable bytes and a SHA-256 identity. Predicates through 16 ports use complete truth tables. A representative tiny decomposition exposed a 132-port Fourier relation, so larger built-in relations use strict typed programs that are also their live evaluators before export and after import.

Tiny controls pass round-trip count, every interface-prefix count, least-witness, parser, and five mutation checks. This establishes the core comparison instrument, not the E1 result: optional high-arity selector/custom predicates, final-ladder preflight, and the fresh-process A/A runner remain open. No affected rank or solver data has been taken.

## E1 census implementation status — 2026-11-01

The exact arithmetic core named by the protocol now exists. It contracts an
explicit side of a canonical BTNIR cut under a free-edge cap, emits exact
arbitrary-precision completion counts and a stable tensor digest, and computes
canonical and exhaustive balanced flattening ranks using fraction-free integer
elimination. Known ranks 1, 2 and 4 pass; 1,152 deterministic small matrices
match an independent rational eliminator. See
[`E1_IMPLEMENTATION.md`](E1_IMPLEMENTATION.md) and the dated
[lead reconciliation](SEARCH_20261101.md).

The census now emits independently recomputable nonzero-minor certificates.
[pcc:unverified]
A Lean-checked theorem proves that an order-`k` certificate forces every exact
linear separator factorization to use at least `k` coordinates. A second
theorem makes the asymptotic gap precise: exponential rank on a linear-width
family, plus an explicit message-to-work condition, forces exponential work
for that architecture. The required production family rank lemma is still
open. See [`RIGOROUS_BOUNDS.md`](RIGOROUS_BOUNDS.md).

This is instrument verification, not an E1 row. Stable production semantic
cuts, matched rewired nulls, a fresh-process A/A runner, disjoint preflight and
the final frozen identities remain open. No affected rank data has been taken.

## Fixed-arity recovery update — 2026-11-19

The separate fixed-arity route now has a kernel-checked planted-dense fallback.
Mathlib's verified Bird determinant is lifted to adjugates, and the resulting
executable `ZMod` formula is proved equal to the nonsingular matrix inverse
under a unit-determinant hypothesis. Exact natural arithmetic also shows that
a prospective `rows^6` implementation has fixed numerator six and is therefore
absorbed by the already checked fixed-arity diagonal. This does not yet prove
the full bit runtime, but the scalar-ring bound is now checked: array-backed
eager states compute the same determinant, an instrumented entry count yields
`4(n+1)^4` operations per determinant, and all `n²` cofactors cost at most
`4(n+1)^6`. Counting the extra determinant and final scaling gives the checked
whole-inverse ring bound `4(n+1)^6 + 4(n+1)^4 + n^2`; a conditional bit-work
theorem multiplies it by an explicit polynomial modular-operation cost and
adds one explicit polynomial extended-GCD inversion cost. The latter two
polynomial bounds remain hypotheses because the pinned Mathlib contains no
machine-time proof for `Nat.gcdA`. The generic planted-block binding is checked
too: the executable Bird kernel satisfies
the annihilation and identity-right-block laws used by the upstream uniformity
proof. The remaining tasks are the cross-project specialization,
array/indexing cost and proofs of the two stated modular bit-cost hypotheses.
The rectangular `R * B^-1` work is no longer open: an exact counted dot-product
implementation yields `2sf^2` charged operations and `sf` output negations.
The sampler side now has an exact finite rejection theorem as well: equal
accepted fibres imply uniform outputs and pair events, with expected retry
count `total/accepted`. The concrete signed-x elliptic-curve decoder is now
bound to those hypotheses over Mathlib affine points, including the double-root
half-acceptance rule and an explicit identity seed. Its full output is exactly
uniform with expectation `(2|K|+1)/|E(K)|`. The arithmetic after Hasse is now
checked: for `|K| >= 16`, the standard trace premises `t^2 <= 4|K|` and
`|K|+1 <= |E(K)|+t` imply the sampler's four-trial inequality. Executable
square-root cost is also checked for the common `|K| = 3 mod 4` case:
repeated squaring uses at most twice the binary length of `|K|` field
multiplications, and on elliptic short-form curves (`a1=a3=0`) the resulting
root satisfies the sampler's nonsingular-root interface. A pinned Hasse theorem
is now imported from Meta's Atlas development at commit
`a4557099d45c620a038e90a9c4b4d9ab08294b81`; its Manin proof closes the
four-trial sampler bound for every elliptic finite-field curve with at least 16
field elements. General prime-field square roots remain open outside the
three-mod-four case.
The exact upstream-shaped `Ttop`/`Rint`/`nu`/`q` specialization is
now checked locally; only integration into the external pinned tree remains.
[pcc:unverified] See
[`FIXED_ARITY_DIAGONAL.md`](FIXED_ARITY_DIAGONAL.md).

The production coverage family is now connected to the pinned canonical
decomposition language across the interval boundary. The exact checked loss
from deleting the positive endpoint is at most `2(n+1)f^n`, plus one when the
identity target is excluded. Coverage on the original curve with predicate
`u^2 x in T` is exactly coverage on the dilated curve with predicate `x in T`;
minimal-root inequalities then identify the endpoint-deleted predicate with a
subset of the half-open interval searched by `ECDLP.strings`. Every surviving
target therefore has a nonempty machine language. Output-soundness lemmas show
that the `lexLeast` bitstring computed by upstream `L104` is a genuine member
of that language, while `L104` supplies the fixed-arity subexponential-rate
machine theorem. `MachineLabelBridge` now strictly parses that flattened
bitstring into the direct row labels `2*x+sign` in `Fin (2B)` and proves that
the corresponding short-Weierstrass points sum to the queried target, removing
the prior arbitrary factor-base enumeration from this boundary. A checked threshold lemma
retains half of any real coverage lower bound when the explicit endpoint loss
is at most half that bound. The machine-language target build completed 9,669
jobs; the label-bridge build completed 9,670 jobs, and the corrected
staged-source repository gate reports `PASS 545 thm 0 trusted`. This still
stops short of a full algorithm, but the parser machine-time gap is now closed
without machine composition. `MachineLabelRecode` proves that the upstream
bits are an injective code for an executable structured coordinate/sign
witness, gives the code an executable left inverse, and reuses the upstream
finite machine with a definitionally identical `time` function. The structured
machine retains the exact `2^(L/k)`-for-every-`k` theorem, and every successful
structured output feeds the direct `Fin (2B)` label parser and exact target-sum
row theorem. Its targeted build
completes 9,671 jobs and the staged-source gate reports
`PASS 576 thm 0 trusted`. Independent-row success, restart accounting,
explicit point-reconstruction/recovery bit cost, and the end-to-end expected
bit-time theorem remain to be assembled. `MachineCollectorBridge` now removes
the semantic-oracle substitution from that list: it converts the structured
machine result directly into the history-dependent v2 collector answer, proves
the exact row equation, and proves that endpoint-removed decomposition
coverage lower-bounds machine acceptance for every history. Its oracle rejects
the identity before coordinate encoding, preventing the upstream `(0,0)`
infinity representation from colliding with an affine `(0,0)` point. The
result instantiates the pinned `L116.cap_bound` with the real decoder. The
targeted build completes 9,672 jobs and the staged-source gate reports
`PASS 587 thm 0 trusted`. Complete round/restart composition, explicit
point/recovery bit costs, and the end-to-end expected bit-time theorem remain
open. `MachineRoundBridge` now constructs the exact `RoundSpec` used by the
pinned round-failure and correctness theorems. It proves the prime-field root
base is positive, uses that fact to construct the collector's default label
tuple internally, and identifies the round's acceptance event with the actual
machine decoder. The adaptive cap is summed over every planted shift
`ν < ν₀`, giving a checked bound on nonaccepting pairs in the full
`[0,ν₀) × tags` round space. Its targeted build completes 9,674 jobs and the
staged-source gate reports `PASS 592 thm 0 trusted`. The remaining round work
is to combine this acceptance cap with the planted-block singularity and
local-lattice generation terms into a positive success fraction, then price
retries and every semantic point/recovery operation in bit time.
[pcc:unverified]

`MachineFailureBound` now performs the first of those combinations without an
independence assumption. A generic real lemma divides the checked rejection
count by the positive exponential; a rational bridge preserves the exact
`L114` counting budget; and `machineRoundSpec_total_failure_bound` specializes
`round_failure_le` to the actual machine round. For the precise union of
nonacceptance, planted-block singularity and any local generation failure, it
proves

```text
#failure <= total / exp((2B+s)/4)
          + |I| * 2B * |Omega|
          + (sum i in I, 1/D_i) * nu0 * |Omega|.
```

The targeted build completes 9,675 jobs and the staged-source proof gate
reports `PASS 602 thm 0 trusted`. The next mathematical boundary is strict:
after dividing by `total = nu0*|Omega|`, the displayed normalized sum must be
proved below one to obtain a nonempty successful-round set. Correctness via
`round_output`, restart expectation and explicit semantic/recovery bit costs
remain separate obligations. [pcc:unverified]

`MachinePositiveSuccess` now discharges that strict finite-cardinality step.
It proves the exact normalization

```text
exp(-(2B+s)/4) + |I|*2B/nu0 + sum i in I, 1/D_i < 1
```

implies the three-event failure finset has cardinality strictly below
`nu0*|Omega|`. Mathlib finite-set strictness then yields an explicit
`nu < nu0` and tag function outside failure. Unpacking that witness gives
actual machine acceptance, absence of every selected planted-block
singularity, and `GoodAt` for every selected local lattice—the exact generated
lattice premise consumed by `L114.round_output`. The proof also normalizes
`|Fin draws -> (Fin 4 -> ZMod N)|` against
`|Fin 4 -> ZMod N|^draws` rather than treating them informally as the same
sample space. The targeted build completes 9,676 jobs and the staged-source
proof gate reports `PASS 606 thm 0 trusted`.

The theorem is conditional on the displayed strict parameter inequality; an
explicit asymptotic schedule has not yet been substituted. Howell/CRT and
small-prime result construction, restart expectation, and the bit costs of
semantic point operations and final recovery remain open. [pcc:unverified]

`MachineParameterSchedule` now gives a finite prime-power schedule that makes
that strict inequality automatic. If

```text
s >= 4,
4*|I|*(2B) <= nu0, and
8*|I| <= ell_i^(s-3)  for every i in I,
```

then the exponential term is strictly below `1/2`, the sample term is at most
`1/4`, and the sum of reciprocal generator bounds is at most `1/4`. Taking
`D_i = ell_i^(s-3)/2`, the pinned theorem
`ECDLP.L116.genBound_primePow` discharges every selected `GenBound` premise.
The resulting specialization returns an explicit shift and tag function for
which the actual machine round accepts, every selected planted block is
nonsingular, and every local `GoodAt` premise holds. The targeted build
completes 9,685 jobs and the staged-source gate reports
`PASS 610 thm 0 trusted`.

This is a sufficient finite schedule, not a proof that arbitrary or chosen
asymptotic prime-field curve-order families contain prime powers satisfying
it. The separate `nu0 <= ell_i` condition, factor-base coverage and draw
budget, Howell/CRT and small-prime result construction, retry expectation,
and complete bit complexity remain open. [pcc:unverified]

`MachineRoundOutput` now closes the logical composition from that scheduled
successful round to the checked final-output theorem. It retains the concrete
accepted shift and tags and selected planted-block nonsingularity. For any
local-result function `res`, if selected indices satisfy the exact pinned
`HowellSpec` on the generated combined kernel rows and complementary indices
satisfy the Pohlig--Hellman residue divisibility condition, the theorem proves

```text
exists o, runFinal q P Q res = some o and o • P = Q.
```

This uses the generated-lattice `GoodAt` witnesses supplied by the schedule,
`howell_localSol` for selected prime powers, `localSol_of_ph` elsewhere, and
the checked CRT/final phase. The targeted build completes 9,686 jobs and the
full proof gate reports `PASS 611 thm 0 trusted`.

The theorem intentionally does not replace `HowellSpec` or the PH residue
condition with an executable solver. Those implementations and bit costs,
plus restart expectation and curve-family coverage, remain separate
obligations. [pcc:unverified]

`MachinePrimeOrderSchedule` removes the abstract selected-factor supply issue
for a prime-order group. It takes the singleton system

```text
index type = Fin 1,  q_0 = ell_0 = N,  v_0 = 1,
I = univ,  nu0 = 8B,
```

and derives every schedule premise from `N` prime, `8B <= N`, and `s >= 4`.
In particular, positivity of the checked root base gives `8 <= N`; monotonicity
of powers gives `8 <= N^(s-3)`; the sample budget is exactly
`4*(2B) <= 8B`; and the singleton cofactor is one. The conclusion explicitly
includes pairwise coprimality and `N = product_i q_i`, along with the concrete
successful-round witness and unique `GoodAt` result. The targeted build
completes 9,686 jobs and the final proof gate reports
`PASS 612 thm 0 trusted`.

This specialization does not establish the factor-base coverage/draw bound or
implement and cost Howell reduction. Retry expectation and end-to-end bit
complexity remain separate obligations. [pcc:unverified]

`MachinePrimeOrderOutput` closes the next composition step. It feeds the
singleton schedule's pairwise/product identities and unique `GoodAt` witness
into `ECDLP.L114.round_output`. Since the selected set is
`univ : Finset (Fin 1)`, any complementary index assumption contradicts
membership in `univ`; the Pohlig--Hellman branch is therefore vacuous. For
every local-result function whose unique entry satisfies the exact pinned
`HowellSpec`, the checked conclusion is

```text
exists o, runFinal q P Q res = some o and o • P = Q.
```

The targeted build completes 9,688 jobs and the staged full proof gate reports
`PASS 613 thm 0 trusted`. This reduces prime-order recovery to one visible
Howell certificate; it does not construct that certificate or assign it a
runtime. Coverage/draw instantiation, retry expectation, local-solver cost,
and complete bit complexity remain open. [pcc:unverified]

`MachinePrimeHowell` constructs that certificate for prime order. The general
paper algorithm uses minimum-valuation pivots over `Z/ell^v`; here `v = 1`, so
two ordinary field projections over `ZMod N` eliminate coordinates zero and
one. The formal span invariant for each projection is

```text
span(clearStage rows c) = span(rows) intersection ker(coord c).
```

After both passes, the solver scans for a row with nonzero fourth coordinate
and returns `-r_2/r_3`. Lean proves both halves of the exact pinned
`HowellSpec`: every returned value has `(0,0,z,-1)` in the original additive
closure, and `none` excludes every such value. The composed theorem applies
this executable result directly to the machine rows and returns a verified
final discrete logarithm with no Howell premise.

The implementation has three length-`s` pivot scans and two fixed-width row
projections. This gives `O(s)` field operations and, using standard modular
arithmetic, `O(s * poly(log N))` bit operations. The correctness theorem is
kernel-checked; this bit-cost envelope is derived from the source structure
and is not yet represented by a Lean machine-cost semantics. The targeted
build completes 9,689 jobs and the staged full proof gate reports
`PASS 637 thm 0 trusted`. Coverage/draw instantiation, retry expectation, and
the complete relation-generation bit-cost theorem remain open.
[pcc:unverified]

`MachinePrimeRetry` converts the checked failure count into a quantitative
retry theorem without treating existence as probability. Stronger explicit
conditions `s >= 8` and `16B <= N` split the normalized failure budget into an
exponential term below `1/4` and two terms at most `1/8`, so fewer than half of
the actual finite `(nu,tags)` seeds fail. At least half therefore succeed, and
fresh independent retries have the exact geometric tail with expected retry
count at most two. A pointwise bridge proves that membership in that same
successful event reaches the executable Howell/final-check output `o • P = Q`.
The targeted build completes 9,690 jobs and the staged proof gate reports
`PASS 645 thm 0 trusted`. Uniform coverage/draw instantiation and complete
per-round bit complexity remain separate obligations. [pcc:unverified]

## Claim boundary

No result in the proposed rank census proves a subexponential ECDLP algorithm. E1 can identify or reject a finite-size compression mechanism. E4 can establish an exact-engine improvement on a frozen ladder. E5 can establish complete relation-oracle progress. A complexity claim still needs a proved family invariant and complete end-to-end cost theorem. [pcc:unverified]

## State of evidence

This package contains designs, controls, stop gates, a draft schema record, and the core E0 canonical-IR implementation. It contains no E1 measurements, no benchmark rows, and no frozen protocol. The protocol intentionally blocks data collection until the remaining E0 coverage, census binary and hashes, preflight, power justification, and final ladder are committed.
