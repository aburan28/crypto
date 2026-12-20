= ECDLP subexponential and cube-root research leads
<ecdlp-subexponential-and-cube-root-research-leads>
#strong[Date:] 2026-12-17 #strong[Status:] proposals and deferred
falsifiers only --- no algorithm, exponent, recovery, or matched-rho
improvement is claimed. Every assessment and proposed next step is
`[pcc:unverified]`. #strong[Review base:] `crypto`
`aee83dcb67c7676a1df20f464176e76f2108e0b9` plus current open-PR records
and historical standalone campaign notes.

#figure(image("LEAD_MAP.svg", alt: "Lead map: prior evidence to ten falsifiers"),
  caption: [
    Lead map: prior evidence to ten falsifiers
  ]
)

== 1. Decision and recommended order
<decision-and-recommended-order>
The prior record does not support another generic factor-base,
coordinate, MITM, or solver-tuning sweep. The useful remaining work is
narrower:

+ #strong[L1 --- prove or refute the common-weight `H = O(dB)` span
  law.] This is the only reviewed lead with a direct, measured path to a
  smaller leading constant in the elliptic-net algorithms.
+ #strong[L2 --- make the Gaussian evaluator certified and measure its
  real cost.] Replace `f64` with the papers' dyadic arithmetic and count
  touched terms, candidates, and error, rather than assuming the
  asymptotic routine is cheap.
+ #strong[L3 --- finish one sphere query with zero explicit term
  enumeration.] This is the decisive end-to-end bridge, not another
  Sections 3--4 toy.
+ #strong[L4 --- share one lattice enumeration across interval centers.]
  Port the finite-field Gaussian-DLP idea that has not appeared in the
  reviewed ECDLP follow-ups.
+ #strong[L5 --- write a concrete `D*` and hidden-constant certificate.]
  No practical cost statement should precede this.
+ #strong[L6 --- replace Kiltz's full torsion grid with adaptive
  evaluation minors.] This directly attacks the largest hidden setup
  object.
+ #strong[L7 --- stratify the m=6 partial-sum tables by low-bit fibre.]
  This tests the campaign's observed non-uniformity rather than another
  generic k-sum variant.
+ #strong[L8 --- derive a multi-scale theta-index split.] A new index
  decomposition, not a smaller constant in the existing two-scale cost
  formula.
+ #strong[L9 --- test sparse-Fourier filters outside the proved
  small-image barrier.] The large-image and factor-base-only cases are
  explicitly left open by Kaarelson.
+ #strong[L10 --- optimize the actual contraction schedule on EC
  networks.] Measure predicate-elimination tables and local predicate
  evaluation, not binary-gate treewidth as a proxy.

The first five are prerequisites to a credible elliptic-net
implementation. L6--L8 are the cube-root-specific structural leads. L9
and L10 are alternative routes that do not depend on the elliptic-net
preprints being correct.

== 2. Evidence map and exclusions
<evidence-map-and-exclusions>
=== Current algorithmic record
<current-algorithmic-record>
- Akshima et al.~give a conditional subexponential prime-field ECDLP
  algorithm using randomly hashed factor bases, a linear-size low-degree
  arithmetic BTN, and an external contraction theorem. Its own crossover
  estimate is galactic \[S1\]. Theorem 3 encodes one `d`-bit
  multiplication with fewer than `550(d+1)` edges and maximum degree
  below `136(d+1)^{3/4}` \[S1 §4.2, Lemma 7\].
- Liu--Zhang--Ren add deterministic dense factor bases by conditional
  expectations \[S2\]. Saroha's parameter analysis shows that, as
  written, the method is slower than exhaustive search over an enormous
  parameter range, gives a sharper admissible precision range, and still
  changes nothing at practical sizes \[S3\].
- Kaarelson's v2 records the decomposition/counting engine, its
  constants, and explicit open problems: plain-box coverage, practical
  decomposition, per-curve higher-genus/extension-field analogues,
  remaining Lean bridges, and a linear-size exponentiation network \[S4
  §11\].
- Zhang claims an elliptic-net `L[1/2, sqrt(12)]` algorithm. The lab has
  rebuilt the separate existential Lean development and checked the
  scoped Sections 3--5 toy, but not the full explicit-constant algorithm
  \[S5; R6, R7\]. The general shell-weight lemma, machine correctness,
  exact arithmetic, stage costs, and one-tape simulation remain
  unformalized \[R9\].
- Kiltz claims `L[1/2, 2]` with a different rank-3/four-theta
  construction. The preprint itself says hidden constants prevent
  practical impact and names their reduction as the main open problem
  \[S6 Remark 1.3\]. The lab's open implementation explicitly does not
  instantiate the literal torsion-grid algorithm at cryptographic sizes
  \[R12\].

=== What not to re-propose
<what-not-to-re-propose>
#figure(
  align(center)[#table(
    columns: (50%, 50%),
    align: (auto,auto,),
    table.header([Closed or dominated family], [Consequence for this
      portfolio],),
    table.hline(),
    [Generic enumeration, MITM, pair tables, sumset tables, random-tuple
    joins], [New value must come from structure, not another split. The
    balanced 3+3 m=6 engine already has `Theta(p^{1/2})` time and
    memory, against a `p^{1/3}` envelope \[R10\].],
    [Coordinate models, Edwards/x-only variants, isogenous
    representatives, automorphism folding], [Constants only; no
    subexponential mechanism.],
    [Pairings, anomalous lifts, MOV, small embedding degree,
    supersingular transfers], [Special curves only, not general
    prime-field ECDLP.],
    [Coppersmith/small-root, digit/box, sparse-polynomial and
    low-treewidth multiplier layouts], [The lab has measured or proved
    the relevant volume, width, and coverage obstructions \[R1--R4\].],
    [SAT/CDCL and generic Gröbner elimination], [Already slower than
    enumeration in the reviewed records; an engine win must be justified
    by new algebraic structure.],
    [Summing elliptic-net values as if it were another relation
    oracle], [The preprint's mechanism is summation by degeneration, not
    a new Semaev solver \[S5, R6\].],
    [Refining the elliptic-net leading constant without Appendix A and
    `D*`], [The lab's own cost analyses inherit those unproved
    components \[R8, R9\].],
    [More scalar-recovery toys on small curves], [They do not measure
    asymptotic cost or close a proof obligation.],
  )]
  , kind: table
  )

=== Gaps that remain genuinely actionable
<gaps-that-remain-genuinely-actionable>
- The measured common-weight truncation `H_min` is near `0.2–0.61 dB` on
  the small table, far below the valence-bound `H_d = Theta(dB^2)`
  \[R11\]. No asymptotic proof exists in either direction.
- The native Gaussian kernel uses `f64`, sees error grow about fourfold
  per recursion depth, has 128-bit rational limits, and does not
  implement the papers' certified dyadic arithmetic or Voronoi
  preprocessing \[R13\].
- The full sphere-to-Gaussian bridge still enumerates sphere terms or
  finite coefficient boxes \[R12, R14\].
- The m=6 engine's 3-sum table has `Theta(p^{1/2})` entries. Its probe
  counts scatter around the uniform model by roughly `0.3x–5x`, which is
  evidence of non-uniformity but not yet an algorithm \[R10\].
- The finite-field Gaussian-DLP paper reuses one enumeration across a
  family of interval centers \[S7 §§5--7\]. That technique has not
  appeared in the reviewed elliptic-net ECDLP follow-ups.

== 3. Lead cards
<lead-cards>
=== L1. Exact common-weight span law and sparse functional
<l1.-exact-common-weight-span-law-and-sparse-functional>
#strong[Target:] subexponential constant, with a possible proof of
`H = O(dB)`.

#strong[Mechanism.] Treat the truncated `a_j(z)` as a vector-valued
modular form, not as an anonymous count matrix. Use the ideal-lattice
description of the residue labels and decompose the span into explicit
Eisenstein/cusp and old/new components. The objective is either a proof
of `H_min = O(dB)` with a constructive sparse functional, or a family
that forces the valence-scale `H_d = Theta(dB^2)` back up.

#strong[Why this is not already closed.] The lab measured small `H_min`,
often `±1`-sparse, but explicitly says there is no proof for all `B,d`
\[R11\]. The preprint proves only the much larger valence bound \[S6
Appendix A; S5 §6\].

#strong[Smallest falsifier.] Extend exact convolution and independent
rational rank checks to `B ∈ {101, 257, 1021}`, `d ∈ {1,2,3,4}`. Use two
prime-modulus rank computations plus fraction-free rational elimination
on every smaller case and the largest tractable case. Record `H_min/dB`,
rank growth, and the weights/denominator. In parallel, attempt the
oldform decomposition on the smallest nontrivial cases.

#strong[Kill criterion.] Stop if `H_min/dB` rises on two consecutive
size doublings with no flattening, if the sparse pattern disappears at
the valence scale, or if the oldform analysis proves that no `O(dB)`
functional exists. Do not extrapolate from the current table alone.

#strong[If it survives.] Derive the complete frequency-cost formula,
including the weight construction, common denominator, and lifted CRT
work. The existing cost note's conditional `2 → sqrt(2)` path remains
conditional until this whole chain lands \[R11\].

#strong[Cost boundary.] This is a proof/certificate task, not evidence
of an ECDLP speedup. Charge table construction, exact rank, independent
verification, and downstream use; do not compare against rho.

=== L2. Certified dyadic Gaussian evaluator and cost law
<l2.-certified-dyadic-gaussian-evaluator-and-cost-law>
#strong[Target:] subexponential correctness and constants.

#strong[Mechanism.] Implement the papers' `p0`-bit dyadic fixed-point
arithmetic with guarded error budgets, exact rational data, and
arbitrary-precision real/complex tables. Replace the current `f64`
kernel's approximate sums and 128-bit rational limits. Independently
count touched lattice terms, closest point candidates, doubling steps,
and phase evaluations.

#strong[Why this is not already closed.] The native kernel checks
low-dimensional identities but makes no `2^{-t}` guarantee and reports
roughly `4x` error growth per level \[R13\]. The preprints specify
precision `p0 = P + (J+5)v` and `2^{O(s)}poly(N,P)` time/space \[S5
Appendix A.3; S6 Appendix G/H\].

#strong[Smallest falsifier.] At ranks `s = 1,2,4,8,12`, precisions
`P = 64,256,1024`, compare against direct truncated sums and an
independently scaled high-precision oracle. Use both paper parameter
schemes and adversarial ill-conditioned metrics. Record actual error,
not only residuals.

#strong[Kill criterion.] Stop if touched work grows as `P^{Theta(s)}`
after accounting for `2^{O(s)}`, if the certified error bound fails, or
if the closest-point routine needs unbounded enumeration. A passing test
must still be followed by a full cost comparison, not a speedup claim.

#strong[If it survives.] Feed L3 and L4, and compare against brute force
and the fastest available lattice library on the same inputs. Adaptive
precision and Voronoi preprocessing become the next cards.

#strong[Cost boundary.] Charge arbitrary-precision arithmetic, CVP
preprocessing, all candidates, output precision, and memory. `f64`
residuals and tests alone are not evidence of an exponent or a practical
implementation.

=== L3. One complete sphere query with zero explicit term enumeration
<l3.-one-complete-sphere-query-with-zero-explicit-term-enumeration>
#strong[Target:] subexponential bridge validation.

#strong[Mechanism.] Connect nodal Tate series, signed cones, common
weights, lifting/interpolation, Gaussian evaluation, and CRT into one
query whose implementation never iterates over the sphere terms or
finite coefficient boxes. The direct oracle and the existing F47
order-49 fixture supply the ground truth.

#strong[Why this is not already closed.] I1/I2 checked Lean rebuild and
scoped family/Tate checks, including the answer sphere \[R7\]. The
current conformance backend still enumerates sphere terms and finite-box
coefficients \[R12, R14\].

#strong[Smallest falsifier.] Reproduce all nine sphere sums and the
answer/witness with the accelerated path. Assert in code that no
sphere-term or finite-box enumeration occurs, and compare each output
and every intermediate bound with the direct family oracle. Preserve all
failures.

#strong[Kill criterion.] Any mismatch, any fallback to explicit
enumeration, or an uncertified approximation. If the only successful
route enumerates, L3 is closed and further constant work is premature.

#strong[If it survives.] Scale one parameter and charge the complete
query ledger: series truncation, branch count, weight construction,
interpolation nodes, Gaussian calls, CRT primes, and memory. Only then
compare to direct evaluation.

#strong[Cost boundary.] A successful toy query proves a software bridge
only. It does not prove the `L[1/2]` bound or a speedup.

=== L4. Shared-center lattice enumeration from the finite-field Gaussian algorithm
<l4.-shared-center-lattice-enumeration-from-the-finite-field-gaussian-algorithm>
#strong[Target:] subexponential engineering and possibly lower hidden
constants.

#strong[Mechanism.] Replace independent closest-vector searches at each
interval center by one enumeration tree reused across all centers. This
is the central analytic trick in Zhang's finite-field Gaussian-DLP v2.2,
not a generic call for "more Gaussian optimization" \[S7 §§5--7\].

#strong[Why this is not already closed.] The reviewed ECDLP follow-ups
implement independent closest-vector routines and dyadic interval
smoothing but do not evaluate this sharing mechanism \[R13; S5 §9; S6
Appendix C--E\].

#strong[Smallest falsifier.] On a family of interval centers from one
actual smoothing schedule, compare independent enumerations against one
shared tree with exact outputs. Measure unique candidates, total
candidates, tree copies, memory, and CVP queries. Use an adversarial
center set that shares no useful structure as a null.

#strong[Kill criterion.] Stop if shared enumeration does not reduce
total work after charging tree construction and memory, or if centers
require incompatible certified boxes. Preserve the independent null
rather than comparing only to unoptimized code.

#strong[If it survives.] Integrate with L2/L3 and derive which center
families permit the sharing proof. A negative answer for all center
families closes L4.

#strong[Cost boundary.] Count every shared and per-center operation. A
smaller CVP count alone is not an end-to-end improvement.

=== L5. Concrete `D*` and hidden-constant certificate
<l5.-concrete-d-and-hidden-constant-certificate>
#strong[Target:] subexponential cost accounting.

#strong[Mechanism.] Turn every `D* = 2^{O(sqrt n)}` into named
quantities: `D_w`, mark counts, exponent/radius bounds, branch factors,
common denominators, interpolation-node bounds, and precision
requirements. Produce one formula with an explicit `kappa`, not another
table of hypothetical crossovers.

#strong[Why this is not already closed.] The implementation assessment
identifies `D*` as unquantified \[R15\], and the cost note varies
`kappa` because no concrete value is available \[R11\]. The papers
define the quantities but do not supply a useful universal numerical
constant \[S5, S6\].

#strong[Smallest falsifier.] Build a census of those quantities on a
small parameter panel and prove the associated upper bounds.
Independently recompute the certificate from source formulas, not from a
fit to measured time.

#strong[Kill criterion.] Stop if no single precision/memory schedule
satisfies the certificate, or if a proved lower bound already exceeds
the available research budget. Do not replace missing values with
`kappa = 0`.

#strong[If it survives.] Recalculate the concrete cost bound and decide
whether L2--L4 are worth integrating. Only then discuss practical sizes.

#strong[Cost boundary.] This is an exact accounting deliverable, not an
experiment or a measured attack. Unknown values stay unknown.

=== L6. Adaptive evaluation minors instead of Kiltz's full torsion grid
<l6.-adaptive-evaluation-minors-instead-of-kiltzs-full-torsion-grid>
#strong[Target:] cube-root setup and hidden setup memory.

#strong[Mechanism.] Replace the full torsion-grid evaluation with an
incremental minor search: add grid points until the selected section
basis reaches its required rank, certify the minors, and stop. Use CRT
across small primes without trying to identify rows across primes, as in
Kiltz's reconstruction \[S6 §1.1 and Appendix B\]. The goal is a smaller
grid and smaller label/lift storage, not a different discrete-log
problem.

#strong[Why this is not already closed.] Kiltz uses a prime `m0` chosen
from a cohomological bound and evaluates grid data to detect every
relation \[S6 §§4.2, 5.3\]. The lab's implementation records the hidden
constants rather than removing them \[R12\]. No reviewed record tests
minimum evaluation subsets.

#strong[Smallest falsifier.] For the smallest nontrivial section spaces,
compute the smallest grid that certifies all required ranks and compare
it with the full grid required by the bound. Charge basis search, lift
construction, labels, minor checks, and CRT. Use random dependent
sections as a negative control.

#strong[Kill criterion.] Stop if the adaptive grid is within a constant
factor of the full grid, if the minor search costs more than it saves,
or if the required independence cannot be certified without the full
bound. No asymptotic claim from one toy basis.

#strong[If it survives.] Derive a general lower/upper bound for adaptive
grid size and integrate it with the rank-3/four-theta implementation. A
successful special case must be generalized before any cube-root claim.

#strong[Cost boundary.] Charge every grid point, lift, label, rank
check, and CRT prime. Hidden constants must be explicit in the result.

=== L7. Low-bit-stratified 3+3 partial sums for the m=6 engine
<l7.-low-bit-stratified-33-partial-sums-for-the-m6-engine>
#strong[Target:] cube-root relation search.

#strong[Mechanism.] Partition 3-sum tables by output-bit fibre. Use the
campaign's D2/D4 low-bit and carry structures to skip entire strata or
query the highest-yield strata first. Compare against the same 3+3 table
with shuffled strata and against an independent random-base null.
Require exact decompositions on every planted and unplanted trial.

#strong[Why this is not already closed.] The engine's probe counts
scatter by `0.3x–5x` around uniformity \[R10\], and the campaign's
formal work measures low-bit fibre excess. The current README explicitly
recommends exploiting this structure but does not supply a stratified
algorithm \[R10\].

#strong[Smallest falsifier.] Freeze the same curves, factor bases,
residuals and seed policy as the m=6 engine. Measure expected
query+build cost, memory, verified-hit rate, and misses per stratum.
Charge every auxiliary table and every false lead.

#strong[Kill criterion.] Stop unless both `E[query+build] < 9p^{1/3}`
and `memory < p^{1/3}` hold on two consecutive size doublings, with all
returned decompositions verified and no hidden full-table fallback.
Matching the random null closes the low-bit mechanism.

#strong[If it survives.] Prove the relevant fibre law and use it to
choose strata without measurement-driven retuning on holdouts. If the
effect is only a constant factor, classify it as engineering, not cube
root.

#strong[Cost boundary.] Every partial sum, table entry, query, negative
probe, memory byte, and verification belongs in the ledger. Uniformity
is a null model, not an assumption to accept without testing.

=== L8. Multi-scale theta-index decomposition toward a polynomial cube root
<l8.-multi-scale-theta-index-decomposition-toward-a-polynomial-cube-root>
#strong[Target:] a new `r^{1/3}` route, not a smaller `L[1/2]` constant.

#strong[Mechanism.] Replace the two-scale `Y^d` decomposition by three
or more nested index scales. Derive the recurrence for frequency count,
interval restrictions, precision, and memory before implementing
anything. The desired result is a proof that the leading exponent
becomes `1/3` (or an explicit intermediate value below `1/2`), rather
than another optimization of the existing `Y^6 n^{d/2}` term.

#strong[Why this is not already closed.] The constant note explicitly
says the exponent needs a different split with more than two scales
\[R11\]. The reviewed BARRIER work does not supply one.

#strong[Smallest falsifier.] Write the three-scale recurrence and check
it on the smallest exact example that exercises all three scales.
Require a closed-form cost with named constants and an independent
direct sum.

#strong[Kill criterion.] Stop if the recurrence reintroduces the
two-scale bound, if precision or memory loses subexponential control, or
if no explicit polynomial improvement below `1/2` results. A smaller
hidden constant alone is not success.

#strong[If it survives.] Generalize the recurrence and test one toy
sphere query with no enumeration. Only then discuss the cube-root
algorithm class.

#strong[Cost boundary.] This is a mathematical model first. No claim
follows from a parameter split without the full summation and proof
chain.

=== L9. Sparse-Fourier filters outside the small-image Wagner barrier
<l9.-sparse-fourier-filters-outside-the-small-image-wagner-barrier>
#strong[Target:] alternative subexponential or cube-root decomposition.

#strong[Mechanism.] Construct a large-image nonlinear label for which
approximate additivity holds only on sums of factor-base points.
Candidate labels may use smoothed interval residues or a net-derived
nonlinear statistic, but must be computable from public coordinates
without knowing the logarithm. Kaarelson's filter theorem explicitly
excludes `s > n^{1/28}` and filters correct only on sums of factor-base
points \[S4 §11\].

#strong[Why this is not already closed.] The small-image barrier does
not cover those two cases. Prior low-bit filters were additive only at
the random rate, so the new test must use a different label and the
exact exceptions, not repeat that failed experiment.

#strong[Smallest falsifier.] On held-out curves and factor bases,
measure the additivity error, image size, largest fibre, and nonzero
Fourier coefficient against size-matched random labels. Test whether a
Wagner-style merge has a nontrivial quotient/filter action.

#strong[Kill criterion.] Stop if the statistics match the random null,
if the label is DLP-equivalent to compute, or if no sub-`sqrt(r)` merge
follows after the label's evaluation cost is charged. A large image
alone is not a mechanism.

#strong[If it survives.] Prove the corresponding sparse-Fourier/filter
bound and price the full k-tree, including list construction and
recovery.

#strong[Cost boundary.] Require a real merge with explicit lists and
verified relations; a statistical anomaly is not a solver.

=== L10. Network-specific contraction schedule with local arithmetic predicates
<l10.-network-specific-contraction-schedule-with-local-arithmetic-predicates>
#strong[Target:] an alternative BTN route with a smaller effective
constant.

#strong[Mechanism.] Use the BTN model's arbitrary polynomial-time
predicates: evaluate multiplication locally at a vertex where the degree
condition permits, and optimize the elimination order by table width
times predicate-evaluation cost. Do not substitute binary-gate treewidth
for the actual contraction schedule. Compare the standard 550-edge
multiplication gadget with local predicates only where the theorem's
degree bound allows them \[S1 Remark 1; R2 §X\].

#strong[Why this is not already closed.] Existing measurements
characterize graph width and the published encoding, not the best
schedule on the lab's specific EC network. The standalone lead register
observes that local multiplication can be valid at practical `b`, but
does not provide a contraction engine or a proof of lower total work
\[R2 §X\].

#strong[Smallest falsifier.] On a fixed EC-addition network, enumerate
candidate junction trees and compute exact table widths and predicate
costs. Use an independent contraction evaluator to check the final count
and witness.

#strong[Kill criterion.] Stop if no schedule beats the published gadget
after all predicate evaluations and table storage are charged, or if the
degree cap is violated. Do not infer a win from a smaller number of
edges alone.

#strong[If it survives.] Prove the specialized schedule and run the full
relation pipeline. The external contraction theorem remains an
assumption, so this cannot be an unconditional algorithm claim.

#strong[Cost boundary.] Table width, local predicate complexity,
description size, memory, and all queries belong in the comparison.

== 4. Deferred execution cards
<deferred-execution-cards>
Each lead has a draft card under `backlog/XP-20261217-<slug>/` with its
question, decision value, prerequisites, smallest discriminating
experiment, and cost boundary. They remain drafts: no protocol has been
executed, no results exist, and no run has been scheduled. No seed
manifest is invented for old results. New executions must freeze seeds,
inputs, controls, resource limits, and acceptance criteria before
outcomes.

Recommended execution dependency graph:

```text
L1 common weights ─┐
                   ├─> L2 certified Gaussian ─> L3 zero-enumeration bridge
L4 shared centers ─┘            ▲                      │
                                └──── L5 D* certificate ┘
L6 adaptive grid ─────────────── independent Kiltz setup track
L7 low-bit m=6 ──────────────── independent cube-root relation track
L8 multi-scale ──────────────── mathematical model before code
L9 Fourier filter ───────────── independent alternative route
L10 contraction schedule ────── independent BTN route
```

== 5. Sources checked
<sources-checked>
=== Primary papers
<primary-papers>
- #strong[\[S1\]] Akshima et al., #emph[A Subexponential Time Algorithm
  for Elliptic Curve Discrete Logarithm], v1.0, 2 Dec 2026. Sections
  1.4, 2, 3.1, 4.2 and Lemma 7.
  https:/\/github.com/bochum-crypto/subexponential-ecdl
- #strong[\[S2\]] Liu, Zhang, Ren, #emph[A Deterministic
  Subexponential-time Algorithm for the Discrete Logarithm Problem], 23
  Nov 2026, ePrint 2026/3020. Theorem 2.2, Stage I conditional
  expectations and the contraction lemma.
- #strong[\[S3\]] Saroha, #emph[The Deterministic Discrete-Logarithm
  Algorithm of Liu, Zhang and Ren Is Slower than Exhaustive Search…],
  ePrint 2026/3145. Abstract and parameter conclusions.
  https:/\/eprint.iacr.org/2026/3145
- #strong[\[S4\]] Kaarelson, #emph[A Fast Algorithm for Elliptic-Curve
  Discrete Logarithms], v2, 1 Nov 2026. §11 open problems and the
  filter/Wagner barrier. https:/\/github.com/kaarelkaarelson/fast-ecdlp
- #strong[\[S5\]] Zhang, #emph[Elliptic Curve Discrete Logarithms in
  L\[1/2\] Time], Hexagon 2612.02490v1. §§3--10 and Appendix A.
  https:/\/hexagonmath.org/2612.02490v1
- #strong[\[S6\]] Kiltz, #emph[Elliptic Curve Discrete Logarithms in
  L\[1/2, 2\] Time], Hexagon 2612.03048v1. Remark 1.3, §§1, 4--6 and
  Appendices A--J. https:/\/hexagonmath.org/2612.03048v1
- #strong[\[S7\]] Zhang, #emph[Deterministic Discrete Logarithms in
  Finite Fields via Lattice Gaussian Sums], v2.2, 13 Dec 2026. §§1, 5--7
  and the shared-center enumeration argument.
  https:/\/hexagonmath.org/2612.01628v1

=== Lab record
<lab-record>
- #strong[\[R1\]] `research/ecdlp_subexp_desk_20261101/README.md`
- #strong[\[R2\]] `subexp/LEADS.md`, `subexp/NOVELTY.md`,
  `subexp/REPORT.md`, and
  `subsqrt-oracle-campaign-20261130/{IDEAS.md,STATUS.md}` (historical
  standalone notes; barriers and closed mechanisms)
- #strong[\[R3\]]
  `cuberoot-ecdlp-campaign-20261202/{GOAL.md,BARRIER.md,DOORS.md, CLOSURES.md,HNC_ROADMAP.md,ROUND2_FINAL_POSITION.md}`
- #strong[\[R4\]]
  `research/subexp_routes_20261125/ROUTE_SYNTHESIS_20261125.md`
- #strong[\[R5\]]
  `research/elliptic_net_lhalf_20261216/{README.md,upstream/README.md}`
- #strong[\[R6\]]
  `research/elliptic_net_lhalf_ideas_20261216/{ASSESSMENT.md,IDEAS.md}`
- #strong[\[R7\]] `research/elliptic_net_lhalf_i1i2_20261217/README.md`
- #strong[\[R8\]]
  `research/elliptic_net_lhalf_cost_20261216/CONSTANT_SUMMARY.md`
- #strong[\[R9\]]
  `research/elliptic_net_lhalf_formal_20261216/notes/roadmap.md`
- #strong[\[R10\]] `research/cuberoot_engine_mitm_20261208/README.md`
- #strong[\[R11\]]
  `research/lhalf_common_weight_truncation_20261217/README.md`
- #strong[\[R12\]] cryptanalysis PR \#2975, Kiltz implementation and
  hidden-constant boundary,
  https:/\/github.com/isogeny-labs/cryptanalysis/pull/2975
- #strong[\[R13\]]
  `research/elliptic_net_lhalf_gaussian_20261216/README.md`
- #strong[\[R14\]] cryptanalysis PRs \#2967 and \#2968, especially the
  remaining sphere-term/finite-box enumeration limits
- #strong[\[R15\]]
  `research/elliptic_net_implementation_assessment_20261216/ASSESSMENT.md`

=== Retrieval limits and review receipt
<retrieval-limits-and-review-receipt>
`kb_status` MCP is not loaded. The repository wrapper fails with
`research-kb: no executable found; set RESEARCH_KB_BIN or put research-kb on PATH`.
A fresh sparse crypto-autoresearcher checkout returned VLT1 ciphertext;
the available KMS token is invalid and no plaintext key was accessible.
The lead atlas was therefore used from a local decrypted checkout at its
available revision, supplemented by current GitHub `main`, open PR
bodies/files, and the primary papers above. No absence or novelty claim
is inferred from the failed KB/atlas refresh. The lead-atlas matches
checked covered common weights, Gaussian/shared-center methods, torsion
grids, low-bit factor bases, and contraction schedules.

The canonical scoreboard, progress timeline, and IC leaderboard were
checked conceptually but left unchanged: this PR adds proposals, not
measured results. No new graphable fact is promoted into those views.
