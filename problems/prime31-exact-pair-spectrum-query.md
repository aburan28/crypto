# Exact sublinear queries on the Prime31 elliptic pair spectrum

- **Status:** open
- **Kind:** mathematical algorithm and complexity gap; proved obstruction for explicit symmetric-pair representations; separate native-build dependency. `[pcc:unverified]`
- **Affected work:** [Prime31 study](../research/prime31_summation_compression_20261122/README.md), [S5 invariant-norm study](../research/pplus_s5_invariant_norm_20261203/REPORT.md), [Dickson-basis orbit norm](../research/pplus_s5_nonlinear_batched_20261204/REPORT.md), [PR #4977](https://github.com/isogeny-labs/crypto/pull/4977), [PR #4979](https://github.com/isogeny-labs/crypto/pull/4979), and [PR #6698](https://github.com/isogeny-labs/crypto/pull/6698)
- **Next action owner:** coordinator of the existing summation-polynomial task and its available algebra/Rust/validation workers
- **Last updated:** 2026-12-04

## Problem

The rational quadratic and pair-spectrum representations are exact, but no new algorithm has a justified sublinear empty-inclusive query cost for the actual Dickson-derived pair spectrum with comparable charged setup and complete witness recovery. The fixed field p=2^31-1 supplies a concrete regression instance; asymptotic claims require a specified growing family. [pcc:unverified]

Let A={+P_i,-P_i} be the signed rational base with B distinct abscissae, X=x((A+A) minus O), and D=|X|<=B^2. The current exact baseline uses the pair spectrum and S3/complement search with quasi-linear-in-D target work, plus the requested output. Low ordinary rank of the S3 evaluation matrix, quadratic input equations, and fast evaluation of a supplied witness do not establish faster relation discovery. [pcc:unverified]

## Evidence and uncertainty

- **Written algebra:** the [pencil note](../research/prime31_summation_compression_20261122/iteration10/S3_PENCIL_CONTRACTION.md) and independent review provide rank at most three, a degree-D column product, exact formal target degree 2D-1 in the split quotient, and the limited dense-format costs. The source discriminants already split; a nonsquare test prunes no nondegenerate component. These are unverified written claims, not general lower bounds. [pcc:unverified]
- **Available parameters:** the [family correction](../research/prime31_summation_compression_20261122/iteration10/FAMILY_SIZE_CORRECTION.md) applies Chang's smooth-modulus theorem to chosen fields and supports any fixed 0<beta<5/12 for the stated dense full-fibre construction on a supplied eligible odd-order curve. Source construction, a required prime-order family, useful rank, and exact query solving remain separate. [pcc:unverified]
- **Follow-up:** the leaf-to-pair norm identity and F7 counterexample are in [the norm review](../research/prime31_summation_compression_20261122/iteration10/quotient_followup/DICKSON_PAIR_NORM_REVIEW.md). The exact norm retains B^2 chart structure but the pair selector need not inherit a uniform normalized D2 tower. The [parallel-result review](../research/prime31_summation_compression_20261122/iteration10/parallel_review/REVIEW.md) retains the forced resultant multiplicities and cancellation-reduced support bound. [pcc:unverified]
- **S5 operator control:** the [block-Krylov study](../research/pplus_s5_block_krylov_20261202/REPORT.md) measured full `n^2` block-Hankel rank and trace degrees `1,3,10=binomial(n+1,2)` at `n=1,2,4`. Increasing the projection block did not compress the actual target-specialized S5 multiplication operator. [pcc:unverified]
- **Exact representation obstruction:** the [invariant-norm certificate](../research/pplus_s5_invariant_norm_20261203/REPORT.md) proves that explicit swap-invariant coordinates and unordered-factor enumeration have exactly `U(n)=n(n+1)/2` slots or emissions, with `U(2n)+n=4U(n)`. Native producer/verifier replay, a corruption canary, a readable basis proof, and a five-theorem Lean gate agree. This closes those explicit models only; it is not a general circuit lower bound. [pcc:unverified]
- **Nonlinear component advance:** the [Dickson-basis orbit panel](../research/pplus_s5_nonlinear_batched_20261204/REPORT.md) forms the complete target-specialized S5 sign norm before Laurent lifting and charges both translations to `D_2`. Exact products fell from 7,449,234 for the strongest ordinary paired baseline to 3,815,898 (1.952157526x); avoiding the Laurent representation reduced the predecessor count by 48.123270066x. An independent Rust construction and three evaluation controls agree, but the materialized state factor remains 16 and no zero-child selector exists. [pcc:unverified]
- **Native execution:** the third dedicated original-root run [45113871392](https://github.com/isogeny-labs/crypto/actions/runs/45113871392) failed compilation in unchanged binary_hyperelliptic_index_calculus.rs before any new test or issuer ran. The [source audit](../research/prime31_summation_compression_20261122/iteration6/evidence/third-blocker-source-audit/AUDIT.md) identifies the introducing merge and both valid parents; a complete intended union was not reconstructed. No substituted crate is a full-root pass. [pcc:unverified]
- **Missing capability:** a new target-query algorithm and its proof; independently qualified native execution; any admitted performance run. The KB, Conductor, EKS credentials and signed verifier runtime are unavailable in this interactive environment. Native Space access has an independent unresolved service/authorization state.

This evidence does not establish that every compact index is impossible. Arbitrary-set linear-span counts and dense output allocations are restricted representation results. A small counterexample rejects one automatic folding rule; it does not reject all other coordinates or a Prime31-specific construction. [pcc:unverified]

## What would unblock it

- [ ] **Requested component advance:** give an exact O-tilde(D^theta+h) target-query algorithm for fixed theta<1 against the named quasi-linear-in-D component baseline, with comparable charged setup, all misses, signs, collisions, zero subtotals, rational recovery and requested output/replay included. A logarithmic or other precisely proved asymptotic improvement may also count at its actual component scope. [pcc:unverified]
- [ ] **Stronger conditional pipeline target:** if D=Theta(B^2), setup is O-tilde(D), matrix work is B^2 and the conventional uniform-target/full-independent-row model applies, establish theta<1/2 plus the remaining input-family and useful-rank assumptions before claiming that complete exponent target. This is not a requirement for recognizing every component improvement. [pcc:unverified]
- [ ] **Execution:** freeze the candidate source, independently check completeness and replay against the original arithmetic, and price target setup, unsuccessful queries, storage, certificate traffic and output. Repair the original root build through a separately reviewed preservation of both relevant parent implementations before quoting a full-root native pass.
- [ ] **Non-enumerative S5 kernel:** give a Dickson-depth cyclic-resultant, transfer, or straight-line recurrence that never instantiates ordered or unordered pair state; prove `o(n^2)` state and work (equivalently a fixed eventual doubling factor below four), and include exact zero decision, planted-witness recovery, and a checkable complete miss. [pcc:unverified]

## Next discriminating step

- **Proof obligation:** derive a non-enumerative Dickson-depth transfer recurrence for the target-specialized S5 cyclic resultant or norm. Give every intermediate dimension and an ordinary-field operation recurrence; merely naming another norm, quotient, or resultant does not bypass the proved `U(n)` explicit-state boundary. [pcc:unverified]
- **Controls:** retain the exact pair-spectrum scan, the fixed balanced-tree cancellation counterexample, the nonrational auxiliary ghost, and the F7 failure of automatic D2 folding. Include empty targets and repeated leaves, rather than only planted positive relations.
- **Execution limits:** continue written algebra and source review with the existing task resources. New native or performance work follows the repository's original-source, admission, artifact and budget rules; this record authorizes no extra spending or substitute benchmark.
- **Outcomes:** a fixed doubling factor below four for both state and work becomes a source-frozen candidate for cold, independent target processes. Saturation at four closes only the proposed transfer state. An inconclusive derivation remains a named gap. Infrastructure failure does not decide the mathematics.
- **Recheck trigger:** a new exact Dickson transfer identity, cyclic-resultant contraction lemma, reviewed root-source reconstruction, or restored supported execution access.

## Resolution and history

Unresolved. Core notes are pinned at d6e1d03aff64ff168bd1d1d565a08c8f5032ef62. The earlier PR added independent follow-up reviews and separated the component target from the stronger conditional complete-pipeline target. Publication of this record does not meet either algorithmic criterion. [pcc:unverified]

On 2026-12-03, PR #6698 added an exact obstruction for explicit
swap-invariant coordinates and unordered-factor enumeration. The result is
`EXPLICIT_INVARIANT_NORM_THETA2_STOP`; no target run was authorized. The
remaining lead is the non-enumerative Dickson transfer circuit specified
above, and `m=7` remains downstream of that S5 kernel. `[pcc:unverified]`

Later on 2026-12-03, PR #6721 tested two non-enumerative transfer classes.
Separated subresultant coefficient lifting has the exact optimistic work law
`W(n)=n^2`, hence `W(2n)=4W(n)`. Gatewise fusion of the four mixed Dickson
children in any four-dimensional unital split or extension algebra needs at
least four base products and four base scalars per arbitrary live value: fixing
one multiplication input to the unit gives the rank-four identity as a sum of
rank-one maps. The scoped results are `IMPLICIT_PRS_BASE4_STOP` and
`PACKED_TRANSFER_BASE4_STOP`; neither admits `m=7`. A future recheck requires a
global target-specialized S5 identity that contracts the circuit before the
four-child interface, not coefficient lifting, block projection, or conjugate
packing. `[pcc:unverified]`

On 2026-12-04, draft PR #6732 tested a global contraction before the
four-child gatewise interface.  After `x=z+z^-1`, the four complete S5 cyclic
coset translates have exact coefficient-span rank four for both public
targets.  Target-specific adjacent-exponent minors remain nonzero on every
root of `D_(2^k)` through `k=30`, certified by degree-at-most-eight gcd
recurrences and an independent 729-point interpolation verifier.  This yields
`GLOBAL_LINEAR_ORBIT_BASE4_STOP` for branch-separable linear orbit transfers
that apply the recursive resultant componentwise.  It is not a nonlinear
circuit lower bound.  The next recheck requires a nonlinear batched
cyclic-resultant invariant that computes a miss product and recoverable child
selector without preserving four polynomial channels; `m=7` remains gated.
`[pcc:unverified]`

Later on 2026-12-04, result PR #6834 moved the nonlinear norm into ordinary
S5 coordinates before Laurent lifting and translated the output to the actual
next-depth Dickson coordinates. This establishes a replayed component operation
advantage: 7,449,234 to 3,815,898 charged field products against the strongest
ordinary paired comparator, and 48.123270066x fewer than the Laurent fused
representation. The result is
`DICKSON_BASIS_STATE16_STOP_WITH_COMPONENT_ADVANTAGE`. It does not resolve this
problem: materialized widths still have asymptotic factor 16, the scalar norm
does not recover a zero child, and `m=7` remains gated. The next recheck requires
an implicit ordinary/Dickson circuit whose worst-case work and state both grow
by one fixed factor below four and which includes an exact selector.
`[pcc:unverified]`
