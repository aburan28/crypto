# Protocol 015: elliptic-quintic Cremona pair code

Frozen: 2026-11-30, after merged Protocol-014 result PR #6082 and before
implementation, panel evaluation, interpolation output, or candidate cost
output. All claims remain `[pcc:unverified]`.

Protocol ID: `PRIMEFIELD-IC-ELLIPTIC-NORMAL-CREMONA-PAIR-CODE-015`

## Question

Can the elliptic-normal-quintic ideal contract every selected secant pair to
a projective code from which the exact pair sum is recovered by a fixed
degree-two map? If so, can a target-complement hash built from those codes
replace Protocol 014's symbolic degree-`Theta(n)` polynomial/gcd construction
at lower complete field-operation cost, and how does it compare with the
matched direct pair-sum control?

This is a representation and batching experiment. It does not assume that a
different representation changes the generic quadratic pair count.

## Candidate algebra frozen before output

For the short Weierstrass curve

```text
E: y^2 = x^3 + a*x + b
```

use the complete `L(5O)` embedding

```text
phi(x,y) = [z0:z1:z2:z3:z4] = [1:x:y:x^2:x*y].
```

Its five quadratic relations are

```text
q0 = z1^2 - z0*z3
q1 = z1*z2 - z0*z4
q2 = z2^2 - z1*z3 - a*z0*z1 - b*z0^2
q3 = z2*z3 - z1*z4
q4 = z2*z4 - z3^2 - a*z0*z3 - b*z0*z1.
```

Let `B_i(U,V)=q_i(U+V)-q_i(U)-q_i(V)` be the polar form. For distinct
factor-base abscissas, define the Cremona secant code

```text
c(P,Q) = [B_0(phi(P),phi(Q)):...:B_4(phi(P),phi(Q))].
```

Because every `q_i` vanishes at both endpoints,

```text
q_i(s*phi(P)+t*phi(Q)) = s*t*B_i(phi(P),phi(Q)).
```

Thus all non-endpoint points of the projective secant line have the same
quadro-cubic Cremona image. The candidate must verify this identity on every
constructed pair and on deterministic projective `(s,t)` controls.

Writing `P=(x,y)`, `Q=(u,v)`, `d=x-u`, and `e=v-y`, the first four polar
coordinates satisfy the cleared identities

```text
c0 = -d^2
c1 = d*e
c2 = -e^2 + d^2*(x+u)
c3 = d*(x*v-u*y).
```

On the curve these agree exactly with the five-quadric polarization above.
The frozen projective sum map is

```text
Sigma(c) = [X:Y:Z]
         = [c0*c2 : c0*c3-c1*c2 : c0^2].
```

For `x != u`, `Z != 0`, and `Sigma(c(P,Q))` must equal the standard signed
elliptic sum `P+Q` in projective Weierstrass coordinates. No fitted
coefficient is permitted in this candidate map.

## Candidate target-complement table

For each frozen cell, enumerate unordered distinct-label factor-base pairs in
lexicographic order. Construct `c(P,Q)`, evaluate `Sigma(c)`, batch-normalize
the finite projective sums with one inversion per nonempty batch, and store
the exact signed affine sum as a hash key. Probe the same table at `T-S` for
each stored sum `S`, require four distinct labels, canonicalize the subset,
and replay the four signed points on `E`.

The candidate may use standard batch inversion and projective translation by
the fixed target, but it may not call the direct `P+Q` group operation while
constructing its pair table. Direct group addition is reserved for replay and
the matched control.

## Literature and closure boundary

The shared research-KB wrapper was present but had no executable
(`RESEARCH_KB_BIN` unset). The fallback review used:

- Semaev, *Summation polynomials and the discrete logarithm problem on
  elliptic curves*, ePrint 2004/031, especially Theorem 1 and its recursive
  resultant: <https://eprint.iacr.org/2004/031>;
- Kohel, *Addition law structure of elliptic curves*, for addition morphisms,
  projective embeddings and exceptional divisors:
  <https://www.i2m.univ-amu.fr/perso/david.kohel/pub/ec_group_law.pdf>;
- Fisher's elliptic-normal-quintic/Pfaffian geometry as summarized and used in
  Polishchuk, *Feigin--Odesskii brackets, syzygies, and Cremona
  transformations*, arXiv:2204.09152:
  <https://arxiv.org/abs/2204.09152>;
- Bhargava--Ghosh--Guo--Kumar--Umans, *Fast Multivariate Multipoint
  Evaluation Over All Finite Fields*, arXiv:2205.00342:
  <https://arxiv.org/abs/2205.00342>;
- repository Protocols 006 and 011--014 and
  `docs/ic/ECDLP_RESEARCH_TECHNIQUES.md`.

The rejected addition-map pushforward norm is not a distinct lead: eliminating
an intermediate pair-sum coordinate is Semaev's recursive resultant in this
setting. Protocol 006 already owns the global normalized-section remainder
ideal. Protocol 015 instead tests an explicit Cremona contraction and a fixed
degree-two pair-sum map. Pfaffian quadrics, secant contractions, addition
formulas, batch inversion and hash joins are classical ingredients. The exact
composition is a new experiment in this chain, not a novelty or priority
claim; the search is not an absence proof.

## Frozen panel

Reuse exactly the 22 Protocol-014 cells, targets, signed factor bases,
fresh/planted arms, order, and direct witness truth. No fixture, target,
exception or seed may be replaced.

## Controls

1. **Direct pair sums:** build the identical unordered pair table with the
   standard group law and price its field additions, multiplications and
   inversions under the same batch-normalization policy.
2. **Protocol 014:** independently reconstruct or import its pair-pencil,
   polynomial/gcd, tested-root, witness and charged-operation counts, bound to
   the merged evidence hash.
3. **Protocol 013:** independently reconstruct its exact triple-completion
   witness set and charged-operation counts.
4. **Degree search:** using a deterministic 2/3 calibration and 1/3 holdout
   split of all eligible curve pairs, test homogeneous projective maps from
   code to pair sum in degrees one and two. Degree one must be reported even
   if it fits; degree two must rediscover a scalar multiple of the frozen
   `Sigma` modulo forms vanishing on the code surface and pass every holdout.
   The fitted map never replaces the frozen candidate.
5. **Random-output control:** deterministically permute the desired pair sums
   within calibration and holdout strata and run the identical degree-one and
   degree-two linear systems. Report kernel dimensions and holdout matches.
6. **Ideal-basis control:** apply a deterministic invertible `5x5` change of
   basis to the quadrics and codes, transform back by its exact inverse, and
   require identical sums and witnesses.
7. **Nonideal-quadratic control:** replace the five ideal quadrics by seeded
   dense quadrics with matched coefficient count. Report endpoint vanishing
   and secant-contraction failures; no fitting is permitted.
8. **Wrong target:** probe complements against `-T` and report exact replays
   to `T` without fitting.
9. **Synthetic edge cases:** include a vertical pair, a repeated point
   (outside candidate eligibility), a secant with one zero polar coordinate,
   an infinity output, a singular cubic rejected at setup, and a projective
   rescaling of both endpoints.

## Measurements and accounting

Record, per cell and in aggregate:

- eligible pairs, pair-code collisions, endpoint and secant-contraction
  checks, zero codes, `Z=0` outputs, batch sizes and inversions;
- candidate field additions, multiplications and inversions, split into code,
  `Sigma`, normalization, fixed-target complement, hashing and replay;
- direct-control field operations in the same categories, plus group
  additions;
- hash probes, collision buckets, distinct-label candidates, replay trials,
  duplicates, exact witnesses and canonical witness hashes;
- degree-one/two monomial counts, matrix rows, ranks, nullities, calibration
  matches, holdout matches and random-control matches;
- transformed-basis, nonideal, wrong-target and synthetic-control outcomes;
- Protocol-013 and Protocol-014 bound counts and evidence digests.

Wall time is diagnostic only. Run the producer twice and require byte identity.
A separately structured verifier must rebuild the curve, quadrics, polar
codes, sum map, direct truth, controls, operation ledger and decision without
importing producer code. It must reject mutations to one curve coefficient,
one quadric coefficient, one polar coordinate, one `Sigma` coordinate, the
basis-change inverse, one target, one witness hash, one operation count, the
Protocol-014 evidence digest, and the decision.

## Lean obligations

Lean must prove:

1. all five quadrics vanish on `[1,x,y,x^2,x*y]` for a point on `E`;
2. the homogeneous quadratic polarization/secant-contraction identity;
3. the four cleared polar-coordinate formulas above; and
4. the cleared projective `Sigma(c(P,Q)) = P+Q` identities for `x != u`.

Lean does not formalize hash-table enumeration, the empirical panel, field
operation counters, interpolation matrices, or asymptotic complexity.

## Frozen decision

Any source, custody, A/A, exact-set, contraction, direct-control,
Protocol-013/014 binding, transformed-basis, synthetic, verifier, mutation or
Lean failure gives `INVALID_EXPERIMENT`.

If the candidate recovers the exact witness set in all cells:

- return `CREMONA_CODE_PAIR_ADVANCE` only if its complete charged pair-table
  field operations are strictly below the matched direct pair-sum control in
  every OOS cell;
- otherwise, if its complete charged operations are strictly below Protocol
  014 in every OOS cell, return
  `CREMONA_CODE_REPLACES_SYMBOLIC_PENCILS_BUT_GENERIC_DOMINATED`;
- otherwise return `CREMONA_CODE_NO_COMPONENT_ADVANCE`.

Degree-search and random-control outcomes are reported without changing these
thresholds. No replacement formula, degree, fixture, or exception may be fit
after panel output.

## Claim boundary

Even a positive component outcome still enumerates `Theta(B^2)` pairs and
uses a generic hash join. It would establish only the measured representation
cost on this finite panel. It would not establish a non-generic relation
oracle, subquadratic or subexponential algorithm, relation-rank advantage,
scalar decoder, complete ECDLP algorithm, novelty, or speedup over Pollard rho.
