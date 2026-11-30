# Complete-fiber degree-two census protocol

## Question and boundary

The frozen rational-point and same-image rational-conic schedules are closed.
This run changes the residual universe by factoring the **complete degree-six
fiber** of the retained quartic-to-P-192 map above each of the first 225
accepted target columns. It is a descriptive, costed base-expansion census.
It neither extends the old line schedule nor claims a relation, scalar recovery
or speedup. [pcc:unverified]

For a rational target `Q`, every degree-two closed place `Z` in its fiber has
two Frobenius conjugates and both map to `Q`. The executable prediction is

`Tr(B(Z)) = Q + Q = [2]Q`.

This deliberately expands the quartic place universe without adding a P-192
target column. A subsequent mixed rational/degree-two nonlinear schedule may
be frozen only after this census is known; it is not selected in this run.

## Prior work and sources checked

- Diem, *On the discrete logarithm problem in elliptic curves*,
  <https://doi.org/10.5802/jtnb.815>, for factor bases of closed points and
  relation collection on plane models.
- Gaudry, Thériault and Thomé, *A double large prime variation for small genus
  hyperelliptic index calculus*,
  <https://cacr.uwaterloo.ca/techreports/2004/corr2004-29.pdf>, for keeping
  large-prime/base expansion accounting separate from full relations.
- `research/nist_cover_three_tests_20261116/CLOSED_FIBER_PROTOCOL.md` and
  `closed_fibers.cpp`, for the complete degree-six resultant construction,
  denominator saturation and exact map/norm checks.
- `research/nist_cover_three_tests_20261116/closed_rank_20261127/REPORT.md`,
  `FIBRE_CONIC_PROTOCOL.md` and `FULL_FIBRE_CONIC_PROTOCOL.md`, for the closed
  225-column rational-fiber and same-image conic controls.
- `research/p192_quartic_transfer_scale_20261128/REPORT.md`, for the retained
  subgroup composition and exceptional-representation panel.

KB unavailable: `scripts/research-kb` exited 127 for each of the four required
mechanism, negative, application and adjacent-field queries because no KB
executable was available. The primary repository artifacts and papers above
are the fallback; no absence or novelty claim is inferred from the KB failure.

## Frozen universe

- Accepted input SHA-256:
  `2d774d5d1e6bfe68122e550daaf23f24d2630d007faaaf52cf520bbf46c74500`.
- Target order: `projected_base[0]` through `projected_base[224]`, once each.
- Pretty canonical prefix (`jq '.projected_base[:225]'`) SHA-256:
  `2324a62fa75f9c203c2ea06280bc85757f99c04ccc945dbb82220e49853ad93f`.
- Quartic model SHA-256:
  `38df7f8a2635de0d241fce94e3a9ba3060d04373cee48c8d4fd73e96229ea540`.
- Back map SHA-256:
  `72f2b79819fdb80adbf6bdd2536bec3f2906a84e629116009a24623fe8bef129`.
- No random seed, retry, positive quota or outcome-conditioned extension.

The retained rational-fiber archive contains 652 points over `O` and both
signs of the 225 columns: 304 map to stored `Q`, 346 to `-Q`, and 2 to `O`.
Accordingly, the 225 exact-`Q` degree-six fibers must have exactly 304 linear
factors. This is a frozen completeness control, not a new observation.

## Producer obligations

For every target, the producer must:

1. Check the P-192 equation and order-`r` subgroup.
2. Construct a monic, squarefree degree-six support by both coordinate
   resultants, saturate the map denominator, recover `Y`, and check the quartic
   and exact map equations.
3. Factor the support completely, replay the factor product and check each
   recorded factor irreducible with Frobenius tests.
4. For every quadratic factor, check orbit length two, evaluate the retained
   map at both conjugates, check both images equal `Q`, descend their trace,
   check it equals `[2]Q`, and check order `r`.
5. Record every fiber and factor, factor-pattern counts, degree-one and
   degree-two counts, saturation/split/resultant counters, and named stage
   costs. Measured costs stay in the stderr/cost receipts, outside the
   deterministic result.

## Independent checker obligations

The checker uses separate GMP polynomial operations, a pair representation of
the quadratic field and OpenSSL's `prime192v1` group. It must independently
check:

- all 225 source bindings, curve equations and order-`r` memberships;
- each complete degree-six coordinate algebra: quartic equation, exact map to
  `Q`, unit denominators and squarefreeness;
- every complete factor product and every irreducibility certificate;
- every quadratic orbit, both map images, recorded place key, trace descent,
  OpenSSL doubling equality and trace subgroup membership;
- all aggregate pattern/count claims and the 304-linear-factor control;
- mutations of a support, omitted fiber, split factor, trace and rational
  count are rejected.

## Stopping and outcomes

Process all 225 targets exactly once. Stop immediately on arithmetic, input,
custody, resource or replay failure. A correct result with zero quadratic
places is a valid bounded-negative census. A positive base expansion requires
at least one distinct quadratic place, but is not a relation result. In either
case, do not choose a nonlinear relation schedule from partial output.

The EKS Job is capped at 7,200 seconds, one pinned CPU and 1 GiB. Producer,
checker and replay also carry 7,200-second inner guards, but the aggregate Job
deadline is authoritative and can terminate a later stage.

## Requirement-to-evidence table

| Requirement | Evidence before dispatch | Evidence after dispatch |
|---|---|---|
| Frozen 225-column prefix | input hashes and `prefix.sha256` | unchanged-byte manifest |
| Complete quartic fibers | producer source and zero-source controls | all 225 recorded fibers |
| Nonrational degree-two places | factor/orbit code | recorded factors and pattern census |
| Independent trace check | pair-field/OpenSSL checker source | checker result and corruption controls |
| Complete costs | runner timing and stage receipt contract | build, producer, checker and replay costs |
| Reproducibility | deterministic payload contract | byte-identical replay and stage-name match |
| Relation yield/independence | not part of this census | remains open until a post-census schedule is frozen |
