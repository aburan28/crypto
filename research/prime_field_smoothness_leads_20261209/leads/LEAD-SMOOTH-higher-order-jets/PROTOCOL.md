# LEAD-SMOOTH-higher-order-jets

## Lead record

- **Family**: local representation / truncated algebraic dynamics.
- **Disposition**: `designed, not run`; very high risk; novelty-unverified;
  `[pcc:unverified]`.
- **Title**: Higher-order jet strata for relation selection and solving.

## Mechanism

At `P=(u,v)`, expand the curve in `t=x-u` as
`y=v+c_1t+c_2t^2+c_3t^3+O(t^4)`.  The exact coefficients are

```text
c_1 = (3u^2+a)/(2v),
c_2 = (3u-c_1^2)/(2v),
c_3 = (1-2c_1c_2)/(2v).
```

A low-degree relation among these jet coordinates could define a smooth stratum.
The hypothesis requires more than such a selector: the group law truncated
through order three must yield a cheaper exact relation system.

This uses no anomalous subgroup, multiplication by `p`, or deformation
logarithm; it is distinct from the existing anomalous tangent readout.

## Frozen experiment

1. Implement local addition in the truncated ring through order three.  Define
   chart changes for `v=0`, vertical tangents, inverses and the identity.
2. Check truncated associativity and every recovered relation against the
   ordinary curve law on all small control points before solving.
3. Freeze candidate low-degree jet predicates and compare jet and affine systems
   on identical present/absent relations.  Measure support, rank, solving degree,
   selector density and exact root recovery.
4. Charge series arithmetic, chart changes, predicate construction, solving,
   lifting back to points and final curve checks.
5. Controls: a planted jet identity, random jet coordinates, and an A/A affine
   chord solve.

## Decision conditions

- **Positive**: all chart controls pass, the jet system recovers exact relations,
  and fully charged `C/R <= 0.90` on the required development and holdout sizes.
- **Negative for this protocol**: the truncated system is equivalent at no lower
  cost or no useful smooth stratum appears.
- **Obstructed**: series arithmetic, exceptional charts or lifting back to
  points dominate the incumbent.
- **Inconclusive**: the planted jet identity or any chart correctness control
  fails.

## Boundary

Local Taylor coefficients are not a group homomorphism and do not directly
reveal scalars.  A positive result needs an exact relation and cheaper complete
decomposition, not a cosmetic local expansion.
