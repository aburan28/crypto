# LEAD-SMOOTH-dual-tangent-selector

## Lead record

- **Family**: representation-changing algebraic selector.
- **Disposition**: `designed, not run`; high risk; novelty-unverified;
  `[pcc:unverified]`.
- **Title**: Dual-tangent pencils as a candidate smoothness selector.

## Mechanism

Use `D(P) = (lambda(P),mu(P))`, the slope/intercept of the tangent line, as the
point representation.  A fixed dual point `(xi,eta)` selects points whose
tangent lines pass through it.  `MATHEMATICS.md` derives the selector

```text
2v(v - eta) + (3u^2 + a)(xi - u) = 0.
```

The hypothesis is that this selector defines a useful smooth set and makes a
subsequent factor-base relation system cheaper.  Concurrency of tangent lines is
not the same as collinearity of points; no relation is inferred from the dual
condition alone.

## Frozen experiment

1. On the common curve panel, construct the dual selector for frozen
   `(xi,eta)` values.  Include projective handling of `v = 0` and record every
   excluded exceptional point.
2. Measure selector density and compare with random same-size subsets.  Form the
   combined selector-plus-relation system and the original Semaev system on
   identical factor bases and targets.
3. Compare monomial support, Macaulay ranks, solving degree, exact roots and
   checked relation yield.  Recover every relation by curve arithmetic.
4. Charge selector construction, denominator clearing, combined solving, misses,
   witness recovery and verification.  Report cold one-target and any reusable
   setup separately.
5. Controls: a planted concurrent-tangent triple, a random dual point, an A/A
   Semaev run, and a known collinear but nonconcurrent triple.

## Decision conditions

- **Positive**: the planted control is detected, the selector has useful
  density, exact relations are recovered, and fully charged `C/R <= 0.90` on
  the required development and holdout sizes.
- **Negative for this protocol**: concurrency gives no useful relation system,
  or the combined solve is no smaller than Semaev beyond A/A.
- **Obstructed**: projective exceptional handling or the combined solve exceeds
  the incumbent despite a valid selector.
- **Inconclusive**: the planted concurrency control fails or the two systems
  cannot be compared on identical inputs.

## Boundary

A new dual coordinate or selector density is not a cheap section.  Positive
closure requires actual decomposition witnesses and reduced total cost.
