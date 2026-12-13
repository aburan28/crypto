# LEAD-SMOOTH-split-cubic-coefficients

## Lead record

- **Family**: relation representation / coefficient-space solving.
- **Disposition**: `designed, not run`; high risk; novelty-unverified;
  `[pcc:unverified]`.
- **Title**: Split-cubic compatibility as a line-relation smoothness test.

## Mechanism

For `L_(lambda,mu): y = lambda x + mu`, substitution into
`y^2 = x^3 + a x + b` gives

```text
F(X) = X^3 - lambda^2 X^2 + (a - 2 lambda mu) X + b - mu^2.
```

A split cubic with roots in the factor-base x-set yields three exact point
witnesses on one line.  The symmetric compatibility identity derived in
`MATHEMATICS.md` is

```text
(a - e_2)^2 = 4 e_1 (b + e_3).
```

The hypothesis is that solving or tabulating in `(lambda,mu)` space exposes
smooth relations more cheaply than direct Semaev elimination.

## Frozen experiment

1. Freeze identical curves, factor bases, signs and targets for three arms:
   Semaev elimination, direct line enumeration, and coefficient-space solving.
2. Verify the compatibility identity on random exact triples before the main
   comparison, including the constant-term sign `-e_3 = b-mu^2`.  Include
   vertical lines and repeated roots as explicit charts or exclusions.
3. For each arm, record split-line yield, independent relation rank, misses and
   all setup/query/recovery work.  Recompute every root, y-sign and group sum.
4. Test structured line families and coefficient tables only when their build
   cost is included.  Compare cold one-target cost first and amortized table
   reuse separately.
5. Controls: a planted split cubic, a random-coefficient cubic, and an A/A
   direct-enumeration run.

## Decision conditions

- **Positive**: all arms agree on exact relations, split yield and rank are
  sufficient, and fully charged `C/R <= 0.90` on the required panel and
  holdouts.
- **Negative for this protocol**: compatibility solving is equivalent at no
  lower cost, or split yield/rank is inadequate across the panel.
- **Obstructed**: line enumeration, table memory or coefficient recovery
  dominates despite correct identities.
- **Inconclusive**: the planted split control fails or repeated-root/chart
  handling makes the comparison incomplete.

## Boundary

The split-cubic identity is elementary enabling mathematics, not by itself a
new ECDLP method.  A relation table is charged as generic decomposition unless
its construction uses a separately demonstrated algebraic mechanism.
