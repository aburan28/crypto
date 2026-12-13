# Closure protocol for pencil-discriminant smoothness

**Status**: designed, not run; `[pcc:unverified]`.

## Question

Can point-selected pencil discriminants and their shared factors recover exact
factor-base relations more cheaply than direct enumeration or Semaev/F4?

## Frozen inputs

1. Use public synthetic nets and curves at `p = 13, 31, 127` for exhaustive
   controls, then the known Mersenne primes `2^13-1`, `2^17-1`, `2^19-1` and
   `2^31-1` for growing-size comparisons.
2. Freeze the net basis, base points, target curve/fibre, factor base, pencil
   basis rule and all random streams under
   `SHA256("pencil-discriminant-20261210/<stream>/v1")`.
3. Targets enter solely by coordinates.  Record curve/subgroup/generator and all
   sign, base-locus and exceptional-chart conventions.  Fresh holdout streams
   are required after tuning.

## Arms

- **A — direct relation reference**: enumerate the same relation space and check
  every witness by curve arithmetic.
- **B — discriminant/gcd arm**: construct each point-selected pencil, compute its
  discriminant, compare shared factors and attempt relation recovery.
- **C — Semaev/F4 reference**: solve the same target-conditioned relation system
  with the incumbent exact solver.
- **D — discriminant-only diagnostic**: measure point separation and shared
  factors without claiming relation recovery.  This arm cannot close positive
  for the smoothness objective.

## Correctness gates

1. The net basis has the declared rank and the base points satisfy every general
   position condition used by the construction.
2. `D_Q` has the expected degree and its roots match independently constructed
   singular pencil members, with multiplicity.
3. A frozen basis change satisfies the `det(M)^12` covariance law.
4. A planted shared singular member is detected by gcd; a random-pencil null is
   measured separately.
5. Every claimed relation recovers actual points and passes exact curve/group
   arithmetic.  Every completed recovery checks `[k]G=Q` independently.

## Measurements

Record pencil construction, resultant/elimination work, discriminant degree and
coefficient sizes, gcd/factorization, point-spectrum collisions, candidate and
checked relations, independent rank, misses, recovery, verification, memory and
wall time.  Use the `w = 0, 0.1, 1` GAE band for unpriced native work.  Cold
one-target cost is primary; reusable net setup and multi-target amortization are
separate.

## Closure conditions

- **Positive**: shared factors recover exact relations with sufficient rank and
  fully charged candidate/reference cost is at most `0.90` on at least three
  consecutive development sizes and fresh holdouts.
- **Negative for this protocol**: shared factors have no relation inverse, the
  point-to-spectrum map is too collision-prone, or no arm costs less than the
  references beyond A/A.  This is not a universal nonexistence statement.
- **Obstructed**: discriminant construction, coefficient growth, gcd or recovery
  exceeds the incumbent before a complete comparison.
- **Inconclusive**: the planted shared-factor control fails, basis covariance
  fails, or the singular-member census is incomplete.

## Interpretation

A shared discriminant factor is geometric evidence only.  If it does not produce
an exact relation, record the negative result rather than relabelling it as
smoothness.  A positive component outcome needs a fresh full-pipeline protocol
before any matched-rho comparison.
