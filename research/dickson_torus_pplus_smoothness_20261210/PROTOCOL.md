# Protocol: Dickson/norm-one-torus factor-base smoothness

**Status**: designed, not run; `[pcc:unverified]`.  Historical reports and their
verdicts are untrusted inputs to be independently reproduced, never accepted as
correct by citation.  Group-order smoothness, Pohlig–Hellman and pairing transfers
are outside scope.

## Question

Does a norm-one-torus/Dickson factor base supply a cheaper exact decomposition
section than an equal-cardinality ordinary base, either through relation density,
a binomial-specialized eliminator, or exact orbit/displacement compression?

## Frozen public fixtures

Use public synthetic nonsingular short-Weierstrass curves over

```text
smoke:       p=127,      seed=20261230
development: p=8191,     seed=20261231
development: p=131071,   seed=20261232
development: p=524287,   seed=20261233
holdout:     p=2147483647, seed=20261234
```

For these Mersenne primes, `p+1` is a power of two.  This is a deliberately
special family and not a generic prime-field coverage claim.  Native code must
compute and verify each curve, group/subgroup, generator and base rather than
trust fixture names.

For `n in {1,2,4,8,...}` used by a cell, certify `4n | p+1` and
`gcd(2n,p)=1` before treating `z^(2n)+1=0` as a complete split torus root grid.
Record root counts and inversion orbits independently.  Select curve points from
traces `x=z+z^(-1)` by exact on-curve membership and a frozen sign rule; report
how many traces are rejected.  Compare against an ordinary base with exactly the
same signed-point cardinality.

Use arity `m=3` for smoke controls and `m=5` for the main comparison.  Freeze
curve, base, target, root-order, sign, solver and holdout streams before outcomes.
Targets enter solely by coordinates; known-scalar fixture construction is
excluded from the online interval.

## Arms

1. **Ordinary-base reference.**  Direct enumeration and the incumbent exact
   Semaev solver on the same relation space and target set.
2. **Torus-base control.**  The identical solver on the equal-cardinality
   Dickson/trace base.  This isolates relation density and base-equation effects.
3. **Binomial-specialized eliminator.**  Substitute `x_i=z_i+z_i^(-1)` into the
   same Semaev system and use the certified conditions `z_i^(2n)+1=0`.  Compute a
   special resultant/subresultant without enumerating the root grid.  A nonzero
   output must be a complete finite miss; a zero must descend to an exact tuple.
4. **Orbit/displacement variant.**  Apply inversion, pair-swap and any proposed
   Toeplitz/Hankel/displacement generator compression to arm 3.  Measure the
   exact retained width, work recurrence, witness state and recovery cost.
5. **A/A and corruption controls.**  Repeat each reference against itself;
   include planted present and absent relations, an off-torus element, a wrong
   point sign, a corrupted polynomial coefficient and a corrupted matrix entry.

Historical implementations may be used only after independent source review and
output reconstruction.  Their reported verdicts are not imported.

## Correctness gates

1. Curve, subgroup, generator, base cardinality and target membership are exact.
2. Torus root count, `z^(p+1)=1`, the Dickson identity and every inversion orbit
   are independently checked.
3. Ordinary and torus arms define the same arity and admissible relation space.
4. Every returned tuple has the declared signs and satisfies the exact curve sum.
5. Every claimed finite miss is refuted by direct enumeration on smoke fixtures.
6. Special-resultant and displacement outputs agree with the ordinary algebraic
   reference on every completed cell, including exceptional charts and degree
   drops.
7. Every completed DLP follow-up checks `[k]G=Q`; component experiments do not
   imply such a recovery.

## Measurements

- Checked targets, present/absent relations, exact witnesses, independent
  relation rank and trivial/duplicate exclusions.
- Polynomial degrees, Laurent support, matrix dimensions/rank, displacement
  generator count, orbit counts and retained witness state.
- Setup, elimination, root/gcd recovery, sign/lift resolution, misses,
  verification and memory.  Report field/group/native-table operations in
  separate counters and apply the `w=0,0.1,1` GAE band to unpriced native work.
- Cold one-target counted cost is primary.  Wall time is secondary and requires
  the repository isolation and paired A/B rules.  Cross-target amortization is a
  separate row with its target count.

## Closure conditions

All experimental verdicts are scoped to the frozen fixtures, implementation and
cost model.

- **Positive, scoped**: a torus arm supplies exact nontrivial relations or finite
  misses with sufficient measured rank, and fully charged cold `C/R <= 0.90`
  against the best ordinary-base reference on all three development sizes and
  the fresh holdout.  A selector, support plot or valid Dickson identity alone is
  not positive.
- **Negative, scoped**: the torus base gives no useful rank/yield change; the
  special eliminator or compression gives no gain beyond A/A; or its
  already-charged partial cost exceeds the complete reference.  The latter is a
  negative comparison, not an obstruction.
- **Obstructed**: a required exact component—such as witness descent, finite-miss
  certification, sign/lift recovery or a valid displacement recurrence—is
  missing, so no admissible candidate can be formed.  Name the missing component
  and its acceptance criterion.
- **Inconclusive**: correctness controls fail, encodings are inequivalent,
  coverage is insufficient or resource limits prevent the frozen comparison.
  Resource exhaustion is not nonexistence.

## Stop and interpretation rules

Stop after a closure condition is checked; do not tune seeds until a threshold
is crossed.  Preserve failed trials and timeouts.  A component arithmetic or
elimination gain stays at component scope.  Any complete ECDLP or matched-rho
claim requires a fresh full-pipeline protocol, independent replay and the
repository validation/dashboard gates.
