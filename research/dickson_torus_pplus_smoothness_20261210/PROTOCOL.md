# Protocol: Dickson/torus `p+1` smoothness controls

**Status**: designed, not run; `[pcc:unverified]`.  Historical reports and their
verdicts are untrusted inputs to be independently reproduced, never accepted as
correct by citation.

## Question

Does the Dickson trace representation supply a fully charged advantage for
prime-field ECDLP when `p+1` is smooth or has a large prime factor, rather than
merely restating Pohlig–Hellman or torus exponentiation?

## Frozen public fixtures

Use only synthetic short-Weierstrass fixtures constructed and checked by native
Rust.  For `p in {11,23,47,131,491}`, use `E: y^2=x^3+x` as the candidate
supersingular family, with `p=3 mod 4`.  The evaluator must independently compute
`#E(F_p)` and factor `p+1`, rather than trusting the expected value `p+1`.

- p=11, 23 and 47 are intended fully smooth applicability controls, admitted
  only after independent order and factorization checks.
- p=131 and p=491 are candidate large-prime-cofactor controls, admitted only if
  independent factorization confirms the intended structure; otherwise replace
  them before outcomes under a frozen amendment.
- Add three deterministically selected development sizes and one fresh holdout
  before any cost-ranking claim.  Freeze their curve, subgroup, generator,
  factorization, target and sign streams in the execution PR before outcomes.

Composite-order fixtures test algorithms only; they are not cryptographic
security models.  The evaluator must determine the finite abelian group
structure and generators rather than assume cyclicity.  A large-prime subgroup
fixture must name its exact prime `r` and cofactor `h=(p+1)/r`.

## Arms

1. **Direct-E Pohlig–Hellman.**  Solve on E using the recomputed group/subgroup
   factorization, with exact curve arithmetic.
2. **Explicit-torus transfer.**  Construct and certify MOV/Frey–Rück into
   `mu_r subset T_2(F_p)` where applicable; solve using explicit `F_(p^2)`
   arithmetic and Pohlig–Hellman on the recomputed torus factorization.
3. **Dickson trace transfer.**  Use the same certified map and subgroup, but
   represent torus powers by `D_n(x,1)`.  Track and resolve the inversion/sign
   ambiguity and verify the final exponent on E.
4. **Matched rho.**  Run on the same order-`r` subgroup and public target for any
   large-prime comparison.
5. **A/A and corruption controls.**  Repeat each reference against itself and
   reject a wrong curve order, wrong factor, off-torus element, flipped sign and
   incorrect final scalar.

Known-scalar target construction is fixture setup only and excluded from the
online interval.  The coordinate-only evaluator receives no scalar.

## Measurements

- Record curve order, trace, factorization, subgroup order and embedding degree.
- Check `z^(p+1)=1`, `D_n(z+z^(-1),1)=z^n+z^(-n)`, map homomorphism, target
  membership and final `[k]G=Q`.
- Charge curve/subgroup setup, integer factorization, pairing/map construction,
  transfer, every Pohlig–Hellman subgroup solve, Dickson recurrence, sign
  recovery, misses, verification and memory.
- Report field operations by type, curve/group operations, native table work and
  memory in separate counters.  Apply the `w=0,0.1,1` GAE band to unpriced native
  work.  Cold one-target counted cost is primary; wall time is secondary and
  requires the repository isolation and paired A/B rules.
- Compare identical targets and intervals.  Do not combine a fully smooth toy
  result with a large-prime result.

## Closure conditions

- **Positive for a new Dickson mechanism**: on valid large-prime subgroup
  fixtures, the Dickson arm recovers every scalar exactly and its fully charged
  cold candidate/reference ratio is at most `0.90` against the best of direct-E,
  explicit-torus and matched rho on three development sizes and the fresh
  holdout.  A fully smooth direct-PH success alone is an applicability control,
  not positive research closure.
- **Negative for this protocol**: direct PH already accounts for the entire
  fully smooth case; the large-prime case leaves the same order-`r` problem; or
  Dickson and explicit-torus arms have equivalent counted work with no gain
  beyond A/A.  This closes only the tested representation and transfer.
- **Obstructed**: factorization, pairing/map construction, torus arithmetic,
  sign recovery, memory or verification exceeds the named reference before a
  complete comparison.
- **Inconclusive**: curve-order/factorization controls fail, the map is not
  certified, sign recovery is incomplete, inputs are malformed or resource
  limits prevent the frozen comparison.

## Interpretation and stop rule

Stop after a closure condition is checked; do not tune seeds until a threshold
is crossed.  Preserve failed runs and timeouts.  A component arithmetic gain is
reported only at that component's scope.  Any complete ECDLP or matched-rho claim
requires independent replay and the repository validation/dashboard gates.
