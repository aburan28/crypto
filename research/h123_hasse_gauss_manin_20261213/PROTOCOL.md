# H123 target-tethered Hasse-deformation jet protocol

Protocol ID: `H123-TARGET-TETHERED-HASSE-JETS-001`

Status: frozen before structural panel selection, candidate implementation or
scalar-labelled evaluation. [pcc:unverified]

## Algebraic object and exact convention

For each locked odd prime `p`, put `n=(p-1)/2` and compute

```text
H(A,B) = coefficient of X^(p-1) in (X^3+A*X+B)^n over F_p.
```

For public affine `Q=(x,y)`, compute the coefficient vector in `u` of

```text
J_Q(u) = H(A+u*y, B-u*x*y).
```

The producer must obtain this vector by exact bivariate coefficient dynamic
programming, not finite differences divided by factorials. Report `h_1`,
`h_2`, and `h_3`, treating absent degrees as zero. Independently check the
coefficient formula by evaluating `J_Q(u)` for every `u in F_p` and comparing
with a direct univariate Hasse computation on every target.

Because `J_(-Q)(u)=J_Q(-u)`, require

```text
h_1(-Q)=-h_1(Q), h_2(-Q)=h_2(Q), h_3(-Q)=-h_3(Q).
```

The primary arm is `h_1`; `h_3` is a separately frozen secondary candidate,
not a replacement chosen after seeing `h_1`. A candidate abstains when its
jet is zero. Otherwise its bit is zero for a quadratic residue and one for a
nonresidue. Every panel prime is `3 mod 4`, so the bit complements on a
negation pair. Score both global polarities on covered targets, breaking ties
in favor of polarity zero.

## Structural panel selection

After this protocol merges, a native Rust selector scans primes in increasing
order from 71 through 251 with `p=3 mod 4`, and short Weierstrass coefficients
`1 <= A,B < p` in lexicographic order. It may use only nonsingularity, point
count, primality of the group order, trace, `j`, generator coordinates and
the following separation rules:

- select the first six curves with prime order `r`, `r != p`, and distinct
  `p`, `r`, trace and `j`;
- choose the least affine point as generator and check `[r]G=O`;
- reject a curve sharing `(p,A,B,r,j)` with any H116--H122 locked panel.

The selector source is forbidden to contain the Hasse coefficient routine,
the deformation, candidate jets or scalar parity. Bind its output by SHA-256
before implementing the producer.

Every nonidentity `Q=[d]G`, `1 <= d < r`, is evaluated. The candidate receives
only `(p,A,B,r,G,x(Q),y(Q))`; `d` is retained in a scorer-only sidecar.

## Frozen controls

All arms retain their own score, coverage and 4,096-replicate calibration.

1. **Even-jet control:** `h_2`; it must be negation invariant and is expected
   not to decode odd scalar parity.
2. **x-direction control:** replace the tangent by
   `(delta A,delta B)=(x,-x^2)`. It also keeps `Q` on the fiber because
   `x*delta A+delta B=0`, but is negation invariant and is not the primary
   direction.
3. **Coordinate-isomorphism control:** apply
   `(x,y,A,B)->(lambda^2*x,lambda^3*y,lambda^4*A,lambda^6*B)` with `lambda=2`,
   rebuild every jet and require `h_j'=lambda^(-j)*h_j`. This follows by
   transforming the deformation parameter as `u'=lambda*u`: the Hasse
   invariant has weight `p-1`, hence is unchanged over `F_p`. Any mismatch
   invalidates the affected curve; the control never repairs a bit.
4. **Pair rotation:** rotate each curve's primary pair-bit vector by the
   frozen nonzero seed-derived offset and restore the negative complement.
5. **Rational zero:** a constant-zero descriptive arm.
6. **Planted scorer:** bit `d mod 2`; it must score every target and calibrate
   separately. It never enters the evaluator.

## Statistics and decision rule

The seed manifest is `seed-manifest.json`. For each of 4,096 null replicates,
derive one bit for every target pair and independently flip its orientation.
Recompute the arm's better-polarity match count on its fixed covered set. The
plus-one empirical value is `(1+exceedances)/4097`. Null streams are shared
across compatible arms but every arm is calibrated and serialized separately.

Report exactness on covered and all targets, coverage, polarity, per-curve
scores and null value. The primary and frozen secondary are reported without
selecting the better arm. No alternate jet order, tangent, character, zero
rule, curve subset or digit map may be fit.

- An exact all-target primary permits only a new recursive-recovery protocol.
- A nonexact primary is retained. The third jet is still reported under its
  independent frozen status and does not replace it.
- Any panel, direct-evaluation, negation, planted, isomorphism, replay or
  mutation failure invalidates the affected run.

## Costs and verification

Partition exact counts into:

1. curve setup and target enumeration;
2. cold coordinate-only primary query, including bivariate Hasse expansion;
3. secondary/control queries;
4. null statistics;
5. independent verification.

Count base-field additions, multiplications, inversions, exponent bits,
polynomial coefficient additions/multiplications, point additions/doublings,
Legendre calls, seed derivations and label comparisons. Report cold one-target
cost with setup and genuinely amortized lookup separately. Diagnostic wall,
CPU and peak RSS are retained but are not a speed comparison.

Two producer executions and two verifier executions must agree byte for byte
on canonical result, row and seed outputs. The verifier uses a different loop
nesting for the Hasse coefficient and reconstructs targets by repeated
addition. It binds every arm's rows, score, calibration and cost partition.
It must refuse mutations to a target coordinate, jet coefficient, bit,
negation pair, control score, null seed and phase cost.

The source-qualification workflow must compile and self-test every frozen
binary from its exact sparse checkout before the single scientific dispatch.
The run uses one EKS Spot worker, 2 vCPU, 4 GiB, 1,800 seconds, no scientific
retry and a USD 2 ceiling. Queue/build/transfer failures are retained under a
separate custody protocol and never converted into data.

## Formal and claim boundary

Lean works over a commutative ring with a polynomial `H(A,B)` and establishes that
substituting `(A+u*y,B-u*x*y)` at `-y` equals substitution at `-u`; coefficient
extraction then gives odd sign and even invariance. It does not formalize the
classical modular interpretation of `H`, a scalar decoder or a complexity
claim.

H123 is neither index calculus nor a complete ECDLP algorithm. The exhaustive
toy panel can falsify the frozen observable but cannot establish generic or
subexponential behavior. [pcc:unverified]
