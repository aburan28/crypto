# What survives a change of pencil representation

**Finding.** In an exhaustive test of 80 synthetic conic members, an invertible
coordinate change moved the exceptional parameters of a fixed lexicographic
Gröbner calculation. The singular members, base schemes, and Hilbert functions
were preserved. In the mixed pencil, both Gröbner-exceptional parameters were
smooth. This gives a counterexample to using an exceptional leading monomial
as evidence of intrinsic geometric simplification.

## Repository construction and prior evidence

The December 10 research directory in `isogeny-labs/crypto` gives a concrete
construction. Seven points imposing independent conditions determine a
three-dimensional space of plane cubics. Evaluation at an additional point
selects a two-dimensional subspace when the evaluation functional is nonzero.
Its projectivization is a pencil. [Pinned construction](https://github.com/isogeny-labs/crypto/blob/fe0b965ab521823a86797b07ba3d8fbdbe62e6b6/research/pencil_discriminant_20261210/README.md)

The recorded development run had nine gcd matches attributed to coordinates.
Two common-frame pairs produced four candidates and zero verified relations.
The holdout had no common-frame shared factor and was inconclusive. The
development replay reproduced the same source case. The report leaves the
single-target end-to-end claim open. These are results from the pinned
repository report. [Pinned results](https://github.com/isogeny-labs/crypto/blob/fe0b965ab521823a86797b07ba3d8fbdbe62e6b6/research/pencil_discriminant_20261210/RESULTS.md)

For a fixed discriminant polynomial and a column of parameters `u`, write an
ordered basis as a row `B`. Under the convention `B' = B M`, the member
`B' u` is `B (M u)`, so the discriminant in the new coordinates is exactly
`D'(u) = D(M u)`. This equality fixes both the direction of the substitution
and the polynomial normalization. An additional scalar is allowed when
comparing projective polynomial representatives. In a fixed cubic net, the
geometric comparison of two singular members uses their images in the
projective space of the full net.

## Synthetic controls

Work over a prime field of characteristic greater than three, with parameters
`[s:t]` in the projective line. Compare the original coordinates with the
pullback under `(X,Y,Z) → (X,Y+X,Z)`. This is an invertible projective map
that preserves the affine chart `Z=1`. The computation uses two different
pencils and matches each member with its own pullback at the same parameter.

| Pencil | Member | Singular parameters | Base scheme over the algebraic closure |
| --- | --- | --- | --- |
| Mixed | `s(XY−Z²)+t(X²−YZ)` | `s³=t³` | `[0:1:0]` and `[x:x²:1]` for `x³=1` |
| Diagonal | `s(X²−Z²)+t(Y²−Z²)` | `st(s+t)=0` | The four points `[±1:±1:1]` |

The determinants of the gradient matrices are `2(s³−t³)` and
`−8st(s+t)`, respectively. For a conic in odd characteristic, Euler's
identity makes each nonzero vector in the kernel a singular point of the
conic. In the mixed base, setting `Z=1` gives `y=x²` and `x³=1`, whose
roots are simple. At `[0:1:0]`, the `Y=1` equations are `x−z²=0`
and `x²−z=0`, with independent linear parts. The diagonal base is reduced
because `x²=1` and `y²=1` each have simple roots. In each case the two
quadrics form a complete intersection.

Every member is a nonzero quadratic hypersurface. Its homogeneous coordinate
ring has Hilbert function `2d+1` in degree `d≥0`, obtained by subtracting
the degree-`d−2` multiples of one quadric from the degree-`d` monomials.
The complete-intersection base has Hilbert series
`(1−z²)²/(1−z)³ = (1+z)²/(1−z)`, giving `1,3,4,4,…`. Thus the Hilbert
function of a member agrees across smooth and singular specializations.
The verifier independently checked these dimensions in degrees zero through
five by modular rank, for both representations.

## Exact finite-field results

| Prime | Mixed singular members | Mixed rational base points | Diagonal singular members | Diagonal rational base points |
| --- | ---: | ---: | ---: | ---: |
| 5 | 1/6 | 2 | 3/6 | 4 |
| 7 | 3/8 | 4 | 3/8 | 4 |
| 11 | 1/12 | 2 | 3/12 | 4 |
| 13 | 3/14 | 4 | 3/14 | 4 |

The mixed fractions equal `gcd(3,p−1)/(p+1)`, and the diagonal fractions
equal `3/(p+1)`. The mixed base has `1+gcd(3,p−1)` rational points.
The verifier enumerates every parameter and every projective point, checks
singular and base loci under the coordinate map, and checks the evaluation
identity pointwise. The four primes are four reductions of each of two
families. The shear is a paired control and a repeat of the same run is a
reproducibility check.

## Gröbner stability and arithmetic cost

In the affine chart with lexicographic order `x>y`, each member generates a
principal ideal, so the monic version of its generator is its reduced Gröbner
basis. The generic leading monomial is `x²` in both frames of both pencils.

| Pencil | Original exception | Exception after the shear |
| --- | --- | --- |
| Mixed | `[1:0]` gives `xy` and is smooth | `[1:−1]` gives `xy` and is smooth |
| Diagonal | `[0:1]` gives `y²` and is singular | `[1:−1]` gives `xy` and is singular |

For the mixed pencil consider evaluating the fixed smooth member `[1:0]`
at an input point supplied in the original coordinates. Direct expanded
evaluation of `xy−1` takes one field multiplication and one subtraction.
In the sheared frame, computing `y'=y−x` and then evaluating
`x²+xy'−1` in expanded form takes two multiplications, one addition, and
two subtractions including the coordinate conversion. Factoring the
sheared expression as `x(x+y')−1` yields a different operation count.
These exact counts are for stated evaluation formulas with coefficients
already fixed. They give a representation-dependent cost example and
supply no solver timing.

## Evidence required for a complexity claim

The control establishes a representation effect even among smooth members.
A change in solver behavior should be compared on paired equivalent
presentations of the same instance, with independent instances reserved
for confirmation. Exclude exceptional curves from the generic performance
claim using criteria fixed before measurement, and report the exclusions.
For the single-target comparison, charge setup and preprocessing to the
single target and include representation conversion, all attempts including
failures, downstream computation, and result verification. Use a matched
generic baseline and a common cost model, with memory and time limits
reported. A component count or a finite-size improvement alone leaves an
asymptotic complexity claim unresolved.

The historical conic checks used a standard-library Python script. The
repository-native [verifier](verify.rs) includes the same conic fixtures.
See the [execution and review](README.md#execution-and-review).
