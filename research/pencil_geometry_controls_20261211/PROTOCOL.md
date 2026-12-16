# Synthetic cubic pencil protocol

This scratch protocol records predictions before executing any cubic case.
The two fixtures are defined independently by different coefficient patterns.
They are deterministic and algebraically structured. The study supports
statements about those pencils, with no population estimate for generic nets.

| Fixture | Degree-three member with parameters `[s:t]` | Fields |
| --- | --- | --- |
| Diagonal | `s(X³−Z³)+t(Y³−Z³)` | 11, 13 |
| Hesse | `s(X³+Y³+Z³)−3tXYZ` | 5, 7 |

At each prime enumerate every point of the parameter line and every rational
point of the projective plane. Use `H(X,Y,Z)=(X,Y+X,Z)` for the ambient
coordinate arm and `M(u,v)=(u+v,v)` for the parameter arm. Include four
presentations for each member: original, ambient only, parameter only, and
both. Pair by geometric member through the known bijections. Use a first
nonzero coordinate equal to one as the canonical projective representative.
Allow a scalar when comparing polynomials after projective normalization.

## Frozen predictions and falsifiers

- The diagonal singular parameters are exactly the zeros of `st(s+t)`.
  Its base is the complete intersection `x³=y³=1` in the chart `Z=1`.
  The count of rational base points is `gcd(3,p−1)²`.
- The Hesse singular parameters are exactly the zeros of `s(s³−t³)`.
  Its base consists of three disjoint sets on the three coordinate lines.
  Each set consists of the three geometric roots of the sum of the two
  remaining cubes. The rational count is `3 gcd(3,p−1)`.
- Each base is geometrically reduced of length nine. The two ideals of
  each base presentation have the same degree-by-degree quotient dimensions
  `1,3,6,8,9,9,…`. The fibers have homogeneous quotient dimensions
  `1,3,6,9,12,15,…`. Check degrees zero through six by exact modular rank.
- For lexicographic order `x>y` in the chart `Z=1`, the diagonal
  pencil's generic leading monomial is `x³`. Its exceptional geometric
  member moves from `s=0` to `s+t=0`, where the leading monomials
  are `y³` and `x²y` in the respective presentations.
- For the Hesse pencil the generic leading monomial is `x³` in both
  ambient frames. The exceptional geometric member remains `s=0`,
  where its leading monomial changes from `xy` to `x²`. Parameter
  re-basing only relabels these observations after matching by `M`.

A discrepancy in the incidence sets after transport, the predicted singular
parameters, the quotient dimensions, or the leading monomials fails the
corresponding check. Report the exact counterexample with no automatic
substitution of another field or fixture. At these primes every singular
geometric member with rational parameter has a rational singular point,
but Hesse singular point sets can also contain nonrational points. The
algebraic gradient argument establishes the geometric discriminant sets
independently of rational point enumeration.

## Scope and cost ledger

The measured task is to construct all canonical members and produce
rational base and singular-point incidence, a lex leading-term profile,
and the stated Hilbert dimensions. Start both arms with the same old basis
and the same old-frame projective inputs. Count field additions and
subtractions, multiplications, and inversions in separate columns for
frame conversion and normalization, member construction, incidence and
leading-term computations, Hilbert ranks, and output verification. Charge
all attempted evaluations, including points that fail membership. Reuse
preprocessing only within one arm and report that setup in full. Record
field-zero tests separately if sparsity skips arithmetic. Keep enumeration,
integer bookkeeping, and file I/O outside the field-operation total and
state that scope alongside the results. Report per-fixture raw totals and
retain failed checks. A repeated run establishes deterministic reproducibility.

## Proof of covariance

Let `S=k[X,Y,Z]`, write the pencil generators as a row `B=(F,G)`, and
let `H` and `M` be invertible in the point and parameter spaces. The
transformed polynomial at new parameter `v` is `(B(Mv))∘H`. The chain
rule transports the projective singular subscheme under `H⁻¹`, since
the gradient equations transform by the invertible matrix `Hᵀ` and the
equation itself pulls back. This also works when the characteristic divides
the degree because the polynomial equation is retained. The discriminant
locus in parameter space is the inverse image under `M` of the
original locus. At the incidence-scheme level this follows by applying
the same coordinate isomorphism before projecting to the parameter line.

Invertible linear combinations of generators preserve their ideal.
The transformed base ideal is therefore `H*(F,G)`, and the transformed
member ideal is the pullback of the corresponding member ideal.
A graded automorphism gives a graded isomorphism of their quotient rings.
Taking dimensions of each graded component proves Hilbert-function
invariance, including after extension of the base field.

For the diagonal pencil the gradient is diagonal in `X²,Y²,Z²` with
coefficients proportional to `s,t,−(s+t)`. Each discriminant member
has an axis-point singularity. For the Hesse pencil with `s≠0`,
a singular point cannot have a zero coordinate. Multiplying the three
gradient equations gives `s³=t³`. Conversely, when `s³=t³`,
the point `[1:1:s/t]` satisfies those equations. At `s=0`,
the three coordinate lines give the remaining singular fiber. Base
reducedness follows from the simple cubic roots and the chart equations
above. The regular sequence of two cubics gives the base Hilbert series
`(1−z³)²/(1−z)³`, and a nonzero cubic gives the fiber series
`(1−z³)/(1−z)³`. The affine ideals are principal, so their initial
ideals are generated by the leading term of the defining polynomial.
