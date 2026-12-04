# First special resultant: Dickson displacement and pair channel

## Result

The frozen `z3=2` screen returns `DICKSON_DISPLACEMENT_STOP` for the five
specified operators. For both public Prime31 targets, the coefficient matrix
of this slice in the symmetric Dickson basis has full rank 17, 33, 65 at
`n=1,2,4`. Every one of the four unit-shift displacements and the
multiplication-by-`x` displacement has that same full rank at each depth.
[pcc:unverified]

| `n` | `M=2n` | Dickson slice matrix and rank | each of five displacement ranks | samples per target |
| ---: | ---: | ---: | ---: | ---: |
| 1 | 2 | 17 x 17, rank 17 | 17 | 1,089 |
| 2 | 4 | 33 x 33, rank 33 | 33 | 4,225 |
| 4 | 8 | 65 x 65, rank 65 | 65 | 16,641 |

This matrix splits `z1|z2` with `z3` fixed. It tests the five operators,
**not** preservation of the original rank-15 channel, whose partition is
`(z1,z2)|(z3,z4)`. The ranks are exact finite-field results at three depths;
they are not an asymptotic lower bound. [pcc:unverified]

## Correct pair-channel control

A prospective protocol addendum tested the correct partition before its
source was changed or run. At each depth, the program rebuilt the first
resultant at 32 public `(z1,z2)` samples and 32 public `z3` samples. The
resulting evaluation matrix has rows indexed by `(z1,z2)` and columns by
`z3`, so its rank is a lower bound on separable coefficient rank across the
original pair channel.

| `n` | 32 x 32 cross-pair rank, `G` | 32 x 32 cross-pair rank, `[17]G` | independently checked Sylvester cells per target |
| ---: | ---: | ---: | ---: |
| 1 | 17 | 17 | 8 |
| 2 | 32 | 32 | 8 |
| 4 | 32 | 32 | 8 |

Thus a literal rank-15 separable representation of this first resultant
across `(z1,z2)|z3` is impossible for either target at these depths: even
the `n=1` evaluation matrix has rank 17. At `n=2,4`, the 32-sample cap means
only a rank lower bound of 32 for the full coefficient matrix. This does not
rule out a different compact operator, a nonlinear circuit, or a
subquadratic second elimination. [pcc:unverified]

## Exactness and charged work

The addendum source was frozen and hashed before execution at commit
`7b8c741dd7`; the initial fixed-slice source was frozen at `cd7be69f7d`.
Each target process loaded only its predecessor #5304 canonical map, with
83,521 Laurent coefficients and `seed_manifest=null`. It recomputed the
binomial quotient determinant on a `(16M+1)^2` scalar interpolation grid,
constructed the Laurent coefficient matrix, and extracted the Dickson matrix
`B[i,j]=A[8M+i,8M+j]`. The cross-pair control added 1,024 scalar resultant
samples per target and depth. In total each target was charged for 25,027
scalar resultants across the three depths. This is a diagnostic screen, not a
subquadratic zero-query implementation. No torus root grid or pair list was
built; no evaluated state was shared across targets.

Every Laurent coefficient was reconstructed from `B` and checked. For each
target and depth, 16 off-grid Dickson expansion evaluations matched the
interpolated Laurent polynomial, quotient determinant and separately coded
Sylvester determinant. All eight designated cross-pair cells matched the
independent Sylvester determinant. Direct coefficient inversion and pair swap
checks passed. The source and retained output SHA-256 lists are in
`SOURCE_SHA256SUMS` and `evidence-local/SHA256SUMS`. Rust 1.100.0 release
build and both runs passed. [pcc:unverified]

## Interpretation

The first resultant has only linear degree in each retained variable, but
the input's literal rank-15 separable channel does not persist across the
correct pair partition for these tested targets. The natural Dickson basis
removes inversion duplication in the fixed slice; it still leaves full rank
under the five tested displacement operators. The next algorithmic lead
would need a different operator or a direct second-elimination recurrence
with exact zero-query witness or finite miss and fully charged one-target
cost. No speedup, PCC claim, or universal lower bound follows from this
screen. [pcc:unverified]
