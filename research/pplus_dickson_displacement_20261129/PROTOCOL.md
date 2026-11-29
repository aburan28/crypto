# Prospective protocol: Dickson-basis first-resultant displacement

Frozen 2026-11-29 UTC before source or execution. Draft PR #5552, stacked on
#5550. This is a public deterministic algebra screen, [pcc:unverified].

## Question and prior work

The exact `z3=2` slice of `R3=Res_z4(F_r,z4^(2n)+1)` had full monomial-shift
displacement ranks at `n=1,2,4` in #5550. Does the natural symmetric basis
`E0(z)=1`, `Ek(z)=z^k+z^-k=D_k(z+z^-1,1)` admit bounded displacement
rank for the same slice? The Dickson identity is sourced in #5304 to
Abhyankar--Cohen--Zieve, equation (1.6); the sparse-resultant degree and
Poisson caveats are sourced there to D'Andrea--Sombra. This screen makes no
literature-wide novelty claim. The repository KB was unavailable to #5304.

## Frozen method

Reuse the canonical maps of #5304, each target in a separate process, over
`Fp`, `p=2147483647`, at `z3=2`, `n=1,2,4`, `M=2n`. Recompute the full exact
Laurent coefficient matrix `A` of `R3` by the binomial quotient determinant
and interpolation specified in #5550, not by reading its result digests.
With `h=8M+1`, derive `B[i,j]=A[8M+i,8M+j]` for `0<=i,j<h`.
Reconstruct the full `A` from `B` using coordinate inversion and compare
every coefficient. Verify direct evaluation of the `E` expansion at 16
independent non-grid points against both the quotient determinant and a
separate Sylvester determinant. Confirm pair swap on all coefficients.

Measure exact ranks of `B`, its four zero-boundary unit-shift displacements
`B-ZBZ^T`, `B-Z^TBZ`, `B-ZBZ`, `B-Z^TBZ^T`, and the Dickson multiplication
displacement `B-JBJ^T`. Here columns of `J` encode multiplication by
`x=z+z^-1` on `E`: `x E0=E1`, `x E1=E2+2E0`, and
`x Ek=E(k+1)+E(k-1)` for `k>=2`, truncated at `h`.
Report dimensions, ranks, digest, and charged sample counts. Matrix rank
alone is not a speedup. The process cap is 20 minutes, 1 GiB RSS, and
`n<=4`; hitting it gives `INDETERMINATE_CAP`. No roots, root grid, pair
list, pair FFT, or shared evaluated target state.

## Decision

`DICKSON_DISPLACEMENT_STOP` requires all exactness checks and strictly growing
rank for every frozen operator at `n=1,2,4` on both targets. This stops those
five operators only. `BOUNDED_GENERATOR_LEAD` requires an explicit generator
reconstruction, rank bound independent of `n`, a second-elimination
ordinary-field recurrence with base below four, and exact witness/miss
recovery; numerical rank alone is insufficient. Otherwise return
`INDETERMINATE`. Exactness failure is `INVALID_STOP`.

## Prospective addendum: correct rank-15 partition

Added 2026-11-29 UTC after the fixed-`z3` screen and **before** implementing or
running this addendum. The earlier `z1|z2` matrix rank does not test the
predecessor's rank-15 `(z1,z2)|(z3,z4)` channel. Keep the earlier measurements
but do not use them to claim that channel was lost.

For each target and `n=1,2,4`, independently build a `32 x 32` evaluation
matrix of `R3` with rows `(z1,z2)=(2+i,101+3i)`, `i=0..31`, and columns
`z3=2+5j`, `j=0..31`. Rebuild the `z3`-specialized Laurent coefficients from
the canonical map for each column; compute every entry by reduction modulo
`z4^M+1` and a multiplication determinant. Check eight fixed cells per depth
against an independently coded Sylvester determinant. Compute exact matrix
rank over `Fp` and hash its entries, target by target, without sharing
evaluated state. This adds 1,024 resultant samples per target/depth.

A rank greater than 15 at any depth is a rigorous finite-target obstruction
to a literal rank-15 **separable** representation across the correct
`(z1,z2)|z3` partition, because evaluating a rank-15 coefficient matrix
cannot increase rank. Rank at most 15 is inconclusive about a compact
operator or witness algorithm. The fixed `z3=2` displacement verdict remains
scoped to its five operators whatever this addendum returns. No asymptotic
lower bound or speedup follows from a finite evaluation matrix.
