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
