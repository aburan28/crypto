# Prospective protocol: first special-resultant displacement screen

Frozen 2026-11-29 UTC before implementation or execution. Draft PR #5544.
Standing: deterministic public algebra screen, [pcc:unverified].

## Question and scope

For the exact target-specialized Laurent polar `F_r` and `M=2n`, form
`R3=Res_z4(F_r,z4^M+1)` without enumerating torus roots. At fixed public
`z3=2`, let `A_n` be the coefficient matrix of `R3(z1,z2,2)` after clearing
its Laurent denominator. Does `A_n` have bounded rank for the standard
Toeplitz displacement `A-ZAZ^T`, or another simple shift orientation, as
`n=1,2,4` grows? This is a necessary screen for one proposed generator
representation. A negative result for this slice and displacement does not
exclude all structured circuits for the full second elimination.

Prior work: PR #5304's prospective protocol and report establish exact rank-15
input and quadratic plain norm state. The Dickson identity and sparse-resultant
Poisson formula are sourced there to Abhyankar--Cohen--Zieve and
D'Andrea--Sombra. Specializing `z3` and testing displacement is an algebraic
screen; it is not a novelty or performance claim. The repository research KB
was unavailable to the predecessor; no literature-wide novelty claim is made.

## Inputs, method and caps

Use the retained canonical maps from #5304 for `G` and `[17]G` separately.
Each target is a separate process. `p=2147483647`, `z3=2`, and `n=1,2,4`.
At every `(z1,z2)` sample, reduce the Laurent polynomial modulo
`z4^M+1` and compute its `M x M` multiplication determinant over `Fp`.
No root grid or pair grid is constructed. Laurent degree in each retained
variable is at most `8M`, so interpolate on `N=16M+1` distinct nonzero field
points, then extract the exact `N x N` coefficient matrix. The slice requires
`N^2` scalar samples, which are charged and reported; it is a diagnostic,
not a proposed subquadratic zero-query algorithm. Cap `N<=129`, wall at 20
minutes per target, and RSS at 1 GiB. A cap yields `INDETERMINATE_CAP`.

Compute exact ranks of `A`, `A-ZAZ^T`, `A-Z^TAZ`, `A-ZAZ`, and `A-Z^TAZ^T`
over `Fp`; report each rank and dimensions. Verify reconstruction on 16
fixed off-grid points, direct determinant equality, inversion and pair-swap
symmetry, and a separately coded direct binomial resultant evaluation at those
points. Hash canonical coefficient matrices and record source/environment.
Do not share evaluated objects across targets.

## Decision

`BOUNDED_DISPLACEMENT_LEAD` requires an explicitly reconstructed generator
family with an ordinary-field rank bound independent of `n`, plus a concrete
second-elimination recurrence with base below four and exact witness/miss
recovery. Numeric rank alone cannot pass.

`SLICE_DISPLACEMENT_STOP` means every four frozen simple shifts has strictly
increasing exact rank across `n=1,2,4` for both targets, and all exactness
checks pass. This stops those simple shift generators only. Otherwise report
`INDETERMINATE` with the observations. Exactness failure is `INVALID_STOP`.
No PCC claim, speedup, or general lower bound is made from this screen.
