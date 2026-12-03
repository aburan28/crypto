# First special-resultant displacement screen

## Result

The frozen small-depth screen returns `SLICE_DISPLACEMENT_STOP` for the four
standard monomial shift orientations on a fixed `z3=2` slice, for both public
Prime31 targets. The first special resultant has growing coefficient-matrix
rank, and every tested displacement matrix has full rank. This rejects these
bounded Toeplitz/Hankel generators at `n=1,2,4`; it does not reject other
bases or structured circuits for the complete second elimination.
[pcc:unverified]

| `n` | `M=2n` | slice matrix | rank, each target | rank of each of four displacements, each target | samples per target |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 1 | 2 | 33 x 33 | 17 | 33 | 1,089 |
| 2 | 4 | 65 x 65 | 33 | 65 | 4,225 |
| 4 | 8 | 129 x 129 | 65 | 129 | 16,641 |

The four shifts subtract the matrix at index offsets `(-1,-1)`, `(+1,+1)`,
`(-1,+1)`, and `(+1,-1)`, with zero boundary values. For both targets their
ranks are exactly 33, 65, 129 at the three depths. The ordinary matrix rank is
`8M+1` in every measured row, saturating the dimension of the symmetric
polynomial basis of degree at most `8M` in either `x_i=z_i+z_i^-1`. This is a
measured equality at three depths, not a proof for all `n`.

## Method and checks

The source is frozen at result-branch commit `b63880d7`; its three files and lockfile
match `SOURCE_SHA256SUMS`. The inputs are the 83,521-coefficient canonical
maps retained by PR #5304. Each target was processed in a separate native
process with `seed_manifest=null`. The program specialized `z3=2`, reduced
`F_r` modulo `z4^M+1`, and computed the determinant of multiplication by the
reduced polynomial. It interpolated the Laurent coefficients on a scalar grid
of size `(16M+1)^2`; these scalar samples are a charged diagnostic cost. No
root or pair grid was built.

For each target and depth, 16 off-grid evaluations reconstructed the same
resultant and matched a separately coded Sylvester determinant. Every
interpolated coefficient passed direct `z1` inversion, `z2` inversion, and pair
swap identities. The two target matrix digests differ at every depth; the
canonical text outputs and SHA-256 values are in `evidence-local/`.
`cargo check --release`, `cargo build --release --locked`, and the full local
screen passed on Rust 1.100.0. [pcc:unverified]

## Cost and next lead

This screen spent `21,955` scalar resultant samples per target across the three
depths, plus interpolation and exact ranks. It does not supply a faster zero
query or an exact four-leaf witness. The first resultant remains degree
`O(n)` per retained variable, but the tested monomial-shift displacement
representations require generators growing with the full coefficient width.
The next discriminating construction should change basis before the second
elimination, for example to the Dickson/Chebyshev symmetric basis, and test an
explicit recurrence or displacement operator there. It must still price the
full one-target query and witness state; a low rank of one slice alone cannot
establish a speedup. [pcc:unverified]
