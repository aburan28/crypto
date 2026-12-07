# E40 pair-coordinate displacement control

This exploratory control tests a compact representation of **pair-coordinate
matrices**, not a four-sum decomposition oracle. It uses the same public
`y²=x³−3x+40` family and multiplicative-root x-bases as
`research/m61_p25_ic_20261129/REPORT.md`. The identities hold for arbitrary
distinct abscissas; root structure is not needed for the proof. No PCC claim is
made. `[pcc:unverified]`

For base points `P_i=(u_i,y_i)`, write `M^x_ij=x(P_i+P_j)` and
`M^y_ij=y(P_i+P_j)`, including tangent doubling on the diagonal. Set
`d_ij=u_j−u_i`. The chord and tangent formulas imply

```text
d_ij² M^x_ij = (u_i²−3)u_j + u_i(u_j²−3) + 80 − 2y_i y_j.

A(t) = t³−9t+160,       C(t) = 3(t²−1),
d_ij³ M^y_ij = y_i A(u_j) − A(u_i)y_j
                + u_i y_i C(u_j) − C(u_i)u_j y_j.
```

Both right sides are sums of four outer products. Thus the matrices obtained
by multiplying `M^x` entrywise by `d²`, and `M^y` by `d³`, have ordinary rank at
most four. This is a low displacement description with `O(B)` stored row and
column values. The `i=j` equations read `0=0`, so they also hold for the
tangent entries without constraining those entries. For `P_i−P_j`, the
off-diagonal formulas use `−y_j`; the `i=j` entry is infinity and needs a
separate exceptional mask. The global rank-four claim here is only for the
plus matrices. `[pcc:unverified]`

The formula for `M^x` follows by substituting the chord slope into
`x(P_i+P_j)=(y_j−y_i)²/(u_j−u_i)²−u_i−u_j`, then replacing
`y_i²=u_i³−3u_i+40` and likewise for `j`. The `M^y` formula follows by
substituting this x-coordinate into
`y(P_i+P_j)=(y_j−y_i)(u_i−M^x_ij)/(u_j−u_i)−y_i` and reducing
the same curve equations. This is an algebraic identity, not a rank fit.

## Exact toy control

`src/main.rs` independently constructs the root bases, performs all `B²`
affine additions, checks every entry against both identities, and computes
all four matrix ranks by exact Gaussian elimination over each prime field.
Its deterministic source selects the least primitive root. The three cases
were chosen during exploration, so the values are controls rather than a
held-out statistical result.

| `k` in `p=2^k−1` | root order | lift-valid `B` | pair additions | rank `M^x`, rank `d²M^x` | rank `M^y`, rank `d³M^y` | identity failures |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 17 | 102 | 54 | 2,916 | 54, 4 | 54, 4 | 0 |
| 19 | 171 | 79 | 6,241 | 79, 4 | 79, 4 | 0 |
| 31 | 231 | 98 | 9,604 | 98, 4 | 98, 4 | 0 |

Replay with the repository's Rust toolchain:

```sh
cd research/m61_root_spectrum_20261203/displacement
cargo test --offline --release
cargo run --offline --release
```

Building the matrices costs `B²` group additions; rank testing costs
`O(B³)` field operations. These are **diagnostic costs**, not part of a
proposed fast query. The low rank after clearing denominators does not imply
that either original matrix has low rank: all three originals have rank `B`.

## Exact operation still missing

A four-sum query asks for an intersection between the **entry sets** of two
pair-sum matrices, one shifted by the target. Matrix eigenvalues and fast
matrix-vector products are different operations. A target-shifted matrix has
an analogous implicit row/column formula by setting its row points to
`R−P_i` and its column points to `−P_j`; that representation alone does not
find equal entries or certify an empty intersection. Explicitly forming its
`Θ(B²)` entries per target recovers the generic two-plus-two oracle. Even a
hypothetical `Õ(B)` exact query would make the relation phase
`Õ(p^(3/5))` at `B=p^(1/5)` because it must run about `p^(2/5)` target
trials. The required query is `p^o(1)` including misses, witness recovery and
target-specific setup. The rank-four component remains a lead for an
unfound entry-set intersection operation, not an ECDLP result.
`[pcc:unverified]`

Prior boundaries: `research/m61_p25_ic_20261129/REPORT.md` §§2–4 gives the
miss-inclusive m=4 budget and generic pair oracle; the later
`research/pplus_s5_invariant_norm_20261203/REPORT.md` closes explicit
swap-invariant quotient storage at `Θ(B²)` but does not cover this implicit
matrix formula. Neither establishes a fast exact intersection operation.
