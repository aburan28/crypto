# Intrinsic height-four section search on an explicit elliptic K3

This follow-up to [#7004](https://github.com/isogeny-labs/crypto/pull/7004) solves the height-four affine slice on an explicit minimal short Weierstrass model. It accepts a target by its fibre coordinates and returns the polynomial coordinate pair of each section through it. The search uses neither a Mordell–Weil basis nor a table of section images. The [frozen protocol](PROTOCOL.md) is in `d2433bfaa5`. `[pcc:unverified]`

## Exact panel

The candidate and exhaustive reference returned identical complete witness sets for all 54 affine targets. The eight signed planted controls were recovered. Each returned pair was multiplied out as polynomials and its constant terms were checked against the target. `[pcc:unverified]`

| Field | Fibre order | Affine targets | Hits | Misses | Section witnesses | Triples | Reference tuples |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 13 | 19 | 18 | 12 | 6 | 22 | 39,546 | 514,098 |
| 29 | 37 | 36 | 8 | 28 | 10 | 878,004 | 25,462,116 |

![Exact height-four target coverage](coverage.svg)

An exhaustive tuple fixes all four free coefficients of `X`. The candidate evaluates two square-root prefixes per triple and checks at most two candidate fourth coefficients. The run recorded 250 quadratic cases and 36,722 survivors at 13, and 974 quadratic cases and 848,754 survivors at 29. The counters in [record.json](record.json) price different steps and give no wall-time comparison. `[pcc:unverified]`

## Minimal model and search domain

Set `w=s+1`, `U=2w`, `T=w²−1`, `W=w²+1`, `F=T²+TU+U²`, `A=T²U²−F²`, and `B=U²F²`. The curve `Y²=X³+AX+B` comes from the rational elliptic model in the protocol by the quadratic base change `t=T/U`, `z=W/U` and scaling `X=U²x`, `Y=U³y`. Its discriminant, up to a nonzero constant, has degree 24, has no repeated roots in either field, and is nonzero at infinity in the minimal chart. The finite zeros give irreducible nodal fibres, so the model is minimal and the line bundle has degree two. This is an elliptic K3 over the projective line. The planted sections specialize from `(0,UF)` and `(U²,U²W)`. See [Schütt–Shioda, §§7.12, 11.8 and 12.1](https://arxiv.org/abs/0907.0298).

On this irreducible-fibre model the height is `4+2(S·O)` for a nonzero section `S`. A section of height four misses the zero section, so on the affine chart its coordinates are polynomials of degrees at most four and six. These are the global sections of the second and third powers of the fundamental line bundle. Conversely an affine pair satisfying the degree bounds and the polynomial equation extends in the degree-scaled chart at infinity, stays disjoint from `O`, and has height four. The zero section is the separate height-zero case. Every finite target in the panel has `y₀≠0` and is outside the rational three-torsion because the fibre order is prime and greater than three. `[pcc:unverified]`

## Eliminate the fourth coefficient

For a fixed `X`, let `y(s)` be the unique formal square root of `X³+AX+B` through the supplied `y₀`. The coefficient at order `j` is obtained by subtracting the cross terms already fixed at lower orders, then dividing by `2y₀`. A section exists for this `X` exactly when the degree-six truncation satisfies the complete polynomial equation.

Fix the first three free coefficients of `X` and let `v` be its fourth. A power `vᵏ` can first occur at order `s^(4k)` in the series for `y`. Thus `y₇(v)` is affine. If it is constant and zero, `y₈(v)` has degree at most two. With `m=(3x₀²+A₀)/(2y₀)`, the coefficient of `vs⁴` in the series is `m`. At order eight the coefficient of `v²` on the right is `3x₀`, and the contribution from `y₄²` on the left is `m²`. Hence the leading coefficient of `y₈(v)` is `(3x₀−m²)/(2y₀)`. If it vanished, the doubling formula would give `[2]Q=−Q` on the target fibre. This cannot occur on the admitted targets. The candidate therefore performs at most two witness replays per triple, with no higher-dimensional fallback. `[pcc:unverified]`

For larger intersection multiplicity `j`, fixing a normalized denominator `Z` gives the same formal elimination for the highest coefficient of `X`. Its degree bound is `d=4+2j`, while the first forbidden degree of `Y` is `7+3j<2d`. The forbidden coefficients up to order `2d−1` are affine in the last free coefficient. The quadratic at order `2d` has the same leading coefficient as above because `Z(0)=1`. Enumerating the remaining numerator and denominator coefficients still costs `p^(3+3j)` trials with this enumeration order. The height-six and height-eight implementations, denominator primitivity, and minimal-model conversion of the rank-nine pencil in #7004 remain open. This slice makes no lattice-versus-Semaev or index-calculus cost claim. `[pcc:unverified]`

## Reproduce

```sh
crate=research/smoothness_fp_20261205/native/surface-sections/Cargo.toml
study=research/smoothness_k3_intrinsic_20261211
cargo test --release --manifest-path "$crate"
cargo run --quiet --release --manifest-path "$crate" -- --k3-intrinsic > /tmp/k3-intrinsic.json
cmp "$study/record.json" /tmp/k3-intrinsic.json
(cd "$study" && sha256sum -c SHA256SUMS)
```

The panel was run twice on the Cloud development host as a deterministic correctness validation. See the [PDF report](REPORT.pdf) for the comparison and the [protocol](PROTOCOL.md) for scope and sources. The earlier coverage graphs and canonical performance plots retain their existing data because this panel uses a distinct K3 and records no comparable timing.
