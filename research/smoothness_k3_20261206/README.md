# An elliptic K3 control for bounded-height preimages

December 6, 2026. This is the follow-up to [#6960](https://github.com/isogeny-labs/crypto/pull/6960) and the first fixture requested in the [global-lift desk's R2 experiment](../ic_lead_queue_20261114/C_global_lift/DESK.md#6-why-no-experiment-is-built-now-task-item-4). The protocol and fixture panel were frozen in `8b8c8c38`. The construction below is a derivation from standard surface theory. The finite results are producer-replayed and remain `[pcc:unverified]`.

## Outcome

A line bisection of the earlier rational pencil gives an elliptic K3 with an explicit rank-nine subgroup. The subgroup contains the orthogonal sum of the inherited lattice and the anti-invariant difference at index two. Including the other coset matters at small height. At caps 4, 6 and 8, the nested class counts were:

| Domain | Height ≤ 4 | Height ≤ 6 | Height ≤ 8 |
|---|---:|---:|---:|
| Inherited | 241 | 241 | 2,401 |
| Orthogonal sum | 241 | 241 | 2,403 |
| Full planted subgroup | 273 | 529 | 3,587 |

Both preimage controls returned the same complete witness sets for 92,058 coordinate target and height-cap pairs. The planted subgroup covered more points than the inherited subgroup in every fixture at every cap. At cap 8 the added coverage ranged from 14 to 766 points. The orthogonal sum alone added at most two points. `[pcc:unverified]`

![Exact height-eight coverage on the eight frozen fixtures](coverage.svg)

The two implementations are a materialized image table and a lookup via translated inherited buckets. Both enumerate inherited classes up front. The translated version saves stored witness entries and pays extra additions and lookups per query. It therefore supplies a trade-off to charge in any proposed intrinsic section finder. The run leaves the cost of solving the section equations directly on a new target open, as well as the full Mordell–Weil rank and any end-to-end index-calculus comparison.

## Construction and height pairing

Let `S` be the blow-up of the nine simple base points of the cubic pencil. Write `H` for the pullback of a line, `E_i` for the exceptional divisors, `O = E_9`, and `F` for a fibre. A line through `P_1` avoiding the other eight base points has strict transform `L` of class `H - E_1` and intersects each fibre in degree two. On the line, divide the simultaneous restrictions of the cubics by their common linear factor at `P_1`. The two remaining binary quadratics define `L → P¹`. The instrument checks that their resultant is nonzero, the two branch fibres are distinct and smooth, and the fibre at zero has two distinct rational residual points. The branch equation is obtained by taking the discriminant of the binary quadratic in the pencil at each base parameter.

Every member of the original pencil is geometrically irreducible. A reducible member would contain a line, which by Bézout and simplicity of the nine base points would contain three of them. This would contradict the checked incidence condition. The separable double cover is unramified at singular fibres, so the base change is smooth and retains irreducible fibres. It doubles the fundamental line bundle's degree from one to two. Its base is the projective line `L`, so the elliptic surface has trivial canonical bundle and vanishing irregularity, the elliptic K3 case. The two lifts of the bisection are the sections `N` and `N′` corresponding to the diagonal and its deck conjugate.

Both sections miss `O`. They meet at the two simple ramification points, once at each, since in a local parameter on the line their graphs are interchanged by the sign change. Shioda's height formula gives `h(N)=h(N′)=4` and `⟨N,N′⟩=0`. Thus the anti-invariant difference `A = N − N′` has height 8 and is perpendicular to the inherited sections. The inherited height form is the `E₈` pairing multiplied by two, the degree of the base change. This supplies nine independent directions.

The trace `T = N + N′` descends to the rational surface. On a fibre its group-law sum is the degree-zero restriction of `H − E_1 − 2O` by the line intersection. Its Shioda class on the rational surface is `H − E_1 − 2O − 2F`, which is perpendicular to `O` and `F` and has height 4. Write `V` for an inherited section, `k` for an integer and `e ∈ {0,1}`. Every section of the planted subgroup has a unique representation `V + kA + eN`. The two cosets follow from `2N = T + A`, and uniqueness follows by projection to the anti-invariant direction. Its K3 height is

```text
2 h_S(V) + 2e ⟨V,T⟩_S + 4e + 8 k(k+e).
```

For `e=1` and a cap at most 8, `k` is `0` or `−1`, and `h_S(V) ≤ 6` by the triangle inequality applied to `V + T/2`. The instrument enumerates all inherited classes through that height. In its plane model `m_9 ≤ 2`, so `(3d − 1 − m_9)² ≤ 8(d² + 1 − m_9²)` by Cauchy–Schwarz. The degree cap 20 covers every such class. The counts can also be obtained from the scaled `E₈` theta series and the translate of `E₈` by half a norm-four vector. In the standard `E₈` model a norm-four vector is conjugate to `(2,0,…,0)`. The shifted lattice has 16, 128 and 448 vectors at squared norm 1, 2 and 3. The two odd representatives at each eligible height contribute the extra classes in the table.

The line construction has prior art in Loughran and Salgado's [*Rank jumps on elliptic surfaces and the Hilbert property*](https://aif.centre-mersenne.org/articles/10.5802/aif.3457/), §6.1. Their rank-jump theorem there concerns number fields. The finite-field control here uses the explicit heights above. Schütt and Shioda's [*Elliptic Surfaces*](https://arxiv.org/abs/0907.0298), §§7.12, 8, 11.4–11.8 and 12.1, gives the background. The surface argument is a written proof. Formalization needs the elliptic-surface intersection, base-change and Shioda pairing bridge, which the repository and Mathlib declaration searches did not surface. No Lean proof is attached.

## Search boundary and checks

At fibre zero, the two points on the selected line other than `P_1` specialize to `N` and `N′`. Their sum and difference are computed on the frozen target curve. Each coset search translates the input point by the negative of its specialized shift and checks the appropriate inherited bucket. The materialized reference instead evaluates all admitted shifted witnesses forward and indexes the resulting image. The checks compare all witnesses, including duplicates in a fibre, and replay their coordinates and height constraints. No target log is supplied. Shared class enumeration, curve and branch validation, and inherited specialization precede both tables. The following counters describe the work after that shared setup. `[pcc:unverified]`

| Cap | Materialized stored witnesses | Translated stored witness entries | Materialized setup shift adds | Translated query shift adds | Materialized / translated lookups per target |
|---|---:|---:|---:|---:|---:|
| 4 | 273 | 257 | 32 | 2 | 1 / 3 |
| 6 | 529 | 385 | 288 | 2 | 1 / 3 |
| 8 | 3,587 | 2,994 | 1,186 | 4 | 1 / 5 |

On shift additions alone the cap-8 tables cross between 296 and 297 queries. That calculation includes neither table operations nor output processing and gives no timing or end-to-end claim. Compare the recorded columns directly for any other boundary. The finite curves were inherited from the two prior seeds. All points on each toy curve were enumerated, so there are no sampling intervals within a fixture. The two prior seed panels give no population estimate. `[pcc:unverified]`

The next intrinsic system is concrete. In a minimal short Weierstrass model of the K3, write an affine section with `m = section · O` as `x = X/Z²`, `y = Y/Z³`, with the relatively prime homogeneous coordinates of degrees `4+2m`, `6+3m`, and `m`. Substitute into `Y² = X³ + a X Z⁴ + b Z⁶`. At a finite target over `u₀`, normalize `Z(u₀)=1` and pin `X(u₀), Y(u₀)` to its coordinates. For exact heights 4, 6 and 8 this leaves 10, 16 and 22 coefficients and at most 13, 19 and 25 polynomial equations before eliminations. A solver must charge the minimal Weierstrass conversion, reject common factors, and replay a returned section. The present controls give planted witnesses and full subgroup answers for that eventual comparison. `[pcc:unverified]`

## Replay

From the repository root, with a Rust toolchain:

```sh
crate=research/smoothness_fp_20261205/native/surface-sections/Cargo.toml
study=research/smoothness_k3_20261206
cargo test --release --manifest-path "$crate"
cargo run --quiet --release --manifest-path "$crate" -- --k3 "$study/fixtures.tsv" > /tmp/k3-record.json
cmp "$study/record.json" /tmp/k3-record.json
(cd "$study" && sha256sum --check SHA256SUMS)
```

The two local release runs used Rust 1.100.1 and emitted identical bytes. The original rational-surface mode also passed a height-four smoke check at 1021. These are exact checks on the Cloud development host. The configured Iso Lab dispatch supports ecbench and registered command studies, and there was no authenticated arbitrary-command path here. There is no EKS timing or isolation receipt. The graph is sourced directly from `record.json`. The prior study's figures and the canonical IC graphs retain their existing scope, since this result supplies no qualified performance row. See the [frozen protocol](PROTOCOL.md), [raw record](record.json), [checksums](SHA256SUMS), and [PDF report](REPORT.pdf). `[pcc:unverified]`
