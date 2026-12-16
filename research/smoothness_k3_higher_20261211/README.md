# Height-six and height-eight sections on the original rank-nine K3

This extends the coordinate-input solver in [#7786](https://github.com/isogeny-labs/crypto/pull/7786). It supports normalized denominators, converts the original line-base-changed cubic pencil from [#7004](https://github.com/isogeny-labs/crypto/pull/7004), and checks both heights against independent plane-pencil witnesses. The [protocol](PROTOCOL.md) was frozen in `6d5a767164`.

## Results

| Check | Height 6 | Height 8 |
|---|---:|---:|
| Small-field targets checked with complete search | 6 | 2 |
| Small-field targets with at least one witness | 4 | 2 |
| Small-field witnesses agreed with exhaustive search | 18 | 17 |
| Small-field numerator-prefix and denominator trials | 93,750 | 3,906,250 |
| Small-field exhaustive coefficient tuples | 468,750 | 19,531,250 |
| Original K3 fixtures with an exact recovered witness | 8 / 8 | 8 / 8 |

Over `F₅`, both methods returned identical complete witness sets on all eight target-height cases. The exhaustive arm checked 20 million coefficient tuples and the height-eight `P+N` control was recovered. All returned sections passed the normalized polynomial identity and primitivity checks. `[pcc:unverified]`

On the original K3 panel, all eight converted discriminants were squarefree of degree 24. For both heights on every fixture, the two fixed-denominator methods agreed and recovered the independently reconstructed witness. When the last denominator coefficient was also hidden, the scan of all `p` values returned exactly the reconstructed witness in every case. Each reconstruction used 16 plane-group samples and checked eight additional samples. This gives 16 witnessed original K3 tests and 128 interpolation holdout points. `[pcc:unverified]`

![Higher-height witness checks](coverage.svg)

## Solver and exact height

Let `m=S·O` for a section on the minimal short Weierstrass model. The squarefree discriminant gives only irreducible singular fibres, so the height is `4+2m`. For a section finite at the target, normalize `Z(0)=1` and use `x=X/Z²`, `y=Y/Z³`, where the degree bounds are `d=4+2m`, `e=6+3m`, and `m`. This presents the pole divisor relative to the degree-two fundamental line bundle. At every finite zero of `Z`, the equation forces `Y²=X³`. Thus a nonconstant common factor of `X` and `Z` is precisely a finite base point. At infinity, if `Z_m=0`, exact height requires `X_d≠0`, which forces `Y_e≠0`. The code checks both conditions and all polynomial coefficients.

Fix `Z` and the lower coefficients of `X` and let `v` be the coefficient of `s^d`. The formal square root through `y₀` is unique for `y₀≠0`. A power `v^j` first appears at order at least `dj`, so all forbidden coefficients from order `e+1` to `2d−1` are affine in `v`. Evaluate at zero and one. If any affine equation is nonconstant, its root is forced and must satisfy the other affine equations. An inconsistent constant rejects the prefix. When the whole affine range vanishes, the coefficient at `2d` gives a quadratic. Its leading coefficient is

```text
(3x₀ − λ²)/(2y₀), where λ = (3x₀² + A(0))/(2y₀).
```

This is because `Z(0)=1`, the cubic on the right contributes `3x₀`, and the square on the left contributes `λ²` from order `d`. Vanishing would give `[2]Q=−Q` by the doubling formula, so the solver admits nonflex targets. Every completion tries at most two values of `v` and checks the full identity. `[pcc:unverified]`

Complete enumeration has `p^(3+3m)` prefixes per target and charges the arithmetic and validation on each prefix. At the smallest original prime, 1021, that is about `1.13×10^18` at height six and `1.21×10^27` at height eight. The original-panel result is exact coefficient completion with a supplied prefix. The full coordinate-only search was run on `F₅`. `[pcc:unverified]`

## Converting and checking the original pencil

Use the same slope and residual point chosen by the original #7004 instrument. Set `s=0` at that residual point and use its line abscissa to parametrize the base change. The pencil has polynomial ternary coefficients of degree at most two after dividing both line restrictions by their shared first base point. With zero section `[0:1:0]`, write its equation as `L(X,Z)Y²+Q(X,Z)Y+C(X,Z)=0`, of respective binary degrees one, two, and three. Projection gives the binary quartic `D=Q²−4LC`. For coefficients `a,b,c,d,e` in descending affine order, put

```text
I = 12ae − 3bd + c²
J = 72ace + 9bcd − 27ad² − 27b²e − 2c³
short A = −I/3, short B = −J/27.
```

The code implements the map as well as the invariants. If `L=ℓ_x X+ℓ_z Z`, take `X_old=ℓ_z X'`, `Z_old=Z'−ℓ_x X'` where `ℓ_z≠0` and write `r=X'/Z'`. For the transformed quartic `[a',b',c',d',e']`, let `q²=a'` with sign selected by the branch of the projection at `O`. Set `v=2L'Y+Q'` in the `Z'=1` chart. The transformed short coordinates before rescaling are

```text
x' = 2qv + 2q²r² + b'r + c'/3
y' = (4q²r+b')v + 4q³r³ + 3qb'r² + 2qc'r + qd'.
```

Dividing by `ℓ_z²` and `ℓ_z³` removes the scale of the binary coordinate change. One derivation subtracts the square of `qr²+(b'/2q)r` from the quartic and takes the discriminant of the resulting quadratic in `r`. The displayed formulas are regular at `q=0` and are tested there on the target fibre. At `s=0` they map by the expected scalar change of short coordinates. At other sampled smooth fibres the code checks the quartic and short-curve equations and checks addition where all three projected points are finite. `[pcc:unverified]`

The height-six source is the first admissible `V+N` in the original inherited class ordering. The height-eight source is `N−N′`. They are evaluated in the plane group, then independently converted and reconstructed by linear interpolation of `X/Z²` and `Y/Z³`. The final coefficient equality, pole test and held-out samples bind the comparison to the original planted subgroup. This study leaves the rank-nine subgroup's complete cold-search cost and any comparison with #7687's Semaev arm open.

## Reproduce

```sh
crate=research/smoothness_fp_20261205/native/surface-sections/Cargo.toml
study=research/smoothness_k3_higher_20261211
cargo test --release --manifest-path "$crate"
cargo run --quiet --release --manifest-path "$crate" -- --k3-higher \
  research/smoothness_k3_20261206/fixtures.tsv > /tmp/k3-higher.json
cmp "$study/record.json" /tmp/k3-higher.json
(cd "$study" && sha256sum -c SHA256SUMS)
```

The exact panel is a local Cloud development correctness check. The recorded counters are enumeration sizes and arithmetic stages. Existing performance plots keep their prior data. See the [raw record](record.json) and [PDF report](REPORT.pdf).
