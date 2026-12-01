# X-only differential addition relation (2026-11-30)

The affine `grouplaw-smallx` relation spends a modular inversion on the slope.
This relation removes the inversion and the ordinates from the sum, using the
x-only differential identity

```
x_R x_D (x2-x1)^2 = (x1 x2 - a)^2 - 4b (x1 + x2)   (mod p),
```

with `A1, A2` free small-x points, `R` the target, and `D` a free auxiliary
difference point. No `y` enters the sum and no inversion is used; the four
points are held to the curve equation. The relation is up to signs, which the
signed small-x factor base already admits.

## Measurements (`tensor-treewidth`, `xonly-smallx`)

| b | multiplier | lower | min-fill upper | edges |
|---:|---|---:|---:|---:|
| 8 | schoolbook | 20 | 82 | 9,564 |
| 8 | karatsuba | 19 | 82 | 9,564 |
| 12 | schoolbook | 27 | 116 | 16,282 |
| 12 | karatsuba | 29 | 154 | 22,664 |
| 16 | schoolbook | 35 | 220 | 31,722 |
| 16 | karatsuba | 37 | 218 | 44,314 |

Affine `grouplaw-smallx` census (schoolbook): lower 26/35/43 and min-fill
upper ~126/191/193 at `b=8/12/16`. The x-only lower bound is lower by 6/8/8;
the lower-bound slope is ~1.9 per bit versus ~2.1--2.7 for the affine relation,
and the edge count is smaller. The min-fill upper is better at 8/12 but worse
at 16 (220 vs 193), so the heuristic does not confirm a uniform upper-bound
gain; the lower bound is the reliable indicator.

## Conclusion

The x-only differential addition is a real **size lever**: it removes the
inversion, cuts the lower-bound slope by ~10--18%, and reduces edges. It does
not reach `< b/2`; the width floor is ~2.2b, so no sub-`sqrt(r)` oracle is
established. The validation harness has no independent oracle for this
language; the identity was checked numerically, and the width measurement does
not use the validation loop.

## Reproduction

```
cargo run --release --manifest-path crates/hashed-ecdl-tensor/Cargo.toml \
  --bin tensor-treewidth -- --bits 8,12,16 --relations xonly-smallx \
  --multipliers schoolbook,karatsuba --minfill-max-bits 16 --validate-max-bits 0
```

## Sweep to `b=24`

| b | multiplier | lower | min-degree upper | min-fill-lazy upper | edges |
|---:|---|---:|---:|---:|---:|
| 20 | schoolbook | 43 | 457 | 364 | 51,806 |
| 24 | schoolbook | 51 | 695 | 419 | 78,596 |

The lower-bound slope is `(51-20)/16 = 1.94` per bit through `b=24`, and the
affine `grouplaw-smallx` census lower bounds at `b=20/24` are 54/63, so the
x-only relation is lower by ~20% at both sizes. The width floor is still ~2b:
no sub-`sqrt(r)` oracle. The x-only differential addition is the best encoding
in the crate at the tested sizes, but it is a constant-factor size reduction,
not a change of regime.

## `xonly-smalld`: the difference point in the small-x base (width–coverage trade)

`Relation::XOnlySmallD` also draws the auxiliary difference point `D` from the
small-x base, i.e. `R = A1 + A2` with `A1, A2, A1 − A2` all of small abscissa.

| b | multiplier | lower | min-fill upper | edges |
|---:|---|---:|---:|---:|
| 8 | schoolbook | 19 | 77 | 8,936 |
| 12 | schoolbook | 26 | 118 | 14,822 |
| 16 | schoolbook | 32 | 197 | 29,058 |

Against `xonly-smallx` (20/27/35 lower, 82/116/220 upper) the width is lower
(lower-bound slope 1.63 vs 1.94 per bit) because the high bits of `D` become
constants. It is a coverage trade rather than a free lever: the three-term
relation holds for a random target with probability about `|FB|³/r² = 1/√r`,
so an oracle built on it would need `r` targets per relation. At the
coverage an oracle needs (`|FB| = √r`, about one decomposition per target)
the width is back at ~2b.
