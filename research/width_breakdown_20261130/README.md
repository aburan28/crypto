# Per-gadget width breakdown of the relation encoder (2026-11-30)

The relation networks (`semaev-s3-smallx`, `xonly-smallx`, `grouplaw-*`) all
measure a lower-bound width of about 2b. This note attributes that width to
the encoder's primitives. A new binary, `width-breakdown`, builds one
primitive per network and runs the usual treewidth analysis (clique / MMD+
lower bound, min-degree, min-fill and lazy min-fill upper bounds).

It also builds two *integer-expanded* relations (every term over ℤ, a single
free quotient `k` at the end, no per-operation reduction) and an x-only
variant with a hashed factor base, to test whether avoiding per-operation
reduction or adding a hash changes the width. All three are negative.

## Gadgets (schoolbook; lower / best upper)

| gadget | b=8 | b=12 | b=16 | b=24 | lower slope per bit |
|---|---|---|---|---|---:|
| integer add (b-bit) | 4 / 4 | 4 / 4 | 4 / 4 | – | 0 |
| const × var (b-bit var) | 6 / 8 | 7 / 12 | 6 / 8 | – | ~0 |
| reduce 2b-bit dividend, free quotient | 8 / 15 | 9 / 19 | 9 / 20 | – | ~0.1 |
| (b/2)×(b/2) integer product | 8 / 13 | 11 / 26 | 14 / 49 | 18 / 130 | 0.63 |
| (b/2)×(b/2) modular product | 10 / 22 | 14 / 40 | 16 / 48 | 21 / 128 | 0.73 |
| b-bit integer squaring | 12 / 42 | 17 / 76 | 20 / 126 | 28 / 315 | 0.83 |
| b×b integer product | 14 / 49 | 18 / 97 | 23 / 139 | 30 / 347 | 1.0 |
| **b×b modular product** | **16 / 48** | **22 / 118** | **26 / 143** | **36 / 320** | **1.25** |
| curve check y² = x³+ax+b | 19 / 62 | 26 / 113 | 33 / 200 | – | 1.17 |
| S3, integer-expanded | 25 / 121 | 35 / 151 | 44 / 221 | – | 1.5 |
| S3 modular (`semaev-s3-smallx`, census) | 22 / 71 | 31 / 122 | 39 / 180 | 51 / 401 | 2.0 |
| x-only (`xonly-smallx`, PR #6189) | 20 / 82 | 27 / 116 | 35 / 220 | 51 / 419 | 1.94 |
| x-only, integer-expanded | 24 / 94 | 34 / 168 | 43 / 205 | – | 1.6 |

## Karatsuba layout at the gadget level (w=16: one recursion level; w=24: two)

| gadget | b | schoolbook | karatsuba |
|---|---:|---|---|
| b-bit squaring | 16 | 20 / 126 | 23 / 109 |
| b-bit squaring | 24 | 28 / 315 | 34 / 214 |
| b×b modular product | 16 | 26 / 143 | 29 / 149 |
| b×b modular product | 24 | 36 / 320 | 41 / 307 |
| (b/2) modular product | 16 | 16 / 48 | 23 / 110 |
| (b/2) modular product | 24 | 21 / 128 | 34 / 258 |

## Hashed factor base on the x-only relation (`xonly-hash`)

| b | multiplier | lower | min-fill upper | edges |
|---:|---|---:|---:|---:|
| 8 | schoolbook | 21 | 82 | 11,788 |
| 8 | karatsuba | 21 | 85 | 12,408 |
| 12 | schoolbook | 28 | 172 | 21,494 |
| 12 | karatsuba | 30 | 166 | 27,583 |
| 16 | schoolbook | 37 | 233 | 41,128 |
| 16 | karatsuba | 38 | 231 | 54,282 |

`xonly-smallx` measures 20/27/35 lower and 82/116/220 upper at the same sizes:
the affine hash `H(x) = αx + β mod s < τ` costs one modular product per
factor-base point and makes the width slightly worse.

## Relation gadget attribution (minimal x-only replica, schoolbook)

Each variable×variable product of the x-only relation replaced by a free bus,
one at a time (diagnostics, not sound relations):

| variant | b=8 | b=12 |
|---|---|---|
| full identity | 18 / 66 | 26 / 112 |
| `x_R·x_D` product removed | 17 / 65 | 24 / 112 |
| `(x1x2−a)²` squaring removed | 18 / 71 | 25 / 111 |
| `(x2−x1)²` squaring removed | 16 / 62 | 22 / 115 |
| S3 form (no difference point) | 21 / 83 | 29 / 124 |

No single product dominates: each removal lowers the rigorous bound by 1–4.
The width is a collective effect of four chained products sharing operand
buses. The minimal replica is slightly narrower than the census
`xonly-smallx` (18/26 vs 20/27) because the census variant also enforces the
curve equation on `A1`, `A2` and `D`; the checks cost about 2.

## Findings

1. **Adds and constant products are thin** (width 4–9 at every size). All of
   the width is in variable×variable products.
2. **A single b-bit modular product has a rigorous lower bound of 1.25·b + 6.**
   The sub-√r threshold for the whole relation is b/2, below the floor of one
   small product.
3. **The relation is not "one product + O(1)"**: slopes 1.94–2.0 against 1.25
   for one product. Chaining products through shared operand buses adds
   ~0.7b.
4. **Deferring the reduction is worse.** In the integer-expanded S3 the narrow
   source buses fan out across wide ripple sums at every position. (The free
   quotient is sized `w − b + 1` bits; an earlier revision used a quotient
   too narrow for a complete encoding — the rows above are the corrected,
   complete-gadget measurements. The conclusion is unchanged.)
5. **Divide-and-conquer layout does not lower the rigorous bound.** Karatsuba
   raises the lower bound and only improves the heuristic upper: its half-sum
   buses `a0 + a1` add fill-in. Toom-3's evaluation buses couple all three
   limbs and have strictly more of the same structure, which is the mechanism
   behind the earlier "Toom-3 is worse" reading (that reading had rested on a
   1/3-split Karatsuba, which is not Toom-3).
6. **Communication floor.** A fan-in-2 circuit of treewidth w yields a
   deterministic protocol with ≤ 4w+1 bits under the separator's partition;
   w-bit multiplication has a fooling set of size 2^w, so its treewidth is at
   least w/4 in any circuit. Known layouts sit at ≥ 1.25w (rigorous) and
   2–3w (structural estimate of the array). We found no published treewidth
   lower bound for multiplication; the gap is open, but no construction
   below 1.25w is known.

## Consequence

Every gate-level encoding of the 2-decomposition relation — summation
polynomial, x-only, or affine — contains a modular product of two
field-width-derived buses and therefore has treewidth ≥ 1.25b + 6, i.e.
contraction cost ≥ 2^{1.25b}. That is r^{1.25}, 2.5× above the √r threshold in
the exponent. The x-only relation remains the best encoding in the crate
(1.94/bit), and no sub-√r decomposition oracle follows from this route.

## Reproduction

```
cargo run --release --manifest-path crates/hashed-ecdl-tensor/Cargo.toml \
  --bin width-breakdown -- --bits 8,12,16 --multipliers schoolbook
cargo run --release --manifest-path crates/hashed-ecdl-tensor/Cargo.toml \
  --bin width-breakdown -- --bits 16,24 --multipliers schoolbook,karatsuba \
  --gadgets int-square-full,int-mul-full-full,mod-square-full,mod-mul-full-full
cargo run --release --manifest-path crates/hashed-ecdl-tensor/Cargo.toml \
  --bin tensor-treewidth -- --bits 8,12,16 --relations xonly-hash \
  --multipliers schoolbook,karatsuba --minfill-max-bits 16 --validate-max-bits 0
```

## Carry-save (Wallace/Dadda) layout (2026-12-01)

`Multiplier::CarrySave` reduces the partial-product columns with 3:2
compressors until every column holds at most two bits, then adds the final two
rows with one ripple adder. It is validated end-to-end through the relation
validator at b=8 (`semaev-s3-smallx`, 256 assignments, 4 positives, 0
mismatches).

| gadget (lower / best upper) | b | schoolbook | carry-save |
|---|---:|---|---|
| b-bit integer squaring | 8 | 12 / 42 | 13 / 54 |
| b-bit integer squaring | 16 | 20 / 126 | 25 / 159 |
| b×b modular product | 8 | 16 / 48 | 16 / 61 |
| b×b modular product | 12 | 22 / 118 | 22 / 103 |
| b×b modular product | 16 | 26 / 143 | 28 / 206 |

Relations: S3 lower 31/37, x-only lower 28/35 at b=12/16 (schoolbook 31/39 and
27/35). Edges drop where constant products dominate (S3 at b=16: 21,640 →
15,188), but the width floor does not move. The layout family is exhausted:
row-ripple array, Karatsuba, unequal-split Karatsuba, Toom evaluation, and
carry-save all sit at or above the same floor, while the communication bound
is b/4.
