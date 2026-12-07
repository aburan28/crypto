# Toom-3 evaluation proxy (2026-11-30)

This is a **width measurement of the Toom-3 evaluation subgraph**, not a full
Toom-3 multiplier. It builds four of the five pointwise products
(`0, 1, 2, infinity`) on three-way split operands, with the sums
`a0+a1+a2` and `a0+2a1+4a2`, and measures the primal-graph width. The
interpolation (divisions by 2, 3, 5) is **not** implemented, so this is not a
valid product and the numbers are not comparable to a full relation network.

## Measurements (`toom3-proxy`)

| b | multiplier | variables | edges | lower | min-fill upper | min-degree upper |
|---:|---|---:|---:|---:|---:|---:|
| 12 | karatsuba | 732 | 1,916 | 15 | 37 | 50 |
| 16 | karatsuba | 1,226 | 3,244 | 17 | — | 76 |

The proxy network is much smaller than a full relation network because it has
no point-addition/hash constraints; its lower bound (15/17) is weak and does
not close or open Toom-3. The full gadget needs the interpolation; the
unequal-split Karatsuba (1/3) was already worse than the half split
(lower 43 vs 40 at `b=16`), so Toom-3 is expected to land in the same ~2.5b
regime rather than below `b/2`.

## Reproduction

```
cargo run --release --manifest-path crates/hashed-ecdl-tensor/Cargo.toml \
  --bin toom3-proxy -- --bits 16 --multiplier karatsuba --minfill 0
```
