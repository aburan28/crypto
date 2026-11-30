# Karatsuba multiplier gadget: treewidth measurement (2026-11-30)

Question: does a recursive Karatsuba integer-multiplication gadget have lower
contraction width than the Fourier/schoolbook gadgets used by the hashed
factor-base ECDLP relation encoding? A width `< b/2` per bit would make exact
contraction cost `2^{o(b)}` and give an unconditional sub-`sqrt(r)` oracle.

## Gadget

`crates/hashed-ecdl-tensor/src/encoding.rs` adds `Multiplier::Karatsuba`:
recursive Karatsuba on equal-width words, leaf products via the existing
schoolbook gadget, ripple adders of arity at most five, and a two's-complement
subtraction for the cross term. The output is the exact product; the gadget is
validated against direct field arithmetic on the toy curves.

## Measurements (`tensor-treewidth`, `grouplaw-hash` relation)

| b | multiplier | lower bound | min-fill upper | min-degree upper | max arity | edges | validation |
|---:|---|---:|---:|---:|---:|---:|---|
| 8 | fourier | 139 | 191 | 191 | 132 | 8,363 | pass |
| 8 | schoolbook | 22 | 86 | 137 | 5 | 6,159 | pass |
| 8 | karatsuba | 22 | 80 | 135 | 5 | 6,159 | pass |
| 12 | fourier | 207 | 356 | 356 | 132 | 16,743 | pass |
| 12 | schoolbook | 30 | 146 | 243 | 5 | 10,511 | pass |
| 12 | karatsuba | 33 | 157 | 293 | 5 | 17,446 | pass |
| 16 | karatsuba | 40 | 197 | 408 | 5 | 22,765 | not run (b>12) |

The Karatsuba lower-bound slope is about `(40-22)/8 = 2.25` per bit (and
`(40-33)/4 = 1.75` from 12 to 16), not `< 0.5`. The width is ~4-5x rho's
`b/2` and comparable to schoolbook; the recursive operand sharing does not
reduce the contraction width. The Karatsuba gadget has fewer edges than
schoolbook at 16 bits (22,765 vs 114,463 in the census) but the same width
regime.

## Conclusion

The novel low-treewidth-multiplier hypothesis is **closed at the tested
sizes**: Karatsuba does not give a width `< b/2`; exact contraction remains
`~2^{2b}`, worse than rho `2^{b/2}`. The only known sub-`sqrt(r)` oracle
remains the hashed-factor-base Boolean-tensor-contraction oracle, conditional
on the unverified external BTC solver. No unconditional oracle is established.

## Reproduction

```
cargo build --release --manifest-path crates/hashed-ecdl-tensor/Cargo.toml --bin tensor-treewidth
cargo run --release --manifest-path crates/hashed-ecdl-tensor/Cargo.toml --bin tensor-treewidth -- \
  --bits 8,12,16 --relations grouplaw-hash --multipliers fourier,schoolbook,karatsuba \
  --out results/karatsuba.json --validate-max-bits 12
```
