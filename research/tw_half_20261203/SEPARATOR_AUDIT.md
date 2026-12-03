# Separator audit: where the rank technique actually fails

Date: 2026-12-03. Measurement on the exported primal graphs of the three
b=8 relations (schoolbook multiplier). For every bag of a min-fill
elimination, `iA`, `iB`, `iS` count the free interface bits in the eliminated
prefix, the remaining suffix, and the bag; `t` is the bag size; `B` is the
network's free-bit count.

## Table

| relation | B | n | min balanced `t` | `(iA,iB,iS)` | max bag | lower bound |
|---|---:|---:|---:|---|---:|---:|
| semaev-s3-smallx | 8 | 3850 | 5 | (8, 0, 0) | 74 | 22 |
| xonly-smallx | 24 | 9586 | 5 | (24, 0, 0) | 79 | 19 |
| s3-universal | 9 | 4483 | 5 | (9, 0, 0) | 81 | 22 |

`B` is the factor-base interface bit count. (`network.free_bits` is larger —
40 for xonly — because the encoder treats auxiliary ordinates as free inputs
even though the relation constrains them; the independent factor-base bits are
the interface.)

(`B/2` is 4, 12, 4.5 respectively.)

## b=12 table

| relation | B | n | min balanced t | (iA,iB,iS) | balanced bags t<B/2 | max bag | lower bound |
|---|---:|---:|---:|---|---:|---:|---:|
| semaev-s3-smallx | 12 | 6600 | 5 | (12,0,0) | 3 | 145 | 30 |
| xonly-smallx | 36 | 16294 | 5 | (36,0,0) | 5504 | 136 | 28 |
| s3-universal | 12 | 7574 | 5 | (12,0,0) | 65 | 154 | 30 |

The max bag is the treewidth estimate of the decomposition (upper bound); the
"min balanced t" is the smallest bag in a vertex-balanced position, not the
treewidth. The small bags are input-unbalanced (`iB = 0`) and do not lower the
decomposition width. The b=12 max bags are ~12x the field bits and ~5x the
lower bounds; the arithmetic sub-circuit dominates at both sizes.

## Findings

**1. `iS = 0` on every balanced bag.** The interface bits are never inside the
separator in these decompositions. The lopsided escape as stated (input bits
*inside* the separator) is not what the min-fill bags do; the escape is
input-unbalanced bags instead.

**2. The rank hypothesis fails even with `iS = 0`.** For `s3-universal` the
smallest balanced bag has `t = 5` but `iA = 9`, `iB = 0`: all inputs are on
one side, so the rank argument's `t >= max(iA,iB)` hypothesis is not met. For
`xonly-smallx` the interface splits 24/16 and `t = 5` is far below
`max = 24`; but this is a fixed-target predicate relation, whose solution
matrix is sparse (Appendix I), so the rank technique is vacuous there. The
fixed-target sparsity and the input-unbalanced separator are the two reasons
the rank bound is not available.

**3. The treewidth is still far above `B/2`.** The max bags are 74, 79, 81,
so the actual networks satisfy `tw >> B/2`; the arithmetic sub-circuit (the
group-law multiplication) dominates. The theorem is true for these networks,
but the separator/rank techniques do not certify it.

## Consequence for the proof strategy

The group-separation lemma (`|I_S| = 0`) is **not** the binding constraint in
these decompositions: it already holds, yet the rank technique still fails
because the bag does not separate the relation matrix's input groups (all
inputs on one side) or because the fixed-target relation is sparse. The
remaining content is therefore the **arithmetic width** of the B-side
sub-circuit, as recorded in `SUMMARY.md`: the b/4 floor is the known bound,
the measured max bags are ~10x the target `B/2` for these b=8 instances, and a
`>= B/2` lower bound for the group-law multiplication would finish. A
counterexample would be a decomposition whose max bag is `< B/2`, which the
audit can search for at larger b and other encodings.

## Reproduction

```
cargo run --release --manifest-path crates/hashed-ecdl-tensor/Cargo.toml \
  --bin tensor-treewidth -- --bits 8 \
  --relations semaev-s3-smallx,xonly-smallx,s3-universal \
  --multipliers schoolbook --minfill-max-bits 12 --validate-max-bits 0 \
  --export-gr results/seps --out results/seps/rows_b8.json
python3 research/tw_half_20261203/separator_audit.py results/seps/rows_b8.json 0
```

Artifacts: `separator_audit.py`, `results/seps/rows_b8.json`,
`results/seps/*.gr`.
