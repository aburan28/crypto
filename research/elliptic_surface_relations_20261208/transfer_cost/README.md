# Asymptotic cost of the lane's transfer reference

`ulmer_trace/pairing_transfer.cpp` measures the embedding degree of every
panel row by search and finds `k = 4` on all 72. That places the lane's
discrete logarithm in the standard MOV / Frey-Rück setting, so the lane's
reference is the transfer into `μ_r ⊂ F_(p^4)*` rather than the
square-root baseline its entries compare against. This tool prices that
reference asymptotically and reports where the two arms cross.

## Run

```sh
cargo test --release          # six tests, including the pinned crossover
cargo run --release           # writes the tables below to stdout
cargo run --release -- --nfs-constant 1.6 --embedding-degree 4
```

`crossover.txt` is the frozen output of the default run.

## Model

| quantity | model | source |
|:--|:--|:--|
| embedding degree `k` | `4` | measured on the panel by `pairing_transfer.cpp` |
| transfer cost | `ln L_N[1/3, c] = c (ln N)^{1/3} (ln ln N)^{2/3}`, `N = p^k` | the general number field sieve estimate |
| constant `c` | `(64/9)^{1/3} ≈ 1.923` | the constant `docs/cost-to-break/gen_table.rs` already uses for finite-field discrete logarithms |
| baseline | `1.3 * sqrt(r)` group operations | the repository's flat `S ≈ 1.3` |
| subgroup | `r = p / cofactor` | the lane's toy panel runs at cofactor about eight |

The constant and the embedding degree are command-line parameters, so a
different analysis can be substituted without editing the tool.

## What it says

At the default constant the transfer overtakes the baseline at
`log2 p ≈ 126.4` for cofactor 1 and `131.8` at the panel's cofactor 8,
rising to `135.3` at cofactor 32. At `p = 2^256` and cofactor 8 the
transfer costs about `2^86.8` against `2^126.9` for the baseline, a gap of
about 40 bits.

So this family is in the standard pairing-transfer easy class from roughly
132-bit `p` upward. Any mechanism the lane produces would have to come in
below an `L(1/3)` attack at those sizes, not a square-root one. [pcc:unverified]

## Limits

- This is a model, not a measurement. Every figure is an estimate from the
  stated constants, and the repository's rules on transfer prices apply: it
  is a lead, never a measured gain. [pcc:unverified]
- The constant is the prime-field number field sieve constant. An
  extension-field analysis at `k = 4` may give a different constant; the
  tool takes it as a parameter for exactly that reason. A smaller constant
  moves the crossover down and does not change the direction.
- The pairing overhead that `ulmer_trace/transfer.expected` measures is
  polynomial in `log p` and is deliberately excluded. It dominates at toy
  sizes — which is why the measured panel ratio is 237 to 354 times — and
  it is negligible against an `L(1/3)` destination at cryptographic sizes.
  The panel number and this model answer different questions and must not
  be compared directly.
- Below about 512-bit fields the `L(1/3)` estimate is not the operative
  algorithm; the tool marks those rows.
