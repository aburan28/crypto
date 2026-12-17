# The leading constant of the elliptic-net `L[1/2]` ECDLP bound

Question (owner, 2026-12-17): the algorithm is not applicable; reduce its
constant and exponent. This is round one. It does three things with the cost
accounting of Kiltz, *ECDLP in L[1/2, 2] Time* (hexagon `2612.03048v1`, text
supplied by the owner), and it names what it does not do.

Every statement is an unverified assertion `[pcc:unverified]`.

## 1. Where the constant comes from

Kiltz (1.2), with `n = 3 + ceil(log2 l)`:

```text
log2 T = (frequencies per digit) + (interval terms) + O(sqrt n)
       = alpha n/d + (d/2) log2 n + O(sqrt n)
```

Minimizing over `d` gives `sqrt(2 alpha) log2-constant`: `alpha = 6` for
Zhang (`sqrt 12`), `alpha = 2` for Kiltz (`2`). The exponent `1/2` is set by
the split into `d` blocks of `Y = 2^{n/d}` and is not touched here. The
constant is `alpha`.

`alpha = 2` because there is one Fourier frequency per entry of a table of
length `O(d B^2)`, and `B^2 = Y^{2/g}`. The table length is `H_d =
floor(4 d B^2 / 3)`, the degree up to which the common weights of Lemma A.1
(Zhang's Lemma 6.1) are constructed. `H_d` comes from a valence bound on
modular forms of weight `d` and level `4B`: it bounds the order of vanishing
of any form in the *whole* space, whose dimension is about `B^2`.

## 2. The table length is pessimistic by a factor near `B`

[`least_degree`] computes the least `H` for which the all-ones vector lies in
the span of the coefficient vectors `a_0, ..., a_H` over `Q`; that is exactly
the statement of the lemma. Exact (mod `2^61 - 1`, with an independent
fraction-free elimination over `Q` agreeing on every case it can carry):

| `B = A^2 + 1` | `d` | `H_d` | `H_min` | `H_min / (d B)` | rank of `a_0..a_{H_d}` | `B^d` |
|--:|--:|--:|--:|--:|--:|--:|
| 5 | 1 | 33 | 1 | 0.20 | 2 | 5 |
| 17 | 1 | 385 | 5 | 0.29 | 5 | 17 |
| 37 | 1 | 1 825 | 13 | 0.35 | 10 | 37 |
| 65 | 1 | 5 633 | 29 | 0.45 | 17 | 65 |
| 101 | 1 | 13 601 | 41 | 0.41 | 26 | 101 |
| 145 | 1 | 28 033 | 73 | 0.50 | 37 | 145 |
| 197 | 1 | 51 745 | 97 | 0.49 | 50 | 197 |
| 257 | 1 | 88 065 | 136 | 0.53 | 65 | 257 |
| 5 | 2 | 66 | 2 | 0.20 | 3 | 25 |
| 5 | 3 | 100 | 3 | 0.20 | 4 | 125 |
| 5 | 4 | 133 | 4 | 0.20 | 5 | 625 |
| 5 | 5 | 166 | 5 | 0.20 | 6 | 3 125 |
| 17 | 2 | 770 | 10 | 0.29 | 15 | 289 |
| 17 | 3 | 1 156 | 31 | 0.61 | 34 | 4 913 |

- `H_min` grows linearly in `B` at `d = 1`: about `B/2`. `H_d` grows as `B^2`.
- In `d` it is linear at `B = 5` and not at `B = 17` (`5, 10, 31`). Three
  points do not fix a law. On every instance `H_min` is at most `0.61 d B`.
- The rank column: the theta series span `(B + 3)/4` dimensions at `d = 1`,
  not `B^2`. That is where the valence bound loses.
- [`weights_exact`] then computes the weights at `H_min` and checks every
  one of the `B^d` equations against the counts themselves. The weights have
  height one bit on every instance: a sparse set of `plus or minus 1`
  (`2` nonzero at `B = 5`, `11` at `B = 65`, `38` at `B = 257`). So there is
  an identity `sum_{S+} a_j(z) - sum_{S-} a_j(z) = 1`.

What this does not show: that `H_min` is `O(dB)` for all `B` and `d`, or
anything at the `B` of a real instance (`B = 2^16` to `2^64`). A proof would
rest on the span of the theta series inside the modular forms of level
`4B`. The measured table entries are also `1` in size, where the papers
allow `A*`.

If `H` is `O(dB)`, the frequencies per digit level drop from `O(dB^2)` to
`O(dB)`, so `alpha` goes from `2` to `1 + log2(d) / log2(B)`, which tends to
`1`: the asymptotic constant from `2` to `sqrt 2`.

## 3. The paper's parameter split is not optimal at real sizes

Kiltz (2.1) takes `a = ceil(sqrt n)`, `d = sqrt(4n / ceil(log2 n))`,
`g = ceil(a / d)`, `A_rad = 2^{ceil(n / 2a)}`. At `n = 256` that is
`d = 11`, `g = 2`: `Y^d = B^22 = 2^352` where `2^256` is enough, and the
columns cost 72 bits where 36 would do. Nothing in Lemmas 2.1 and A.1 or
Appendix B needs `A_rad` to be a power of two: `B = A^2 + 1` for any even
`A >= 2`, `Y = B^g`, `Y^d >= 2^n`. [`best_split`] minimizes the concrete
bound over integer `d`, `g` and `log2 B` on a grid of a sixteenth of a bit.
It always chooses `g = 1`.

## 4. The concrete bound

Appendix J, with the hidden constants left explicit. `D* = 2^{kappa sqrt n}`
is counted twice (once in the frequencies, once for everything else), `C0`
multiplies the interval terms, `extra tables` is the `O(1)` in `h' = g + O(1)`.

log2 of the bound at `n = 256` (rho: `128`):

| hidden constants | paper's split (2.1) | best split | best split, `H ~ dB` |
|:--|--:|--:|--:|
| `kappa = 0`, `C0 = 1` | 139 | 110 | 82 |
| `kappa = 1`, `C0 = 1` | 183 | 153 | 125 |
| `kappa = 2`, `C0 = 4` | 251 | 218 | 183 |
| `kappa = 4`, `C0 = 16` | 366 | 327 | 288 |

The least `n` at which the bound is below rho (grid of 16 bits):

| hidden constants | paper's split | best split | best split, `H ~ dB` |
|:--|--:|--:|--:|
| `kappa = 0`, `C0 = 1` | 320 | 192 | 112 |
| `kappa = 1`, `C0 = 1` | 496 | 368 | 256 |
| `kappa = 2`, `C0 = 4` | 880 | 704 | 496 |
| `kappa = 4`, `C0 = 16` | 1616 | 1424 | 1088 |

Reading it:

- As published, with every hidden constant at its most favourable value, the
  bound passes rho first around 320 bits. With plausible constants that is
  500 to 1600 bits. This is the content of "not applicable".
- An optimized split is worth 30 to 50 bits at these sizes and is free: it
  changes no lemma. It needs `A_rad` not a power of two and `log2 B` about
  `n/d`, not `n/a`.
- The table lever, if it holds, is worth another 28 to 89 bits (at 256 and
  2048 bits, best and worst constants) and moves the crossover by 80 to 336
  bits. At 256 bits it brings the bound level with rho only when
  `kappa <= 1`.
- The exponent does not move: the bound stays `L[1/2, c]` with `c` from
  `2` toward `sqrt 2`, and it is measured in bit operations of lattice
  Gaussian evaluations, against rho's group additions.

## 5. What would change the answer

1. **Establish `H = O(dB)`** for the common weights, or find the true growth:
   compute `H_min` for larger `B` with a sparse convolution and larger `d`.
   This is the one lever with a measured basis.
2. **Bound `D*` concretely.** It is `2^{O(sqrt n)}` with no constant stated;
   between `kappa = 0` and `kappa = 4` the crossover moves by a factor 15.
   The term comes from the bit length of `D_w`, the number of marks `s`, the
   exponents, and the ball radii.
3. **The interval terms.** They are `C0` times `sqrt(n log n)` per row, and
   they carry as much as the columns at these sizes. The dyadic smoothing
   spends `log2 Y` terms per row; whether a coarser smoothing with more
   correction terms per level is cheaper was not examined.
4. The exponent `1/2` needs a different split of the index (more than two
   scales), which nothing here touches.

## Files

| File | Content |
|:--|:--|
| `src/cost.rs` | The bound with its hidden constants ([`bound`]), arbitrary splits ([`bound_of_split`]), the least costly split ([`best_split`]), two frequency models. |
| `src/tables.rs` | The tables `a_j(z)` by enumeration and convolution; the marginal `r_{2d}(j)` as an oracle. |
| `src/span.rs` | Incremental basis over `F_p` with a tracked target ([`least_degree`]); fraction-free elimination over `Q`; exact weights ([`weights_exact`]). |
| `tests/ladder.rs` | The tables of Sections 2 and 4. |

```sh
cargo test                                              # 11 unit and 3 integration tests
cargo test --test ladder -- --nocapture                 # the ladders
cargo test --test ladder concrete -- --ignored --nocapture   # Section 4
cargo test --test ladder b17 -- --ignored --nocapture   # B = 17, d = 3
```

Local run: all pass, rustc 1.99.1, Apple M4 Pro, macOS 27.2, shared machine.
[`least_degree`]: src/span.rs
[`weights_exact`]: src/span.rs
[`bound`]: src/cost.rs
[`bound_of_split`]: src/cost.rs
[`best_split`]: src/cost.rs

## Sources checked

- Kiltz (2026), Sections 1 and 2, Lemmas 2.1 and A.1, Appendices B and J,
  from the text supplied by the owner on 2026-12-17 (identifier
  `hexagon:2612.03048v1` as printed there; not found by web search on that
  date).
- Zhang (2026), `hexagon:2612.02490v1`: Lemma 6.1 is the same lemma; the TeX
  of Sections 5 and 6 and Appendix A under
  `research/elliptic_net_lhalf_20261216/upstream/`.
- This repository: #8507 (acceleration map), #8518 (lattice Gaussian kernel).
- Sources checked (KB): unavailable in this runtime (MCP server not loaded;
  catalog refreshed 2026-11-20).
