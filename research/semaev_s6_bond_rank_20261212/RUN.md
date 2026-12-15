# S₆ middle-bond rank: the decisive `m = 5` number for KB `KN-OPEN-007`

**Status**: measured; `[pcc:unverified]`.  This is the size PR #7895 left open, and
it closes the open problem's optimistic criterion.

- Runner: `examples/semaev_s6_bond_rank.rs` (main crate, reusing
  `cryptanalysis::semaev_prime_poly` for the inner tensors).
- Receipt: `s6_bond_rank_receipt.json`
  (`sha256` recorded in `SHA256SUMS`), reproduced by a second run.
- Streams: `SHA256("semaev-s6-bond-rank-20261212/target/v1")`, per-target
  symmetry stream `…/symmetry/z<z>`.
- Command:

```sh
cargo run --release --example semaev_s6_bond_rank -- \
  --ps 31,127,1009 --zs 2 --json-out research/semaev_s6_bond_rank_20261212/s6_bond_rank_receipt.json
```

## Method, and why it can be trusted

The dense builder cannot materialise `S_6` (`17^5 = 1,419,857` points through the
recursive evaluator did not finish in 900 s).  This runner instead computes

```text
S_6(x_1..x_5; z) = Res_X( S_3(x_1,x_2,X), S_5(X,x_3,x_4,x_5; z) )
```

as the determinant of the `10 × 10` Sylvester matrix of a quadratic and an
octic in `X`, evaluates it on the `17^5` grid, and interpolates the coefficient
tensor.  Two independent checks are run before the `S_6` number is used:

1. **Determinant path vs the dense builder.**  The same code at `m = 3` and
   `m = 4` reproduces the module's dense `S_4` and `S_5` coefficient tensors with
   **0 mismatches** (0 of 125, 0 of 6561).
2. **Symmetry identity.**  `S_{m+1}` is symmetric in its summands; at every
   target, eight random points `x` satisfy
   `S_6(x) = S_6(π(x))` for the permutation `(x_1 x_5)(x_2 x_4)` — **8/8, 0 bad**
   at all six targets.  The recursion is not symmetric by construction, so this
   is a non-trivial check.

## Result

| m | d | split | unfolding | rank | max | rank·8 | (d+2)(d+4) |
|---:|---:|---|---:|---:|---:|---:|---:|
| 2 | 2 | 1\|1 | 3×3 | 3 | 3 | 24 | 24 |
| 3 | 4 | 1\|2 | 5×25 | 5 | 5 | — | 48 (rank is capped by the side) |
| 4 | 8 | 2\|2 | 81×81 | **15** | 81 | 120 | 120 |
| 5 | 16 | **2\|3** | **289×4913** | **45** | **289** | 360 | 360 |
| 5 | 16 | 1\|4, 4\|1 | 17×83521 | 17 | 17 | — | — |

- The `S_6` `2|3` middle bond has exact rank **45 of 289**, identical at
  `p = 31, 127, 1009` and at all six frozen targets.
- The three uncapped middle-bond ranks are **3, 15, 45** at `d = 2, 8, 16`, which
  is exactly `(d+2)(d+4)/8` at all three points, i.e. `d²/8 + O(d)`.
- Every other bond is full: `17` of `17` at `1|4`, `4|1`.

## Reading for `KN-OPEN-007`

The open problem asks whether the bond rank needed for contraction grows with
exponent `< 1` in the per-variable degree `d` (to beat the ~1.979 dense
composed-resultant exponent).  The measured law is **quadratic**: the middle
bond rank is `(d+2)(d+4)/8`, a constant `1/8` fraction of the dense `d²`.  So

- the exact object **does** compress at the middle bond, by a **constant factor
  of about 8** (75% → 23% → 18% of the maximum across the three sizes), and
- the growth exponent is **2, not < 1**; the criterion the note sets for a
  subexponential route fails at `d = 2, 8, 16`.

A rank-truncated contraction therefore saves a constant, not an exponent, and
the leaf bonds are full.  The lead is recorded as **negative for the
subexponential reading** and as a concrete exact law for any future tensor
argument about Semaev tensors.  A different contraction that avoids the `2|3`
bond entirely is not excluded by this measurement.

## Controls and boundaries

- Exact arithmetic over `F_p`, no floating point; ranks by Gaussian elimination.
- Symmetry and determinant-path checks are the correctness controls, as above.
- The 2-target-per-prime sample is small; the rank is identical at all six
  targets and three primes, and the `(d+2)(d+4)/8` fit uses three sizes.
- One earlier landing (`m = 4`) had a tensor-side off-by-one that produced a
  spurious "15 of 64"; that is corrected in PR #7895 and not repeated here.
- No contraction algorithm, recall statistic, relation yield or end-to-end ECDLP
  claim is made.
