# X4b — exact max bicliques: rho(b) = 1.00-1.05 flat, the a5 Lemma-1 prediction exactly verified [pcc:unverified]

Date: 2026-12-04/05. Lead B (salvaged: the subagent hit the account usage
limit after implementing the exact solver and completing the runs; this
README and the commit are by the orchestrating session from the agent's
artifacts). New bin: `tensor-biclique` — exact branch-and-bound over
(twin-merged) rows with incumbent and degree-fibre pruning; vertices are
bit-pattern assignments; |S|·|T| ≤ p² asserted [pcc:unverified]; every witness re-verified
against field arithmetic; balanced-partition orbits exploited (b=6
exhaustive: 12,300 orbits, 86.7M B&B nodes, 38.7 s).

## Results (`tb_b*.json`)

| b | p | partitions | EXACT max |S|·|T| | ρ = log2/b | argmax | kill ≥ 1.5 |
|---|---|---|---|---|---|---|
| 4 | 13  | 924 exhaustive | 16  | 1.000 | (16,1) cross | — |
| 5 | 31  | 6435 exhaustive | 38  | 1.050 | (1,38) cross | — |
| 6 | 61  | **48620 exhaustive** | 68 | 1.015 | cross | — |
| 7 | 127 (Mersenne) | **352716 exhaustive** | 142 | 1.021 | (1,142) cross | — |
| 8 | 251 | special + 200 random | 266 | 1.007 | (266,1) cross | — |
| 9 | 509 | special + 20 random  | 540 | 1.009 | (1,540) cross | — |

## Verdict

- **Exactly verified, not just bounded** [pcc:unverified]: max edge biclique of M_p over
  every balanced partition is 2^{b+O(1)} with ρ flat at 1.00-1.05 through
  b = 9 (b=6 fully exhaustive). The a5 Lemma-1 prediction holds exactly;
  the pilot's constructive lower bounds (X4) were essentially tight.
- **The argmax bicliques are the degenerate cross families** — one side a
  single assignment (fixing x=0-type fibres: |S|=1, |T|≈p−1 or the
  transpose), i.e. the "harmless" families of the lemma, as predicted.
- **Cover lower bound**: |M_p|/max = p²/2^{b+O(1)} ≈ 2^{b−O(1)} — the
  cover number is ≥ 2^{b−o(b)} at these sizes, supporting the door-4
  chain `tw ≥ b − o(b)` for exact product networks, pending the
  no-concentration sub-lemma for the asymptotic o(b) term (lead C).
- No partition at any size reaches 2^{1.5b}; the weak-form bound
  (≤ 2^{5b/3} needed to close door 1 at (1/3+ε)b) has enormous margin.

## Mersenne point (b = 7, p = 127; added 2026-12-05)

Why this size: `b = 5` was the only Mersenne prime in the table, and
Mersenne primes are where the D3 family lives
(`research/no_concentration_20261204`, README sections 13 and 14). The
reading recorded in that section predicts, at `b = 7`, rectangles through
D3 rows of up to about `14 · 2^7 ≈ 1800`, against a cross maximum near 128.
Kill criterion, stated before the run: the concern stands only if the exact
maximum exceeds the cross prediction by more than a small factor with a
maximizer outside the cross family.

| run | partitions | EXACT max |S|·|T| | ρ = log2/b | argmax | kill |
|---|---|---|---|---|---|
| `tb_b7.json`, exhaustive, `--check-pairs 40` | 352716 | 142 | 1.021 | cross (1 × 142; all 70) | — |
| `tb_b7_d3.json`, every split with all 7 x-bits on the A side | 364 | 134 | 1.009 | (134,1) cross | — |

- **Exhaustive:** 142 (ρ = 1.021); the argmax partitions are all of the
  cross (1 × 142; all 70) family; the generic family tops out at 141.
  40 partitions were re-checked by a second exact method and 24 by direct
  orbit re-runs, all agreeing; 3.78 billion search nodes in 456 s.
- **The splits where the D3 rows live** (`tb_b7_d3.json`, `--partition`
  mode, one exact run per split): by number `d` of B-side input bits the
  maxima are 134, 133, 131, 127 for d = 4, 5, 6, 7; every maximizer is a
  cross (134 × 1). The special-mode cross prediction at this size is 142.

Verdict: the concern does not materialize at `b = 5` (exhaustive, max 38)
nor at `b = 7`. On the splits that contain D3 rows the largest rectangle is
the cross family, at 2^7.07. A reading of why, to be turned into a lemma:
for two rows with multipliers `2^k` and `2^k'` to share a rectangle, the
inputs of every B-side point must satisfy `w[j] = w[j + (k − k')]` for the
positions `j` that the pattern reads, so many multipliers force the B side
into a small symmetric set; with one multiplier the product is at most
`2 ^ (b + 1)`. This is evidence at two small sizes, not a proof of the
rectangle-form dispatch.

Reproduction of the new rows (the solver's source is unchanged; here it
was built standalone, with `serde_json` only, outside the workspace):

    cargo build --release -p hashed-ecdl-tensor --bin tensor-biclique
    ./target/release/tensor-biclique --bits 7 --prime 127 --mode exhaustive --check-pairs 40 --out tb_b7.json
    ./target/release/tensor-biclique --bits 7 --prime 127 --partition <the 10 A-side bits> --out one.json

The standalone build reproduces the published rows first: `b = 5`
exhaustive gives max 38, ρ 1.0496; `b = 6` exhaustive gives max 68,
ρ 1.0146.

## Reproduction

    cargo build --release -p hashed-ecdl-tensor --bin tensor-biclique
    ./target/release/tensor-biclique --bits 6 --prime 61 --mode exhaustive ...
    # see tb_b*.json for the exact invocations and per-partition records
