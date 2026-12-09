# p31 frontier re-validation and novel-mechanism negatives (2026-12-04)

Session deliverable for the prime-field ECDLP index-calculus programme at
p = 2^31 - 1 (curve y^2 = x^3 - 3x + 21, n = 2147487637).  Two questions:

1. Is the incumbent 1024-target frontier (anchor64, 48 anchors x 32 strides,
   B = 1536, ~111 ms charged on a loaded host) locally optimal in the
   parameters reachable without a structural redesign?
2. Is there a novel subexponential mechanism for prime-field ECDLP that is
   not the 2026 Akshima et al. / Liu-Zhang-Ren Boolean-tensor-contraction
   construction?

Answers: (1) yes, within measurement noise, on every lever tested; (2) none [pcc:unverified]
found - every accessible mechanism is measured or proved closed, and the open
doors are listed in `STATUS.md`.

## Frontier measurements (all on the real binaries)

B sweep at the incumbent 48-anchor split (`receipts/bsweep48.txt`, 5
interleaved rounds, 1024 targets):

| B (48 x strides) | charged median | setup ms | descent ms | trials/target |
|---|---|---|---|---|
| 1344 (28) | 91.9 ms | 26.5-30.1 | 52.3-66.3 | 1159.5 |
| **1536 (32)** | **70.7 ms** | 31.9-38.4 | 35.1-39.9 | 895.6 |
| 1728 (36) | 73.1 ms | 35.7-47.4 | 33.0-33.8 | 719.7 |
| 1920 (40) | 92.7 ms | 58.0-71.1 | 25.4-30.6 | 575.0 |

Anchor/stride split at fixed B = 1536: 32/48 uses 2.1% fewer descent trials
(877.1 vs 895.6) but loses the paired wall-time comparison (median 76.0 vs
69.6 ms over 5 rounds, `receipts/paired_4832_3248.txt`); closed within noise.

Compact pair table (`scripts/corpus_compact_patch.rs`, 2^21-slot open
addressing, 16 MiB): measured ~2x slower on setup and no better on descent
than the FxMap (hashbrown SIMD probing); reverted, kept for the record.

## Stale default in anchor64.rs (recommendation, not applied here)

`research/anchor64_20261201/anchor64.rs` and its generator default to
`anchors = 64, strides = 24`, while the recorded incumbent (RESULTS.md) is
`48 x 32`.  Sweeps run against the default measure a phantom 7-14% gain that
vanishes against the true incumbent.  Recommended one-line fix in both
`make_anchor64.py` and the generated `anchor64.rs`:

```rust
let mut anchors = 48usize;
let mut strides = 32usize;
```

Always pass `--anchors/--strides` explicitly until that lands.

## The m! penalty and why it does not apply to the frontier

A shared factor base makes the m-fold sum symmetric, so coverage is
1 - exp(-L^m/(m! n)) rather than 1 - exp(-L^m/n).  Measured at p = 2^31-1,
m = 3, B = 1290: independent shifted intervals 114/200 = 0.57 vs shared
27/200 = 0.135; ordered tuples vs distinct multisets 1.47 vs 2.9 per hit
target; end-to-end recovery with disjoint bands at p = 1009 and 65537
(`scripts/p31_sweep.sage`, `scripts/p31_pairs.sage`,
`scripts/p31_rank.sage`, `scripts/toy_disjoint.sage`).  The frontier,
however, is an m = 2 generator with an unordered pair graph (i <= j), so the
penalty never applied to it; the construction is neutral there.

## Novel-mechanism search (all closed)

- Non-enumeration m-sum over a prime-order group: no candidate; classical
  floor n^((m-1)/m) >= n^(1/2).
- Tree-decomposition contraction: multiplier constraint-graph min-fill width
  2.17 b (b = 3..12), so 2^{Omega(b)}.
- Hash-pruned branch and bound: the completion test is the last-term probe.
- Sparse-algebraic bases (x^L = 1): resultant degree 4L then 16L^2.
- Scaled/multi-scale intervals: the hashed base with beta = 0.
- Block additions per vertex: the degree bound gives k < 1.
- Constant-hash membership: a vertex evaluates it internally; edges unchanged.
- Addition formulas: 3M + 1S is near-minimal; the multiplier network is the lever.

## Published algorithms (verified separately)

The 2026 subexponential algorithms (Akshima et al. 2^{O(b/(log b)^{1/4})};
Liu-Zhang-Ren deterministic 2^{O(b/sqrt(log log b))}; Kaarelson p^{2/m+o(1)})
are conditional on the claimed ETH-refuting contraction and are galactic.
`REPORT.md` records an independent check of the proof chain and an end-to-end
toy implementation (p = 1009, 65537; m = 2, 3, 4), and `NOVELTY.md` records why
they do not satisfy a novelty requirement.

## Files

- `LEADS.md` - lead register, sections A-U, every door with its measurement.
- `STATUS.md` - resumable state, open doors A1/A2/C1/C3.
- `REPORT.md`, `NOVELTY.md` - published-algorithm verification package.
- `scripts/` - the Sage/Rust scripts behind every number above.
- `receipts/` - raw paired run logs and coverage/rank JSONL.

## Reproduce

```sh
cd research/anchor64_20261201
./anchor64 --p 2147483647 --seed 20261123 --anchors 48 --strides 32 --targets 1024
./anchor64 --p 2147483647 --seed 20261123 --anchors 48 --strides 36 --targets 1024

cd ../p31_frontier_revalidation_20261204/scripts
sage p31_sweep.sage          # coverage, shared vs disjoint, p = 2^31-1
sage p31_pairs.sage          # tuples vs multisets
sage p31_rank.sage           # rank per trial
sage toy_disjoint.sage       # end-to-end recovery with disjoint bands
```
