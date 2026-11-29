# Signed-matroid graph transfer to an ordinary prime-field curve

2026-11-29 · Result draft PR [#5487](https://github.com/isogeny-labs/crypto/pull/5487) (tracking PR [#5480](https://github.com/isogeny-labs/crypto/pull/5480)) · correctness control, no performance claim

![Two source paths and ordinary-control certified-log counts](TRANSFER.png)

Editable vector: [TRANSFER.svg](TRANSFER.svg). The diagram combines the path comparison and the one-control certified-log count. There is no timing graph because this run did not measure algorithm speed.

## Question and scope

Can the exact integer signed-matroid graph used in the Joux–Vitse extension-field pipeline consume natural relations from an ordinary generic elliptic curve over a prime field, reconstruct factor-base logarithms, and recover a public target? This control tests the row interface and replay. It does not test a 256-bit curve or an end-to-end speedup.

## Sources and prior work

- Joux and Vitse, [*Cover and Decomposition Index Calculus on Elliptic Curves made practical*](https://www-fourier.ujf-grenoble.fr/~viva/research/articles/CoverDecomp.pdf), describes a Weil-cover/decomposition attack for composite-degree extension fields, particularly `F_(p^6)`. Its cover supplies divisor objects to collect and descend. The paper does not supply that construction on a generic `E(F_p)`.
- Semaev, [*Summation polynomials and the discrete logarithm problem on elliptic curves*](https://eprint.iacr.org/2004/031.pdf), defines a prime-field index-calculus route, with its faster-than-rho conclusion conditioned on a sufficiently fast bounded-solution algorithm for the summation-polynomial equations. This control does not solve that equation problem.
- Kaarelson, [*A Fast Algorithm for Elliptic-Curve Discrete Logarithms*, version 2](https://github.com/kaarelkaarelson/fast-ecdlp/blob/main/v2/paper.pdf), claims a Las Vegas `p^{2/m+o(1)}` prime-field algorithm for fixed `m`, using a `p^{o(1)}` decomposition engine, random isomorphic models, and sparse linear algebra. Its `m >= 5` bound is below rho's `p^{1/2}` exponent, but the author's [version notes](https://github.com/kaarelkaarelson/fast-ecdlp/blob/main/v2/README.md) put the best proven crossover at `log2(log2 p) >= 6.292e7` and distinguish formalized components from paper-only analytic inputs. The repository's [statement-level audit](../../docs/ACTIVE.md) leaves independent engine verification open. This is an asymptotic literature route, not an empirical speedup of the graph adapter.
- Repository implementation: [signed matroid graph](../../src/cryptanalysis/jv_signed_matroid_graph.rs), [quadratic-divisor anchors](../../src/cryptanalysis/jv_anchored_descent.rs), and the [ordinary prime-field orbit collector](../../src/cryptanalysis/prime_orbit_index_calculus.rs). The latter already solves its two-term relations as a gain graph; its source-cost discussion distinguishes relation collection from log solving.
- Existing ordinary-curve comparison: [Prime31 B677 diagnostic](../prime31_graph_ecdlp_20261123/evidence/beat-rho-diagnostic-20261128/README.md) and [PR #5322](https://github.com/isogeny-labs/crypto/pull/5322). Those records are separate from this test and are not folded into a new timing claim.

## Control and method

The fixed seed `6` generated

| Field and curve | Subgroup and points |
| --- | --- |
| `p=932177`, `y²=x³+673835x+191599` | `r=932471`, cofactor `h=1` |
| `E(F_p)` with generic automorphisms `{±1}` | `G=(4,497409)`, public `Q=(669901,420604)` |

The generator's group order is certified by `generate_instance`; `factor` confirmed `p` and `r` prime. Since `#E(F_p)=932471`, its trace is `p+1-r=-293`, so the curve is ordinary. Repeated multiplication of `p mod r` through exponent 64 found no `1`, excluding embedding degrees at most 64. The curve is structurally generic but only 20 bits: it is a finite correctness control, not a security-strength instance.

The new opt-in [`certify_columns_signed_matroid`](../../src/cryptanalysis/prime_orbit_index_calculus.rs) maps an orbit ID to an opaque graph class and each ±1 ordinary row to one graph source. It replays every closed integer witness on the generator side modulo `r`, exports graph anchors, derives each anchored log by inverting its scale modulo `r`, and checks `[log]G` against the public factor-base point. The fixed-seed [unit test](../../src/cryptanalysis/prime_orbit_index_calculus.rs) captures native ordinary relation rows and compares every graph-derived log to the existing solver. It then decomposes `[a]G+Q` through those graph logs and accepts a recovered scalar only after `[d]G=Q`.

Run command (from repository root):

```sh
CARGO_PROFILE_TEST_DEBUG=0 CARGO_INCREMENTAL=0 \
  cargo test --locked --lib \
  signed_matroid_replays_ordinary_generic_rows_and_target -- --nocapture
```

## Result

The [retained test output](TEST-OUTPUT.txt) records **49 natural rows**, **30 graph vertices**, **20 emitted closed witnesses**, and **27 of 32 certified factor-base logs**. The native gain graph certified the same 27 logs, with identical values. The target recovery and elliptic replay passed. The focused test ran once and passed; 8512 unrelated library tests were filtered out. These are correctness counts, not a speed sample.

This establishes the graph engine's semantic compatibility with the ordinary unit-gain relation stream on this control. The existing native solver already handles this stream. The current adapter does not create relations faster, and it does not port the extension pipeline's quadratic-divisor descent. A cold comparison would need a distinct ordinary relation source or descent mechanism and a matched native solver and rho reference under a frozen protocol. This search does not provide a general prime-field speedup.

## Why the prime-field asymptotic claim does not transfer to this graph

Kaarelson's proposed source decomposes `R` into `m` factor-base points with `x < ceil(p^{1/m})`; a successful decomposition contributes an **m-term** relation to a sparse matrix. The claimed full cost is `p^{2/m+o(1)}`. At `m=2`, an edge-style graph row has exponent `1`; at `m=4`, the exponent is `1/2`; the claimed improvement over rho starts at `m=5` with exponent `2/5`. The signed-matroid adapter here accepts two-term ±1 rows, so it cannot replace the sparse matrix step of the `m >= 5` algorithm without a new higher-arity method. The paper's line graph of a clique is part of its counting-engine base case, not this factor-base relation graph. The author places its finite-size crossover vastly beyond usable curves; no performance prediction for a cryptographic prime-field target follows from the asymptotic exponent.

## Ceiling from an existing ordinary Prime31 source

The separate B677 M31 [11-round cold graph-control record](../prime31_graph_ecdlp_20261123/evidence/graph-15x-e2e-20261128/timing-e2e.jsonl) reports single-thread internal cold wall and its `g_sort_graph_replay` stage for each paired round. Its source SHA-256 is:

`9bc22bf8aecbccdff6bac55b36e5644211abab553bbe8965963f0cee480910ca`

The [original run report](../prime31_graph_ecdlp_20261123/evidence/graph-15x-e2e-20261128/README.md) identifies the frozen source and host. This is a reanalysis of retained records, not a new run or a comparison against a new rho arm.

![Actual cold wall and a hypothetical zero-cost sort, graph and replay stage, 11 rounds](STAGE_CEILING.png){ width=75% }

Chart source: [PGFPlots file](STAGE_CEILING.tex), [SVG](STAGE_CEILING.svg), and [paired derived values](stage-ceiling-paired.csv). The blue points are measured; the orange points are **hypothetical**. For each of the 11 `cand_t1` records, the orange value is `cold_wall_ms − g_sort_graph_replay_us / 1000`. The stage includes sorting and replay as well as graph rank, so removing all of it is deliberately more generous than replacing only the graph solver.

| Frozen B677 single-thread panel | Value | Status |
| --- | ---: | --- |
| Median internal cold solve | 82 ms | measured, 11 rounds |
| Median sort, graph and replay stage | 7.554 ms | measured, 11 rounds |
| Median per-round zero-stage cold floor | 73.789 ms | hypothetical, calculated from each round |
| Median paired actual/floor ratio | 1.102× | hypothetical upper ceiling for this frozen pipeline |

The paired ratio ranges from 1.089× to 1.158×. A faster graph backend alone therefore cannot produce a large whole-solver gain on this relation source. This bound does **not** apply to a different relation generator, a changed table, the later collection kernels, or the four-thread pipeline where graph work overlaps collection. It does not bound prime-field index calculus in general. The next technical dependency is a natural ordinary-curve relation source whose fully charged cold cost changes the dominant collection work; the repository's balanced projective S3/F4 successor is a separate, still conditional source investigation.

## Generic five-sum cost versus the algebraic oracle

Write `B = Θ(p^{1/5})` for the size of Kaarelson's signed-point factor base and assume a prime-order group of size `Θ(p)`. A direct generic `2+3` meet-in-the-middle enumerates `Θ(B³)` three-sums for its table, then `Θ(B²)` two-sums per sampled point. Even optimistically obtaining `Θ(B)` useful rows, its cold table plus queries cost `Θ(B³) = Θ(p^{3/5})`, before rank and target descent. Reusing the table across many targets changes the online accounting, but a cold single-target solve still pays for it. The [repository's optimized generic five-sum table](../prime_ksum_k5_20261028/README.md) uses a different tuned base and has a `p^{5/9}` cost law; its retained 36–48-bit counted fit is `0.547 [0.543, 0.554]` and it costs 9.7× and 11.0× its rho reference at 40 and 48 bits, respectively (`w=0`). These are generic-decomposition results, not Kaarelson's `p^{o(1)}` algebraic decomposition oracle. The missing practical step is an ordinary-prime-field relation finder that avoids the generic sum-table cost while producing enough independent five-term rows. [pcc:unverified]

## Graph review and unresolved checks

Checked `docs/index-calculus-scoreboard.html`, `docs/ic/progress-timeline.json`, `docs/performance-gains/`, and `figures/` for the canonical result surfaces. They are unchanged because this control yields no new measurement or verified broad-curve rule; the added ceiling only transforms an existing frozen B677 record. No `PCC-*` claim is recorded. A next experiment would have to price relation generation, graph processing, and target descent on the same arbitrary-coordinate ordinary targets, then compare complete cold solves against matched rho.
