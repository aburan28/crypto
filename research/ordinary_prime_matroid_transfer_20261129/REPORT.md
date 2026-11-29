# Signed-matroid graph transfer to an ordinary prime-field curve

2026-11-29 · Result draft PR [#5487](https://github.com/isogeny-labs/crypto/pull/5487) (tracking PR [#5480](https://github.com/isogeny-labs/crypto/pull/5480)) · correctness control, no performance claim

![Two source paths and ordinary-control certified-log counts](TRANSFER.png)

Editable vector: [TRANSFER.svg](TRANSFER.svg). The diagram combines the path comparison and the one-control certified-log count. There is no timing graph because this run did not measure algorithm speed.

## Question and scope

Can the exact integer signed-matroid graph used in the Joux–Vitse extension-field pipeline consume natural relations from an ordinary generic elliptic curve over a prime field, reconstruct factor-base logarithms, and recover a public target? This control tests the row interface and replay. It does not test a 256-bit curve or an end-to-end speedup.

## Sources and prior work

- Joux and Vitse, [*Cover and Decomposition Index Calculus on Elliptic Curves made practical*](https://www-fourier.ujf-grenoble.fr/~viva/research/articles/CoverDecomp.pdf), describes a Weil-cover/decomposition attack for composite-degree extension fields, particularly `F_(p^6)`. Its cover supplies divisor objects to collect and descend. The paper does not supply that construction on a generic `E(F_p)`.
- Semaev, [*Summation polynomials and the discrete logarithm problem on elliptic curves*](https://eprint.iacr.org/2004/031.pdf), defines a prime-field index-calculus route, with its faster-than-rho conclusion conditioned on a sufficiently fast bounded-solution algorithm for the summation-polynomial equations. This control does not solve that equation problem.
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

## Graph review and unresolved checks

Checked `docs/index-calculus-scoreboard.html`, `docs/ic/progress-timeline.json`, `docs/performance-gains/`, and `figures/` for the canonical result surfaces. They are unchanged because this control yields no new measured performance comparison or verified broad-curve rule. No `PCC-*` claim is recorded. A next experiment would have to price relation generation, graph processing, and target descent on the same arbitrary-coordinate ordinary targets, then compare complete cold solves against matched rho.
