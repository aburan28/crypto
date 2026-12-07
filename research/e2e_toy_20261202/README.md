# End-to-end toy ECDLP via index calculus (2026-12-02)

Two implementations, same pipeline, different scales:

- `e2e_toy_ecdlp.sage` — Sage reference at bits 12/16 (dense Gaussian
  elimination over F_r);
- `e2e_toy.rs` — standalone Rust at bits 20/24/26/28 (hash-table MITM,
  spanning-tree dlogs, no dense linear algebra);
- `gen_curves.sage` — emits `bits p a b r gx gy k` lines for prime-order
  curves.

Pipeline: random prime-order curve over F_p; factor base = all points with
`x < 2^{bits/2}` (both signs, ~sqrt(r) points); relations `uP + vQ = A1 + A2`
by meet-in-the-middle over the factor base; dlogs; verification of every
recovered dlog and of `k`.

## Runs

| bits | impl | \|FB\| | relations | result | time |
|---:|---|---:|---:|---|---:|
| 12 | Sage | 72 | 225 | verified | 1.1 s |
| 16 | Sage | 250 | 850 | verified | 16.3 s |
| 20 | Rust | 1008 | 3754 | verified | 1.8 s |
| 24 | Rust | 3986 | 16868 | verified | 34.6 s |
| 26 | Rust | 8386 | 40184 | verified | 150.9 s |
| 28 | Rust | – | – | running | – |

Each row printed `k_ok=true bad_dlogs=0` (bits 20/24/26) or `E2E OK`
(bits 12/16). Time grows like `r`: `|FB|` relations times `|FB|` lookups per
relation, i.e. the honest `sqrt(r)` MITM oracle.

## Two pipeline bugs found by running it at scale

1. **Disconnected relation graph.** With 2-term relations the dlog matrix is a
   graph incidence matrix; a disconnected graph leaves a per-component shift,
   the rank is short by the number of components, and verification fails.
   Fix: collect until the relation graph is connected.
2. **Parity gauge.** Even connected, 2-term relations determine the dlogs only
   up to an alternating shift `d_i -> d_i + chi_i * c` (the tree is bipartite,
   so `d_i + d_j` is invariant). The tree recursion implicitly set `c = 0`,
   which made *every* dlog wrong at bits=20 despite `k` being right. Fix:
   carry the tree parity `chi`, add `c` as a second unknown beside `k`, and
   solve a 2x2 system from two non-tree relations. After the fix: `bad_dlogs=0`
   at 20/24/26.

## Reproduce

```
sage gen_curves.sage > curves.txt
rustc -O e2e_toy.rs -o e2e_toy && ./e2e_toy < curves.txt
# or: sage e2e_toy_ecdlp.sage 12,16
```

Bit size is a CLI/file parameter; cost grows as `r`, so larger sizes need a
faster field layer, not a different algorithm — the oracle is the bottleneck
and is exactly the `sqrt(r)` object the campaign's negative results concern.
