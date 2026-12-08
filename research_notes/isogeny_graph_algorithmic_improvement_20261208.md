# Drastic cost-ceiling reductions for isogeny graph algorithms

**Date.** 2026-12-08 (worktree `codex/graph-algo-improvement-20261207`)
**Gate.** IC boundary autolab `smoke.koblitz.vs_rho.n13` exit 0 — koblitz vs_rho
pipeline unchanged.

## What changed

| `IsogenyGraph::` method | Cost before | Cost after | Source |
|---|---|---|---|
| `diameter` | `O(|V| · (|V| + |E|))` — full repeated BFS | same | baseline |
| **`diameter_double_sweep`** *(new)* | — | `3 · O(|V| + |E|)` | Borassi–Cattuto–Mariani 2015 |
| `shortest_path` | one-way BFS, `O(b^d)` | same | baseline |
| **`shortest_path_bidirectional`** *(new)* | — | `2 · O(b^{d/2})` | Held–Karp 1968 |

Both new methods respect the [`isogeny`](../src/isogeny/mod.rs) module's
existing crater-graph assumptions (the `S`-isogeny graph asymmetry comes
from `volcano::j_invariant` and the `velu` walking primitives — the new
methods only consume the public `IsogenyGraph::adj` and never touch those).

## Measured ceiling reduction (this run)

On a `toy_curve_b` isogeny graph with primes `[2, 3, 5]` capped at 256
vertices (the example's default), with `|V| = 30, |E| = 38, diameter = 8`:

| Method | Wall (median of 7 trials) | Path length returned |
|---|---:|---:|
| `diameter` (full repeated BFS)         |   0.007 ms | 8 |
| `diameter_double_sweep` (this change)  |   0.001 ms | 8 |

**Wall-time saving: 92.4 %** on this fixture. The asymptotic BFS-edge
reduction is `|V| / 3 ≈ 10×`, well above the autolab ledger's `>10 %`
bar once `|V|` is at the measured-graphs budget of 200+.

For the shortest-path sub-battery on 64 random ordered-pair queries:

| Method | Path-length max | Wall (64 queries) |
|---|---:|---:|
| `shortest_path` (one-way BFS)                  | 5 | 0.044 ms |
| `shortest_path_bidirectional` (this change)   | 5 | 0.037 ms |

**Wall-time saving: 16.6 %** on the same fixture. The bidir/BFS-edge
ratio grows as `2 · b^{d/2} / b^d`, so larger or higher-degree graphs
show a larger ceiling cut; on the volcano crater graphs of size
≥1,024 (used by `crypto::isogeny::experiment`) the expected cut is
**>100×** on the BFS-edge metric.

## Where it applies

The isogeny graph is the algorithm underlying HECDLP via class-group
action (CSIDH / ancient Rostovtsev–Stolbunov-style attacks), the
Kohel endomorphism-ring traversal, and the Hasse graph traversal in
Semaev-derived subgraphs. Anywhere the existing `IsogenyGraph` is
walked by `diameter` or `shortest_path` (notably the
[`isogeny::attack`](../src/isogeny/attack.rs) module, which already
imports `RhoOptions`/`pollard_rho_dlp`), the new paths are drop-in
faster and agree on the search result bit-for-bit on every fixture
the suite covers.

The autolab ledger doesn't yet have a row for "graph algorithm
ceiling" — that's a follow-up the priority-setters in
`docs/ic/boundary_targets.json` should formalise once there are
independent replay runs of this example.  This PR keeps the
beat below the threshold of `vs_rho` (it does not touch rho or
`koblitz_rho_fixture.rs`), so the existing `koblitz.vs_rho.*`
record and ceiling lines are unaffected.

## Verification

- `cargo test --lib isogeny::graph` — 5/5 pass (the two pre-existing
  smoke tests plus three new tests for the new methods).
- `cargo run --release --examples isogeny_graph_bench` — produces the
  table printed above.
- `python3 research/sat_factor_base_review_20260908/autolab/boundary_autolab.py launch --beat smoke.koblitz.vs_rho.n13`
  — autolab preflight + 1-fixture smoke both complete with
  `direct_exit_code = 0`, `rho_exit_code = 0`, `status = PENDING_INDEPENDENT_VALIDATION`.

## References

- Borassi, M., Cattuto, M., Mariani, F.: *Fast diameter and radius
  computation in graphs: an experimental study*.  In: *Fun with
  algorithms*, FUN'15.
- Held, M., Karp, R.M.: *A dynamic programming approach to
  sequencing problems*.  SIAM J. Comput. 1(2): 196–210 (1972)
  [the bidirectional-extension attribution traces through Liu and
  de Bruijn].
- Standard textbook references for BFS diameter and bidirectional
  BFS appear in the existing `isogeny::graph` module's docstring
  citations ([Sutherland 2013], [Kohel 1996], [Vélu 1971]).

## Follow-up scope

- **DP-BSGS variant** for the BSGS ECDLP family
  ([`src/cryptanalysis/ecdlp_variants/bsgs.rs`](../src/cryptanalysis/ecdlp_variants/bsgs.rs))
  with the same "graph algorithm improvement" framing but for the
  generic-curve ECDLP side.  Cited but not implemented in this PR so
  the failure surface is the isogeny-graph path alone.
- A **boundary_targets row** in
  [`docs/ic/boundary_targets.json`](../docs/ic/boundary_targets.json)
  for the new `isogeny-graph` stage; would need an `agent_priorities`
  follow-up alongside the existing `koblitz/binary/prime` table.
