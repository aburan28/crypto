# Packing disjoint coarse failures

[Packing.lean](Packing.lean) · [Gate, axioms, fresh replay and digest](checks.txt)

Use Lean 4.34.1 with bundled Std. From the repository root run

```sh
tools/lean/proof-gate.sh research/pencil_sparse_20261212/proof/Packing.lean
```

For a separate kernel replay from this directory run

```sh
dest=$(mktemp -d)
lean -o "$dest/Packing.olean" Packing.lean
LEAN_PATH="$dest" leanchecker --fresh -v Packing
```

## Statement and interface with the paper

Through `obstruction` the file adapts [#8009](https://github.com/isogeny-labs/crypto/blob/daab42bcdf8a0e9101dbcde6e0a0c3fab66d1b7c/research/pencil_visibility_20261212/proof/Visibility.lean).
Given the unit arcs of a balanced interface in a rectangle of aspect at
most two, obtain a vertex-simple directed crossing. Starts lie on the
bottom or right within twice the length of the corresponding corner.
At least a third of the steps cross an outgoing primal edge.

The new theorem `Packing.packing` extracts at least a twelfth of the
length in charged arcs with pairwise disjoint resource sets. It retains
the start bound for counting. In particular

- `trace` recovers directed arcs from the reversed list of their tails.
  `collect` extracts the charged arcs from this very trace, with distinct
  origins, also checking membership in the original arc list.
- `half` selects a sublist of at least half the size with one Boolean
  value. Apply it first to direction and then to row parity.
- `uses` indexes a neighborhood by a block number and physical row
  relative to the rectangle. `separate` proves two distinct origins
  with the same direction and parity cannot use the same such pair.
  The formula is defined for all natural coordinates. The paper
  identifies the relevant indices for actual charged arcs.

The formal result is deterministic. The balance identity for the
primal cut, correspondence between neighborhoods and field coupons,
joint probability bound, sampler, lower bounds and cost estimates are
written arguments. No claim of end-to-end formalization.
