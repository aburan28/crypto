# Bond ranks of the recursive Semaev tensors (KB `KN-OPEN-007`, native test)

**Status**: measured; `[pcc:unverified]`. The question is
`crypto-autoresearcher:knowledge/open-problems/KN-OPEN-007.md`: whether the
intermediate bond tensors of the recursive Semaev resultant tree admit low-rank
factorisations over `F_p`, or are generically full (so rank-truncated
contraction degenerates to dense elimination).

- Runner: `examples/semaev_bond_rank.rs` (main crate; reuses the dense
  `cryptanalysis::semaev_prime_poly` builder, so the tensors are the same object
  the repository already checks).
- Receipt: `bond_rank_receipt.json`
  (`sha256 c0bbcd4bca943fc464d5a4f2a9f6320ae52d6c0eb422e68fc8f8edd8731f86b8`),
  reproduced bit for bit on a second run. Console log `bond_rank_run.log`.
- Streams: `SHA256("semaev-bond-rank-20261212/target/v1")` and
  `…/control/random/v1`.

```sh
cargo run --release --example semaev_bond_rank -- --zs 8 \
  --json-out research/semaev_bond_rank_20261212/bond_rank_receipt.json
```

## What is computed

For a fixed on-curve target `z = x(Q)`, `S_{m+1}(x_1..x_m; z)` is a coefficient
tensor of shape `(d+1)^m` with `d = 2^{m-1}`.  Its tensor-train (bond) ranks are
the ranks of its bipartite unfoldings, computed exactly over `F_p` by Gaussian
elimination.  All `2^m − 2` nontrivial bipartitions are measured for
`m = 2, 3, 4`, at `p ∈ {31, 127, 1009}` and eight frozen targets each: 528
(unfolding, target) rows.

## Result

| m | split | unfolding | rank | full rank |
|---:|---|---:|---:|---:|
| 2 | 1\|1 | 3 × 3 | 3 | 3 |
| 3 | 1\|2, 2\|1 | 5 × 25 | 5 | 5 |
| 4 | 1\|3, 3\|1 | 9 × 729 | 9 | 9 |
| 4 | **2\|2** | **81 × 81** | **15** | **81** |

- Every bond is **full** except the middle `2|2` split of `S_5`, where the exact
  rank is **15** against a maximum of 81 — a 5.4× deficiency that is identical
  at all three primes and at 23 of the 24 targets.
- The deficiency is structural, not accidental: `15 = 2d − 1` at `d = 8`, and
  the same formula gives `3` at `d = 2` (`m = 2`, also full there because
  `d+1 = 3`).
- One target in the sample is degenerate: `p = 31`, `z = 23` drops the `S_4`
  bonds to rank 3 and the `S_5` middle bond to rank 6.  It is recorded as a
  control, not folded into the generic figure.

## Controls

- Rank routine: a random `9 × 9` matrix returns rank 9, and a planted
  rank-3 tensor (three independent rank-1 terms) returns rank 3.  The first
  version of the planted control used `u vᵀ + u wᵀ + v wᵀ`, whose row space
  lies in `span{v+w, w}` and is therefore rank 2; the control was replaced and
  the routine passes both.
- Target sampling: targets are restricted to on-curve `x` with `rhs ≠ 0`.  An
  earlier sampled set included off-curve `z`, which this run records as
  degenerate rather than generic (it changed no conclusion here but it is a
  distinct object).

## Reading for `KN-OPEN-007`

- The exact object **does** compress at the middle bond: `d² → 2d − 1` at
  `m = 4`, so a TT/contraction representation is not automatically dense.
  This is the positive side of the open problem at these sizes.
- The open problem's optimistic criterion is a bond rank growing with exponent
  `< 1` in `d`.  `2d − 1` is linear, so it does not meet that criterion; it does
  sit below the ~1.979 dense composed-resultant exponent the note names as the
  bar to beat.
- The other bonds are full (`d + 1`), so a contracted evaluation still pays
  `(d+1)` on every leaf bond; the saving is confined to the middle bond until a
  larger arity shows otherwise.

## What is not measured, and why

`m = 5` (`S_6`) is the decisive size: it has a `2|3` middle split with maximum
rank `17² = 289`, so the `2d − 1` reading predicts 31 and a full rank would end
the lead.  The dense builder cannot reach it here: `summation_poly(5, z)` did
not complete in 900 s on this host (a single `S_6` evaluation takes about 50 µs,
but the dense builder interpolates `17^5 = 1,419,857` grid points and the run
was stopped).  The next step is therefore a **structured** computation of the
`2|3` unfolding that never materialises `S_6` — for example from the
`Res_X(S_3(x_1,x_2,X), S_4(X,x_3,x_4,x_5;z))` factorisation of the recursion.

## What is not claimed

No contraction algorithm, no recall statistic, no relation yield, no
smoothness or end-to-end ECDLP claim.  Ranks are exact algebraic facts about
coefficient tensors over the tested fields; the growth law in `m` remains open.
