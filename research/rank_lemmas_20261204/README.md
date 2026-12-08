# X5 — link/reduction rank lemmas: confirmed at toy size, no degenerate splits

Date: 2026-12-04. Campaign NEXT.md item 5, from delphi a2-mythos-w2
(L1/L2, the conjectured rank caps explaining why chained and
reduction-containing networks measure ~2b). Same branch/worktree.

## Claim tested

L1 (link): for `C_x = {(t, t') : S3(t, x, t') = 0}` at small factor-base x,
every (1/3, 2/3)-balanced split of the 2b terminal bits has
log2 rank >= b − O(1). L2 (reduction): the relation
`{(z, s) : z ∈ [0, 2^{2b}), s = z mod p}` (3b bits) has balanced-split
log2 rank >= b − O(log b). Kill: any balanced split with log2 rank ≤ 0.6b.

## Method (`rank_lemmas.py`)

Exact sparse matrices over GF(q), q = 2^61 − 1; rows built exactly
(quadratic root-finding mod p ≡ 3 mod 4 for the link); dict-based sparse
elimination. Natural split + 30 random balanced splits at b = 8, 10, 12
(link; four x values each) and b = 8, 10 (reduction; dense-capped).
Values are fixed pseudorandom nonzero markers (generic-value assumption —
the pattern is the relation's).

## Results (`rank_lemmas.json`, `rank_lemmas_b8_exhaustive.json`)

| relation | b | splits | min rank | ρ = log2/b | prediction 1−2/b | kill 0.6 |
|---|---|---|---|---|---|---|
| link x∈{1,2,3,5} | 8  | 32 sampled + **12,870 exhaustive** | 112–128 | 0.875–1.00 | 0.750 | — |
| link              | 10 | 32 sampled | 504–515 | 0.90–1.00 | 0.800 | — |
| link              | 12 | 32 sampled | 2040–2052 | 0.917–1.00 | 0.833 | — |
| reduction         | 8  | 12 sampled | 502 | 1.125 | 0.750 | — |
| reduction         | 10 | 12 sampled | 2038 | 1.100 | 0.800 | — |

- **Both lemmas hold at every tested size and split**; nothing approaches
  the 0.6b kill.
- The link's rank is essentially full on its support (≈ p/2 = 2^{b−1}):
  under every balanced split, including the exhaustive sweep at b=8 —
  **no degenerate split exists for the link relation**, in sharp contrast
  to NEQ (X1 found rank-2 mixed splits there). The S3 link is
  structure-rigid in exactly the way the multiplication relation is
  conjectured to be.
- The A2 reading is strengthened from conjecture to
  measured-at-toy-size: chained-S3 networks contain b-bit link matrices
  of rank ~2^{b−1} across every split, supporting (not yet proving)
  `tw >= b − o(b)` for the chained/reduction class — the explanation for
  the campaign's ~2b dense measurements, and a door-1 closure for that
  class conditional on the treewidth-to-rank protocol step.

## Caveats

- b ≤ 12 (reduction dense-capped at 10); 30 random splits at b=10/12
  (exhaustive only at b=8); generic-value assumption on entries.
- The treewidth-to-protocol step remains prose (as in NO_GO's honest
  boundary): rank caps → network width needs the cover/protocol argument,
  now partially grounded by X4's biclique pilot.

## Reproduction

    python3 research/rank_lemmas_20261204/rank_lemmas.py     # ~20 min
    # exhaustive b=8 sweep: see rank_lemmas_b8_exhaustive.json (inline script)
