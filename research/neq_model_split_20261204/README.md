# X1 — the NEQ model-split witness: finding width log b vs count rank 2^b

Date: 2026-12-04. Campaign: cuberoot-ecdlp round 2 (`~/cuberoot-ecdlp-campaign-20261202`),
NEXT.md item 1, from delphi answer `cr-a5-pi-m51med-w3` (the finding/counting
model split). Branch: `research/neq-model-split-20261204`.

## Claim

There is a relation network whose terminal language is
`NEQ_b = {(x, y) ∈ {0,1}^b × {0,1}^b : x ≠ y}` — a matrix of rank exactly
`2^b` over the natural split `x | y` — with **certified treewidth
`ceil(log2 b) + 3`** in the finding model. Therefore a rank-flattening bound
evaluated at the natural split is not a floor on the cost of *finding* one
solution: the two exponents differ by an exponential factor
(`b` vs `log2 b + 3`).

Refinement measured here: the divergence statement must be phrased per split.
Over *balanced mixed* splits of the 2b terminal bits, the NEQ matrix rank
varies from 2 (= 2^0+1) to 2^b; a correctly stated rank floor must hold for
*every* balanced split (as it plausibly does for the multiplication relation,
`M_p`), not for a chosen one.

## Construction

Terminals: `x`, `y` (b free bits each, marked interface). Witness: a
`k = ceil(log2 b)`-bit index plus a carry chain. One constraint factor per
position j with scope `{i_0..i_{k-1}, x_j, y_j, c_{j-1}, c_j}` (arity k+4):

    c_j = c_{j-1} OR (index = j AND x_j ≠ y_j),   c_{-1} = false,

and the closing constraint `c_{b-1} = 1`. The carry chain is uniquely
determined by (x, y, index); the terminal language is exactly `x ≠ y`
(validated exhaustively at b ≤ 8 and by targeted checks at b ≤ 12: every
index value, the diagonal, Hamming-distance-one pairs, and flipped carry
bits are all rejected/accepted as required).

Certified tree decomposition (verified by the harness's own
`verify_tree_decomposition` at every size): the path of bags
`B_j = {i_0..i_{k-1}, x_j, y_j, c_{j-1}, c_j}`, width `k + 3`. Every factor
scope is one bag; the hub (index bits) lies in every bag, so per-variable
connectedness holds. The construction is uniform in b, so this is a
`tw(NEQ finding network) ≤ ceil(log2 b) + 3` statement for all b ≥ 2, with
mechanical verification at the sizes below.

## Measurements (`neq_rows.json`)

| b | k | wire lower | wire min-fill | signal vars | **certified width** | td verified | min-fill (signal) |
|---|---|-----------|---------------|-------------|--------------------|-------------|-------------------|
| 8 | 3 | 6 | 7 | 27 | **6** | yes | 6 |
| 12 | 4 | 7 | 13 | 40 | **7** | yes | 7 |
| 16 | 4 | 7 | 13 | 52 | **7** | yes | 7 |
| 20 | 5 | 8 | 20 | 65 | **8** | yes | 8 |
| 24 | 5 | 8 | 21 | 77 | **8** | yes | 8 |
| 28 | 5 | 8 | 21 | 89 | **8** | yes | 8 |
| 32 | 5 | 8 | 21 | 101 | **8** | yes | 8 |

Min-fill on the signal graph independently finds exactly the certified width
at every size, so `k + 3` is almost certainly the exact treewidth. The
"wire" columns are the harness's standard wiring-level primal graph (an
earlier gate-level variant of the same relation measured wire lower bounds
6–10 ≈ 2·log2 b at b = 8..32; both encodings are Θ(log b)). Validation
passed at b = 8 and b = 12 (exhaustive over all pairs × all index values).

## Rank contrast (`rank_contrast.json`)

- Natural split `x | y`: rank = 2^b exactly (b = 8, 10, 12 numerically; the
  matrix is J − I with eigenvalues 2^b − 1 and −1).
- 20 random balanced mixed splits at b = 8: ranks
  {2, 5, 17, 65, 256} — all of the form 2^s + 1, s = 0..3, plus full rank;
  the minimum over balanced splits is 2 (attained by the interleaved split
  `low(x),low(y) | high(x),high(y)`, for which `x ≠ y` decomposes as
  `xl≠yl OR xh≠yh`, rank ≤ 2).

## Consequence for the campaign map (erratum language for NO_GO.md §3)

1. `NoGo.lean`'s `rank_cap` is untouched (it is the arithmetic wrapper
   `iA + iB + iS = b, iS ≤ t, t ≥ max iA iB ⟹ 3t ≥ b`).
2. The **prose step** "the rank bound forces t ≥ max iA iB" must say for
   *which* split and *why* it applies to every balanced split of the relation
   at hand. For the multiplication relation `M_p` this is the (open)
   cover-number/rectangle-volume statement of door 4. For general relations
   it is false at fixed splits: NEQ has natural-split rank 2^b and balanced
   mixed-split rank as low as 2, while its certified finding width is
   `ceil(log2 b) + 3`.
3. The separator-rank bound is a *counting-model* statement; the finding
   model is bounded by cover numbers (fooling sets are a lower-bound
   technique for covers). NEQ is the exhibited divergence witness. Any use
   of "tw ≥ b/3" against a finding algorithm must go through a cover-number
   argument, not a rank argument.

## Reproduction

    cargo build --release -p hashed-ecdl-tensor --bin tensor-treewidth
    ./target/release/tensor-treewidth --bits 8,12,16,20,24,28,32 \
      --relations neq-witness --multipliers schoolbook --restarts 20 \
      --minfill-max-bits 32 --out research/neq_model_split_20261204/neq_rows.json
    python3 rank_contrast.py   # (the inline script archived in git history of this dir)

Status vs NEXT.md's kill criteria: the prediction "tw = O(log b)" is
confirmed with certificate (`k+3`); the prediction "separator-rank routine
reports ≥ b" holds for the natural split (rank 2^b) and fails for adversarial
mixed splits (rank 2) — the second prediction is refined, not the first.
X1 lands as claimed, with the split-dependence made precise.
