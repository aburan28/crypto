# EXP-AMO-L3 — Additive-closure labeled factor base with alias quotient

## Lead record

- **Lead:** L3, additive-closure labeled factor base and exact alias-rank
  quotient.
- **Family:** Amadori-esque relation source.
- **Status:** `frozen_design_unrun`; no experiment, implementation or
  measurement in this PR. All locally added statements are
  `[pcc:unverified]`.
- **Shared contract:** [EXPERIMENTS.md](../EXPERIMENTS.md) §0; seeds in
  [SEED_MANIFEST.json](../SEED_MANIFEST.json); machine card in
  [EXPERIMENTS.json](../EXPERIMENTS.json).

## Objective and hypothesis

Given labeled APS points `R_i = [u_i]G + [v_i]Q`, close a small seed set
under group addition, giving every new point a known label equal to the sum
of its construction labels. The question is whether the additive structure
produces **non-alias informative** signed zero-sum triples beyond a
size-matched random labeled base, after quotienting the exact span of
relations forced by construction identities.

An alias relation is a signed point-incidence row in the span of the
construction trees of the closed factor base (for example
`R_X + R_Y - R_{X+Y} = 0`). Such rows have label sum `(A,B)=(0,0)` and carry
no target information. Any signed triple that passes the affine group check with `B != 0 mod r`,
`(A,B) != (0,0)` and incidence vector outside that exact alias span is
counted as a non-alias informative relation. A row inside the alias span,
even if its label expression simplifies nontrivially through cancellations,
is still an alias and is reported separately.

## Frozen fixtures and closure family

Use `P_toy` = `T101`, `T211`, `T1009` with fixed public `(E,G,Q)`.
For each fixture, seed size `a` is frozen as follows:

| Fixture | `a` | maximum `|F|` after `A ∪ (A+A) ∪ (A+A+A)` |
|:--|--:|--:|
| `T101` (`r=107`) | 3 | `3 + 3 + 1 = 7` |
| `T211` (`r=227`) | 4 | `4 + 6 + 4 = 14` |
| `T1009` (`r=1013`) | 6 | `6 + 15 + 20 = 41` |

For each fixture and seed replicate `seed_id ∈ {0,1,2}`, draw `a` seed
points with uniform labels `(u,v) ∈ Z_r²` from the `closure-seed` stream,
rejecting duplicate x-coordinates or the point at infinity and recording
rejections. Form

```
F = A ∪ {X+Y : X,Y∈A, X<Y}
      ∪ {X+Y+Z : X<Y<Z in A}
```

where `X<Y<Z` refers to deterministic seed draw indices, not group values.
Deduplicate points by exact curve coordinates, keeping the lexicographically
first construction tree for each distinct point and recording every
alternative expression that evaluates to the same point. The exact closure
size `s = |F|` is recorded for every replicate; it may be smaller than the
maximum if group collisions occur. No point is deleted or truncated after
the closure is built.

For the size-matched null arm at that replicate, draw 30 independent
random labeled bases of exactly `s` points using the `null-base` stream with
`logical_index = 0..29` (each point uniform `(u,v) ∈ Z_r²`, duplicate-x
rejection, record rejections). The null base has no construction identities,
so its alias row space is the zero space. Same arity (`m=3`), same closure
size `s`, same number of seeds/replicates, same triple enumeration and same
affine verification are used for both arms.

## Alias row space and exact triple enumeration

1. **Construction rows.** For each constructed point `Z = X+Y` (or
   `Z = X+Y+W` for a triple), add the signed point-incidence row over
   `Z_r^s`: `e_Z - e_X - e_Y` (or `e_Z - e_X - e_Y - e_W`). If an alternative
   expression tree produces the same point, add every difference between
   the trees' incidence rows. Apply row reduction over `Z_r` to obtain the
   exact alias basis `W` and `rank_alias`. Record all generating rows,
   duplicate/zero rows and rank transitions.
2. **Signed triple census (both arms).** Enumerate every unordered triple of
   distinct factor-base points `i<j<k` and all four sign patterns with the
   first sign fixed to `+1`:
   `(P_i, ±P_j, ±P_k)`. Check the affine group sum exactly; for every sum
   equal to `O`, compute the label sum
   `(A,B) = Σ ε_l (u_l,v_l) mod r` from the known labels and the signed
   point-incidence vector `v ∈ Z_r^s` (three entries `+1/-1`). Classify:
   - `alias`: `v ∈ span(W)` (verify by exact elimination); record;
   - `B=0`: checked zero-sum with `B ≡ 0 mod r`; uninformative, record;
   - `non_alias_informative`: `v ∉ span(W)`, `B != 0 mod r`,
     `(A,B) != (0,0)`; count and retain signs/indices/labels;
   - rejected/invalid: group sum not `O`, duplicate x, malformed label.
   Every accepted non-alias tuple is checked by an independent affine
   multiplication/sum replay; when `B != 0`, check
   `d = -A/B mod r` gives `[d]G = Q` for the fixed public target.
3. **Rank and yield.** For each arm record raw checked relations,
   information counts, `rank_alias`, `rank_raw` over `Z_r^s`, the quotient
   increment `rank_span(W∪R_informative) - rank_alias`, and the number of
   independent non-alias informative rows. The predeclared yield endpoint is

   ```
   Y = independent_non_alias_informative_rows / W_work
   W_work = field_adds + field_muls + field_invs + group_adds
            + hash_probes + rank_elimination_ops
   ```

   with every component also reported separately and no timing/GAE
   conversion. `Y` is a component-cost proxy for this exact enumeration,
   not an end-to-end speed claim.
4. **Controls.**
   - **Planted alias:** a signed triple realizing `X+Y-(X+Y)=O` must be
     checked and classified `alias`; its incidence row must reduce to zero
     in `W`.
   - **Planted non-alias:** a triple constructed from independently labeled
     seed points with a known checked group sum and `B != 0` must be
     accepted; engineered to lie outside `W`.
   - **`B=0` branch:** construct or find a checked tuple with `B=0` and
     require it to be retained as uninformative, not counted as
     informative.
   - **Sign/global-negation control:** flipping all three signs produces the
     same incidence vector up to an overall sign and must be deduplicated,
     not double-counted.
   - **Label permutation control:** permuting labels while keeping points
     fixed preserves the group zero sum set, changes only informative/A,B
     classification; record both.
   - Independent affine oracle for every triple outcome; never use the
     closure construction code as its own verifier.

## Charged ledger

Charge the seed/closure construction (point additions/doublings used to form
sums, label additions, dedup/hash probes, rejection draws), construction-row
building and elimination, every triple and sign pattern, every group sum,
label arithmetic, alias membership and rank update, independent replay and
target verification. For the null arm charge the `s` base points, label
construction, every triple/sign check and rank. Preserve failed attempts,
caps and all non-informative rows. Record the full result schema of
EXPERIMENTS.md §0 plus `rank_alias`, `rank_raw`, quotient rank, yield
components and per-null-base values.

## Frozen prediction and decision rules

- **Prediction:** raw zero-sum counts rise markedly with closure depth
  (positive control), but after the exact alias quotient and `B != 0`
  requirement, the non-alias informative yield per charged work ratio
  `R_cell = median(Y_closure) / median(Y_null)` is at most `1.05x` at all
  three cells, with no larger growth slope in `s`; the expected outcome is
  alias-only/no excess. A ratio below `0.95` with construction overhead is
  also a negative/obstructed outcome, not a success.
- **Negative/obstructed:** both planted controls pass, exact alias ranks
  are recorded, and the upper 95% confidence bound of `R_cell` is `<=1.05`
  at all three cells, or closure construction cost consumes any excess.
- **Positive gate:** both controls pass, the lower 95% confidence bound of
  `R_cell` is `>1.0` at three consecutive sizes, and a fresh held-out cell
  (not `P_toy` reused) or fresh seed confirms a growing non-alias excess;
  any positive is still only a relation-supply component finding, not an
  exponent or sub-rho claim.
- **Invalid/inconclusive:** alias rank cannot be computed exactly, triple
  census is capped/incomplete, controls fail, or shared-walk contamination
  is used. A too-small exact enumeration or timeout is a budget failure,
  not evidence of alias-only behavior.
- **Kill:** negative for this additive-closure family closes L3; it does
  not assert all additive combinatorics is useless.

## Implementation target and checks

Rust-first: exact field/curve arithmetic from `prime_fast` plus explicit
`u64`/`u128` or BigUint where `r` arithmetic requires; matrix row reduction
over `Z_r` (`r` prime in `P_toy`) with rank and membership checks by a
second independent route (e.g. sparse row reduction vs solve), and affine
replay outside the construction code. No F4/S3/cloud dependency is needed
for this exact enumeration. `#[cfg(test)]` must cover the planted alias,
planted non-alias, `B=0`, sign dedup and label permutation controls before
the full census. Commit source/protocol/manifest hashes before dispatch; no
benchmark/leaderboard/PCC update is authorized here.

## Source notes and claim limits

Existing `research/aps-coefficient-generation-20261123/README.md` reports a
shared-walk trivial-relation pattern and recommends independent block-local
walks; it does not perform additive closure or an exact alias quotient.
Atlas structured-base leads cover geometric/log-GAP bases and yield
conservation; this protocol tests only the additive-closure/alias-quotient
mechanism on `P_toy`. All predictions, thresholds and accounting proposals
are `[pcc:unverified]`.

## Run record (2026-12-14)

Full toy census executed locally in standalone Rust; controls pass, T211/T1009 meet negative CI condition, T101 inconclusive. A post-first-run charging change and both ledgers are disclosed in [run_20261214/L3/RESULTS.md](run_20261214/L3/RESULTS.md); treat as exploratory. Consolidated: [RUN_REPORT.md](run_20261214/RUN_REPORT.md). All results `[pcc:unverified]`.
