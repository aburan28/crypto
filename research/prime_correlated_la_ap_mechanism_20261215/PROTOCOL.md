# PROTOCOL — mechanism of the AP-chain relation-matrix effect at m = 2: difference set (H1), walk coefficients (H2), row linkage (H3)

Frozen before any statistic of this study was measured (seeds: `SEEDS.json`). Follow-up to isogeny-labs/crypto#8170
(`research/prime_correlated_la_ap_followup_20261214`, merged), which found that `ap_chain` targets `R_j = R_0 + jT`
give a much smaller giant component than `iid` at every size (`d = −5.3 … −27.4`, 14–22 bits) and a rank deficit that
replicates in sign at every size, and that the order, selection and target-order controls did **not** explain it
("survives the controls"). The lead brief names three mechanisms that were never tested. Every number produced under
this protocol carries `[pcc:unverified]`; no `PCC-*` id is minted (no coordinate-input evaluator is built); no sub-rho,
solver, speed-up or NIST-size claim is made or implied. The cold end-to-end cost is **unknown, never zero**.

## Instances, factor base, matrix (exactly #8170)

`y² = x³ + 3x + b`, smallest `b ≥ 1` with prime order `r ≠ p`, generator `G` = smallest `x ≥ 1` with a nonzero
smaller-y root; recomputed and asserted by the binary. Factor base `V` = the first `n_cols` points with `x = 1, 2, …`
having a nonzero smaller-y root. A **row** records `R = s_i P_i + s_j P_j` over `±V` with distinct columns, first
coefficient `+1`, rows deduplicated; the per-target private column is dropped, so the **factor-base projection** `M_FB`
(rows × `n_cols`) is #8170's object. AP window `W = 16 · rows` consecutive targets `R_j = R_0 + [j]T`, `j = 1..W`,
visited in order; every decomposition of every probed target is harvested until the quota `rows` is reached (a window
exhausted before the quota is a recorded shortfall). `m = 2` only.

| p | bits | b | r | n_cols | rows | W | brief's `|V|(|V|−1)/(2r)` |
|---|------|---|-------|--------|------|---|--------------------------|
| 16381 | 14 | 12 | 16493 | 160 | 200 | 3200 | 0.771 |
| 65537 | 16 | 73 | 65983 | 260 | 325 | 5200 | 0.510 |
| 262147 | 18 | 16 | 262027 | 420 | 525 | 8400 | 0.336 |
| 1048573 | 20 | 20 | 1046993 | 700 | 875 | 14000 | 0.233 |
| 4194301 | 22 | 13 | 4196809 | 1200 | 1500 | 24000 | 0.171 |

(The brief's text quotes "≈ 0.06 at 22 bits"; its own formula gives 0.171. Neither value is used by any rule; the exact
probability `p_tin = |D_x|/p` of the difference set below is a deterministic instance constant, emitted by the binary as
`instances.json` and reported with the results.)

## The difference set

`D := { ±P ∓ P' : P, P' ∈ V }` (signed pair sums of the factor base; symmetric, because the harvest identifies `R` and
`−R`). `D_x ⊂ F_p` is the set of x-coordinates of its elements (a **pair hash** built once per instance, `n_cols²`
additions). Membership `T ∈ D` is tested as `x(T) ∈ D_x`. Consecutive targets can share a factor-base point *with the
same sign* only if `T ∈ D` (`lean/ApMechanism.lean`, `consecutive_same_sign_needs_diff`): if `R_j = εP_c + τP_b` and
`R_{j+1} = εP_c + τ'P_{b'}` then `T = τ'P_{b'} − τP_b ∈ D`.

## Carrier (the walk-coefficient setting of H2)

A fresh DLP target `Q = [x]G` (`x` uniform, stream `dlp_target`). Every harvested target `R_j = [k_j]G` is **carried**
by a pair `(a_j, b_j)` with `a_j + b_j x ≡ k_j (mod r)`, i.e. `R_j = [a_j]G + [b_j]Q`, and each decomposition row of
target `j` is augmented to `(FB row | a_j | b_j)` over columns `[P_1..P_n, G, Q]`: the **carrier matrix** `M_c`. Its
rank is computed by exact sparse elimination over `F_r`; `rank_gain = rank(M_c) − rank(M_FB) ∈ {0, 1, 2}`.

## Arms

- **(a) `ap_chain`** — reference, the #8170 arm: `T = [t]G`, `R_0 = [k_0]G` from #8170's own `ap_params` stream and
  root (so the target points and the matrix `M_FB` are byte-identical to #8170's: the A/A control). Carrier affine:
  `(a_j, b_j) = (a_0 + j·a_T, b_0 + j·b_T)` with `b_0, b_T` uniform (stream `carrier`), `a_0 = k_0 − b_0 x`,
  `a_T = t − b_T x`.
- **(b) `ap_chain_TinV`** — `T` forced into `D`: draw `P_1, P_2` uniform and distinct from `V` (stream `tinV`),
  `T = P_1 − P_2`. Same `R_0` as (a). Carrier affine as in (a).
- **(c) `ap_chain_ToutV`** — `T` forced outside `D`: `t = 1 + below(r−1)` from stream `toutV`, resampled until
  `x([t]G) ∉ D_x` (number of draws recorded). Same `R_0` as (a). Carrier affine as in (a).
- **(d) `iid`** — `R = [k]G`, `k` uniform, from #8170's `iid` stream and root (A/A against #8170). Carrier
  `(k − b x, b)`, `b` uniform per probe (stream `iid_carrier`).
- **(e) `ap_chain_noQ`** — the same targets and the same `M_FB` as (a) (asserted byte-identical); the Q column is
  removed and `T` given its own column, so `M_c = [M_FB | G | T]` carries row `j` as `(FB row | k_0 | j)` — the
  chain's own representation `R_j = [k_0]G + [j]T`. No Q column; rows expressed among factor-base points plus `T`.
- **(f) `ap_chain_randrep`** — the SAME target points and `M_FB` as (a) (asserted byte-identical), each target
  carrying a random valid representation `b_j` uniform per probe (stream `randrep`), `a_j = k_j − b_j x`.
- **(g) `er_null`** — matched shape: `rows` distinct weight-2 rows, columns uniform and distinct, signs uniform
  (stream `er_null`, new root). No carrier, no overlap statistics.

Arms (a)–(c) are paired on `R_0`; (a), (e), (f) are paired on the whole target set. Arms (e) and (f) have, by
construction, the factor-base projection of (a): the giant component and the `M_FB` rank **cannot** change in them;
what they test is the carrier matrix (H2). This is stated in the brief's own terms below.

## Statistics per matrix (frozen set; all exact integers or exact ratios)

Factor-base projection: `rank_uf` (identity I of #8170), `rank_gauss` (exact elimination over `F_r`; a mismatch with
`rank_uf` voids the cell), `rank_per_row`, `giant` (largest component, columns), `components`, `balanced`,
`cols_touched`, `distinct_pairs`, `core_rows`, `probes`, `dup_targets`, `shortfall`, `targets_used`,
`max_rows_per_target`. Carrier: `rank_full` (null for `er_null`), `rank_gain`. Linkage, with `S_j` the set of factor-base
columns of target `j`:
- `overlap_rate` — **the new statistic**: mean over consecutive probed targets `(j, j+1)` both having ≥ 1 row of
  `|S_j ∩ S_{j+1}| / |S_j ∪ S_{j+1}|` (fraction of factor-base points shared);
- `overlap_count` — mean of `|S_j ∩ S_{j+1}|` over the same pairs (= #8170's `consec_overlap`, A/A comparable);
- `link1_frac` — fraction of rows whose target's successor `j+1` was probed and which are **1-step linked** to a row of
  `j+1` (share a column with the same sign, the other terms differing by `±T`; #8170's link relation at lag 1);
- `link_frac` — the same over all lags `|k| ≤ W` (#8170's post-hoc linked fraction, pre-registered here);
- `orbit_degree` — mean number of `P_v` with `P_v ∓ P_u = [±k]T` for some `1 ≤ k ≤ probes` (#8170's orbit degree);
- `t_in_diffset` (0/1), `k1_linkable` = #{P ∈ V : P + T ∈ ±V}, `toutv_draws`.
Costs: harvest group additions, field multiplications, inversions (setup and harvest separately), the pair-hash build
cost, and the resampling cost of (c) — same binary, same counters; no solver exists, so `C_LA`, `C_descent`,
`C_recovery`, `C_cold` are **unknown**.

## Design

Primary panel: 10 seeds per `(p, arm)` (reps 0–9) — **decides**. Confirm panel: 10 further seeds (reps 10–19), run
after the primary panel is read, reported separately, decides nothing. `d = (mean_a − mean_b)/√((sd_a² + sd_b²)/2)`
with n−1 standard deviations exactly as in #8170; a decision rule reads `|d| ≥ 3`; Welch t and a permutation p
(10 000 label shuffles, add-one corrected) are reported and never decide. p-values are read against the A/A counts.

## Pre-registered predictions, falsifiers and decision rules (primary panel)

- **R0 — replication and A/A gate.** `ap_chain` vs `iid` on `giant`: `d ≤ −3` at ≥ 4 of 5 sizes; and the crate test
  reproduces #8170's committed per-cell receipts (`rows_sha256`, `rank_uf`, `giant`, `probes`, `t_scalar`,
  `start_scalar`) for all 50 `ap_chain` and all 50 `iid` primary cells. If R0 fails, every rule below is reported as
  descriptive only and the decision is `not replicated`.
- **P1 (H1, difference set).**
  - P1a *tracks*: `|d_giant(a, iid)|` is non-increasing from 14 to 22 bits as `p_tin` falls.
  - P1b *forced in*: `d_giant(b, iid) ≤ −3` at 5 of 5 sizes.
  - P1c *forced out* (the brief's falsifier): `|d_giant(c, iid)| < 3` at 5 of 5 sizes.
  - Within (a): `giant/n_cols` of cells with `t_in_diffset = 0` against cells with `t_in_diffset = 1`: H1 predicts
    `|d| ≥ 3`; reported per size where both classes have ≥ 2 cells.
  - **H1 verdict**: `identified` iff P1a ∧ P1b ∧ P1c; `excluded` iff `d_giant(c, iid) ≤ −3` at ≥ 3 of 5 sizes
    (the effect survives with `T ∉ D`); otherwise `not supported`.
- **P2 (H2, walk coefficients).** Literal form: (e) and (f) remove the rank deficit (`|d_rank(X, iid)| < 3` at ≥ 4 of
  5 sizes on `rank_uf`) but not the giant-component effect (`d_giant(X, iid) ≤ −3` at ≥ 4 of 5). Because (e) and (f)
  share `M_FB` with (a) by construction, the literal form is decided by (a) alone and cannot favour H2; it is reported
  as such. Carrier form (what H2 can actually act on): the affine carrier columns are absorbed into the column space
  of `M_FB`, i.e. `rank_gain(a) = rank_gain(e) = 0 < 2 = rank_gain(f) = rank_gain(d)`; read as
  `d(rank_gain, a vs f) ≤ −3` at 5 of 5 sizes.
  - **H2 verdict**: `excluded as the mechanism of the factor-base effect` iff (a) shows the giant effect (R0) —
    a carrier-column mechanism cannot act on a matrix that has no carrier columns; the carrier-form claim is reported
    as its own statement (`carrier claim supported` / `not supported`).
- **P3 (H3, row linkage).** `d_overlap_rate(b, iid) ≥ 3` at 5 of 5 sizes (consecutive AP targets share more
  factor-base points than iid when `T ∈ D`), and `link1_frac(c) = 0` in every cell (harness assertion), and
  `|d_giant(c, iid)| < 3` at 5 of 5 (no effect without same-sign linkage).
  - **H3 verdict**: `identified` iff all three hold; `excluded` iff `link1_frac(c) = 0` everywhere and
    `d_giant(c, iid) ≤ −3` at ≥ 3 of 5 sizes (the effect exists with zero same-sign linkage); otherwise
    `not supported`.
- **O (orbit mechanism, the alternative pre-registered from #8170's post-hoc section).** Rows are linked through
  weight-2 relations of `[k]T` for *all* small lags, not only `k = 1`; its quantitative fit is
  `orbit_degree ≈ 4 · probes · n_cols / r`. `supported` iff (i) `d_giant(c, iid) ≤ −3` at 5 of 5, (ii)
  `|d_link_frac(c, a)| < 1` at 5 of 5, (iii) `|orbit_degree − 4·probes·n_cols/r| / (4·probes·n_cols/r) < 0.10` in
  every size for (a) and for (c), (iv) `link1_frac(c) = 0` everywhere. Descriptive (decides nothing): the
  across-arm relation between `giant/n_cols` and `link_frac` over the 15 AP cells × 10 reps.
- **Decision vocabulary** (frozen): `mechanism identified (name, quantitative fit)` if exactly one of H1, H3, O is
  `identified`/`supported` and H2 is excluded; `several mechanisms` if more than one is; `none identified (what was
  excluded)` if none is; `not replicated` if R0 fails.

## Stop condition, honesty

Every cell completes within 300 s wall, single thread, `taskset -c 27`, < 4 GB RSS, or is recorded **censored** with
the resource that broke. No seed is replaced and no cell re-rolled after outcomes are seen. Toy sizes 14–22 bits, one
curve per size, one factor-base shape per size. Related, not duplicated: #8125 (rational-graph bases), #8148 and #8170
(controls). Differences from the brief, listed: (1) the brief's `|V|(|V|−1)/(2r)` value at 22 bits is quoted as 0.06
but computes to 0.171 — both are reported, neither decides; (2) `V − V` is taken over `±V` (the harvest's own
identification) and is therefore symmetric; (3) arm (e) is made precise as `[M_FB | G | T]` with carrier `(k_0, j)`;
(4) the carrier rank `rank_full` and `rank_gain` are added so that H2 has an object to act on; (5) the literal P2 is
decided by construction, so its carrier form is the one read; (6) the overlap statistic is the Jaccard fraction
(`overlap_rate`) with #8170's count kept beside it.

## Pre-measurement corrections (2026-12-18T01:05Z, appended before any panel was run; no rule, seed or instance changes)

Written while the harness was being built, from unit tests on single cells, before either panel ran. They
correct three statements above; every rule, threshold, arm, seed and instance stays as frozen.

1. **The difference set includes the diagonal.** `D := { ±P ± P' : P, P' ∈ V }` with `P = P'` allowed
   (`T = 2P` is a signed pair sum; `P − P = O` is skipped). The lemma `consecutive_same_sign_needs_diff`
   allows `P_{b'} = P_b` with opposite signs, so the diagonal belongs to `D`; `k1_linkable` is therefore
   counted over `±V` (`#{u ∈ ±V : u + T ∈ ±V}`), and `k1_linkable > 0 ⇔ T ∈ D` exactly (unit test
   `k1_linkable_matches_membership`). The pair hash costs `n_cols²` additions, not `n_cols(n_cols − 1)`.
2. **A valid carrier adds at most one rank, not two.** The P2 carrier form above expects
   `rank_gain(f) = rank_gain(d) = 2`. That is wrong for every *valid* carrier `a_j + b_j x ≡ k_j`: the
   vector `k = (k_{j(r)})_r` is orthogonal to the left null space of the factor-base block for any target
   schedule in `⟨G⟩` (apply the point identity `Σ_r y_r ε_r R_{j(r)} = O`, i.e. `[Σ_r y_r ε_r k_{j(r)}]G = O`,
   to a null vector `y`), and `g = k − x·q`, so the two carrier conditions on a null vector are dependent
   (`y·g = −x·(y·q)`). Hence `rank_gain ≤ 1` always; `rank_gain = 0` exactly when `q ⊥ ker` as well — true
   for the affine AP carrier (`q = b_0·1 + b_T·ι` and the AP null space is orthogonal to `1` and `ι`), false
   for a random valid representation (arm f) and for iid (arm d), which add exactly 1. The corrected
   expectation is `rank_gain(a) = rank_gain(e) = 0 < 1 = rank_gain(f) = rank_gain(d)`. The frozen rule that
   reads this (`d(rank_gain, a vs f) ≤ −3` at 5 of 5 sizes) is unchanged and still separates the two cases.
   Unit test: `affine_carrier_is_absorbed_and_valid_carriers_add_at_most_one` (p = 16381, rep 0).
3. **Disclosure.** The harness self-check `a_smoke_cell_runs_and_identity_i_holds` runs every arm on
   `(p = 16381, rep 0)` and asserts only identity I, no shortfall and the `rank_gain` values 0/1. No other
   statistic of any arm was read before this note was written, and no cell of either panel had been run.

4. **`p_tin` normalization (2026-12-18T01:40Z, still before any panel).** `p_tin` is the fraction of ±classes
   covered by `D_x`: `|D_x| / ((r − 1)/2)` (there are exactly `(r − 1)/2` classes, one per x-coordinate
   carrying a point; every element of `D_x` is such an x). The text above wrote `|D_x|/p`, which is the same
   ordering across sizes and differs by a factor `< 1.01`; no rule reads its value, only its ordering (P1a).
   The exact instance constants (`results/instances.json`, deterministic, emitted by `apm instances`):
   `p_tin = 0.9561 / 0.8759 / 0.7433 / 0.6100 / 0.4966` at 14/16/18/20/22 bits against the brief's formula
   `0.7712 / 0.5103 / 0.3358 / 0.2337 / 0.1714` — the signed pair sums of the x-interval base cover far
   more classes than a uniform-collision model predicts. Both columns are reported.
