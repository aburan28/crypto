# Mechanism of the AP-chain relation-matrix effect at m = 2: difference set (H1), walk coefficients (H2), row linkage (H3) — follow-up to isogeny-labs/crypto#8170

Status: complete. Every number below is an unverified assertion `[pcc:unverified]` (no `PCC-*` id is minted: this
study builds no coordinate-input evaluator). Every table carries the tag in its caption; cells are means over 10
seeds unless stated. Toy sizes only (14–22 bit prime-order curves, `j ≠ 0, 1728`); no sub-rho, speed-up, solver or
NIST-size claim is made or implied; the cold end-to-end cost of anything here is **unknown, never zero**.

## Decision

**mechanism identified: step-orbit linkage** — relations of consecutive AP targets are implied by one another
through weight-2 relations of the *small multiples* `[k]T` of the step over the factor base, for every small lag `k`,
not through the lag-1 difference set, not through the carrier (G/Q) columns, and not through same-sign edge overlap
of consecutive targets. In the frozen vocabulary of `PROTOCOL.md`: `O supported`; `H1 excluded`; `H2 excluded as the
mechanism of the factor-base effect`; `H3 excluded`; decision word `mechanism identified`, read on the primary panel
and replicated verbatim by the held-out confirm panel `[pcc:unverified]`.

Quantitative fit `[pcc:unverified]`:

- the orbit degree (mean number of factor-base points `P_v` with `P_v ∓ P_u = [±k]T`, `1 ≤ k ≤ probes`) is
  `2.46 / 2.41 / 2.61 / 2.52 / 2.54` at 14/16/18/20/22 bits against the closed-form prediction
  `4 · probes · n_cols / r = 2.49 / 2.45 / 2.54 / 2.50 / 2.52` (relative error 1.0 / 1.5 / 2.5 / 0.6 / 0.5 %), and
  `2.54 / 2.43 / 2.54 / 2.44 / 2.44` against `2.51 / 2.47 / 2.57 / 2.47 / 2.48` for the arm with `T` forced out of the
  difference set;
- the fraction of rows that have at least one such link is `0.80` in **every** AP arm at **every** size
  (`ap_chain` 0.787–0.805, `ap_chain_TinV` 0.787–0.809, `ap_chain_ToutV` 0.799–0.810), against a lag-1-only fraction
  of `0.033 / 0.016 / 0.0055 / 0.0007 / 0.0028` in `ap_chain` and exactly `0` in `ap_chain_ToutV`;
- consequently the giant-component deficit is the same whether or not `T` lies in the difference set:
  `d(ap_chain_ToutV, ap_chain) = −0.15 / −0.19 / +0.55 / −0.56 / +0.05` on `giant`, and
  `d(ap_chain_ToutV, iid) = −5.05 / −7.43 / −8.26 / −16.98 / −14.28`.

## What was excluded, exactly

- **H1 (difference set, `T ∈ V − V`).** Falsifier fires: with `T` forced *outside* the difference set (verified per
  cell: `k1_linkable = 0`, `link1_frac = 0`, harness assertion) the giant-component effect is present at 5 of 5 sizes
  (`d = −5.05 / −7.43 / −8.26 / −16.98 / −14.28` against `iid`; confirm `−6.34 / −6.98 / −11.13 / −10.64 / −20.67`)
  `[pcc:unverified]`. P1a fails: the effect size *anti-tracks* `P[T ∈ D]` — Spearman −0.90 between `p_tin` and
  `|d|` across the five sizes (the effect is smallest at 14 bits where `p_tin = 0.956`, largest at 20 bits where
  `p_tin = 0.610`) `[pcc:unverified]`. P1b holds only trivially: the forced-in arm shows the effect at 5 of 5 sizes
  (`d = −4.15 / −7.28 / −9.47 / −15.15 / −14.85`) because the effect is there regardless of `T`. Within `ap_chain`
  itself, cells with `T ∉ D` and cells with `T ∈ D` have the same giant fraction (`d = +0.44 / +0.94 / −0.86 /
  −0.89` at 16/18/20/22 bits where both classes have ≥ 2 cells) `[pcc:unverified]`. The exact instance constant
  `p_tin = |D_x|/((r−1)/2)` is `0.956 / 0.876 / 0.743 / 0.610 / 0.497`, far above the brief's formula
  `|V|(|V|−1)/(2r) = 0.771 / 0.510 / 0.336 / 0.234 / 0.171`: the signed pair sums of the x-interval base cover many
  more classes than a uniform-collision model predicts, so at 14 bits a random step is *almost always* in `D`
  (10 of 10 and 8 of 10 cells at 14 and 16 bits) `[pcc:unverified]`.
- **H2 (walk coefficients, affine G/Q columns).** The factor-base projection of `ap_chain_noQ` and
  `ap_chain_randrep` is `ap_chain`'s by construction (85 comparisons on factor-base statistics, 0 with `|d| ≥ 1`),
  so neither can remove the giant-component effect (`d = −5.27 … −27.43` against `iid`, identical to `ap_chain`) nor
  the factor-base rank deficit (`rank` `d = −2.62 / −1.87 / −1.57 / −3.72 / −6.22`): a carrier-column mechanism cannot
  act on a matrix that has no carrier columns `[pcc:unverified]`. On the carrier-augmented matrix a *valid* carrier
  adds at most one rank (`lean/ApMechanism.lean`, `null_vector_point_identity`): the measured `rank_gain` is
  `0.1–0.3` for the affine carrier and for the `(G, T)` carrier, exactly `1.0` for the random valid carrier and for
  `iid`, at every size; the frozen carrier rule (`d ≥ 3` at 5 of 5 sizes) reads `4.02 / 2.05 / 2.68 / 4.02 / 4.02`,
  i.e. **carrier claim not supported** as written (3 of 5), because the affine carrier is absorbed in 70–90 % of
  cells and not in the rest — the 10–30 % of cells with `rank_gain = 1` are the open thread listed below
  `[pcc:unverified]`.
- **H3 (row linkage of consecutive targets).** `ap_chain_ToutV` has exactly zero same-sign lag-1 linkage and its
  unsigned edge-overlap rate is *below* iid's (`d = −2.34 / −1.84 / −2.12 / −0.31 / −1.26`), yet shows the full
  effect: the effect exists with zero same-sign lag-1 linkage. The forced-in arm shares only slightly more
  factor-base points between consecutive targets than iid (`overlap_rate` `d = +0.79 / +1.26 / +0.58 / +1.97 /
  +0.73`; confirm `+0.99 / +0.46 / +1.81 / +0.42 / +0.89`), never `|d| ≥ 3` `[pcc:unverified]`.

## Question and design

Is the replicated giant-component and rank effect of `ap_chain` at `m = 2` (#8170: `d = −5.3 … −27.4`, "survives the
controls") explained by the step lying in the factor-base difference set, by the affine walk-coefficient columns, or
by row linkage between consecutive targets? Frozen before any measurement: `PROTOCOL.md` (sha256 `91003d95…` as run,
including the dated pre-measurement corrections), `SEEDS.json` (`ba39003f…`), commit `8063849352` for the frozen text
and `6517b4e5f4` for its corrections; both panels were run by crate sources with sha256 `ba414f14…`
(`results-summary.json` of either panel) `[pcc:unverified]`.

Instances and matrix exactly as #8170 (`y² = x³ + 3x + b`, prime order, x-interval factor base, `rows = 1.25 n_cols`
weight-2 rows over `±V`, private column dropped, AP window `W = 16·rows`), 10 seeds per cell, arms (a) `ap_chain`,
(b) `ap_chain_TinV`, (c) `ap_chain_ToutV`, (d) `iid`, (e) `ap_chain_noQ`, (f) `ap_chain_randrep`, (g) `er_null`;
primary panel reps 0–9 decides, confirm panel reps 10–19 replicates. `d = (mean_a − mean_b)/√((sd_a²+sd_b²)/2)`,
rules read `|d| ≥ 3`; Welch and permutation p are reported, never decide. Rust only (`native/ap-mechanism`, zero
dependencies; `ec`, `rng`, `sha256`, `json`, `stats`, `graph` vendored from #8170's `apctl` with credit). The new
statistic `overlap_rate` is the Jaccard fraction of factor-base points shared by the relation sets of consecutive
probed targets; `overlap_count` is #8170's `consec_overlap`; `link_frac` is the fraction of rows linked (#8170's
link relation, any lag `|k| ≤ W`), `link1_frac` its lag-1 part, `orbit_degree` #8170's orbit degree; `rank_full` is
the exact rank of the carrier-augmented matrix `[M_FB | G | Q]` (or `[M_FB | G | T]` for arm e) and `rank_gain =
rank_full − rank_uf`. Differences from the brief are listed in `PROTOCOL.md` (difference set over `±V` with the
diagonal; arm (e) made precise; `rank_full` added; the literal P2 decided by construction; Jaccard overlap).

## Raw outcome (means ± sd over 10 seeds; `[pcc:unverified]`)

Primary panel, `giant` (largest component, columns) and `giant/n_cols`:

| p | iid | ap_chain (a) | ap_chain_TinV (b) | ap_chain_ToutV (c) | er_null (g) |
|---|-----|--------------|-------------------|--------------------|-------------|
| 16381 | 143.8 ± 4.4 (0.899) | 60.2 ± 22.0 (0.376) | 69.2 ± 25.0 (0.433) | 56.8 ± 24.0 (0.355) | 143.4 ± 4.4 |
| 65537 | 232.0 ± 6.1 (0.892) | 84.7 ± 34.2 (0.326) | 84.9 ± 27.9 (0.327) | 78.6 ± 28.6 (0.302) | 231.5 ± 6.7 |
| 262147 | 376.6 ± 6.6 (0.897) | 74.8 ± 32.7 (0.178) | 112.1 ± 38.9 (0.267) | 97.3 ± 47.4 (0.232) | 373.7 ± 6.3 |
| 1048573 | 624.6 ± 7.0 (0.892) | 127.1 ± 24.7 (0.182) | 131.0 ± 45.5 (0.187) | 107.6 ± 42.5 (0.154) | 620.8 ± 7.8 |
| 4194301 | 1074.8 ± 5.3 (0.896) | 160.8 ± 71.3 (0.134) | 198.0 ± 83.4 (0.165) | 165.0 ± 90.0 (0.138) | 1074.0 ± 10.6 |

Linkage and overlap (means; `[pcc:unverified]`):

| p | arm | overlap_rate | overlap_count | link_frac | link1_frac | k1_linkable | orbit_degree (predicted) | rank_gain |
|---|------|--------------|---------------|-----------|------------|-------------|--------------------------|-----------|
| 16381 | a / b / c / d | 0.0221 / 0.0232 / 0.0089 / 0.0187 | 0.294 / 0.308 / 0.112 / 0.251 | 0.803 / 0.792 / 0.803 / — | 0.0332 / 0.0390 / 0 / — | 7.7 / 8.2 / 0 / — | 2.46 (2.49) / 2.45 (2.49) / 2.54 (2.51) / — | 0.1 / 0.2 / 0.2 / 1.0 |
| 65537 | a / b / c / d | 0.0096 / 0.0135 / 0.0045 / 0.0088 | 0.095 / 0.125 / 0.045 / 0.080 | 0.787 / 0.787 / 0.809 / — | 0.0165 / 0.0219 / 0 / — | 4.4 / 6.9 / 0 / — | 2.41 (2.45) / 2.40 (2.47) / 2.44 (2.47) / — | 0.3 / 0.2 / 0.4 / 1.0 |
| 262147 | a / b / c / d | 0.0043 / 0.0065 / 0.0019 / 0.0050 | 0.032 / 0.041 / 0.012 / 0.034 | 0.800 / 0.809 / 0.799 / — | 0.0055 / 0.0097 / 0 / — | 2.2 / 4.1 / 0 / — | 2.61 (2.54) / 2.48 (2.57) / 2.54 (2.57) / — | 0.2 / 0.1 / 0.3 / 1.0 |
| 1048573 | a / b / c / d | 0.0014 / 0.0029 / 0.0012 / 0.0014 | 0.0096 / 0.0160 / 0.0074 / 0.0088 | 0.801 / 0.803 / 0.810 / — | 0.0007 / 0.0039 / 0 / — | 1.2 / 3.2 / 0 / — | 2.52 (2.50) / 2.47 (2.47) / 2.44 (2.47) / — | 0.1 / 0.0 / 0.0 / 1.0 |
| 4194301 | a / b / c / d | 0.0019 / 0.0021 / 0.0007 / 0.0015 | 0.0087 / 0.0097 / 0.0030 / 0.0070 | 0.805 / 0.805 / 0.800 / — | 0.0028 / 0.0030 / 0 / — | 1.6 / 2.8 / 0 / — | 2.54 (2.52) / 2.52 (2.48) / 2.44 (2.48) / — | 0.1 / 0.0 / 0.0 / 1.0 |

Rank (factor-base projection, identity I = exact elimination): `ap_chain` 137.8 / 225.9 / 354.0 / 608.2 / 1028.9
against `iid` 146.8 / 237.0 / 381.3 / 635.2 / 1091.2 (rank per row 0.689 / 0.695 / 0.674 / 0.695 / 0.686 against
0.734 / 0.729 / 0.726 / 0.726 / 0.727, the #8170 deficit); `ap_chain_ToutV` 139.5 / 223.2 / 361.4 / 597.3 / 1037.0
(`d = −1.73 / −2.83 / −1.90 / −5.53 / −6.05` against `iid`) `[pcc:unverified]`. Standardized differences against `iid`
on `giant`, size order 14→22 bits: (a) `−5.27, −6.01, −12.79, −27.43, −18.09`; (b) `−4.15, −7.28, −9.47, −15.15,
−14.85`; (c) `−5.05, −7.43, −8.26, −16.98, −14.28`; (e), (f) identical to (a); confirm panel: (a) `−5.78, −6.36,
−7.80, −26.67, −18.37`; (b) `−4.25, −10.75, −13.75, −9.18, −23.74`; (c) `−6.34, −6.98, −11.13, −10.64, −20.67`
`[pcc:unverified]`. Permutation p (10 000 shuffles) for (a) vs (d) on `giant`: 0.0001–0.0002 at every size; no
decision uses a p-value `[pcc:unverified]`.

**The figure.** `d` against `iid` per bit size (`giant` left, factor-base `rank` right; dashed lines at ±3), then the
consecutive-target edge-overlap rate per bit size and arm (mean ± sd):

![d against iid](results/primary/figure-d.svg)
![overlap rate](results/primary/figure-overlap.svg)

## Decisions on the frozen rules (primary; confirm in brackets; `[pcc:unverified]`)

| rule | reading |
|---|---|
| **R0** replication + A/A | `ap_chain` vs `iid` on `giant`: `d ≤ −3` at 5 of 5 sizes; A/A fixture 100 of 100 cells reproduce #8170's committed `rows_sha256`, `rank_uf`, `giant`, `components`, `probes`, `t_scalar`, `start_scalar` [confirm: 5 of 5; fixture covers primary reps only, vacuous] |
| **P1a** effect tracks `p_tin` | **false** (non-increasing `|d|` fails; Spearman −0.90) [false, −0.90] |
| **P1b** TinV shows the effect at 5 of 5 | true [true] |
| **P1c** ToutV shows none at 5 of 5 | **false** — the brief's falsifier fires (5 of 5 show the effect) [false] |
| **H1** | **excluded** (the effect survives with `T ∉ D`) [excluded] |
| **P2** literal | (e), (f) do not remove the rank deficit (`|d_rank| < 3` at 3 of 5) and keep the giant effect (5 of 5) — by construction [same] |
| **P2** carrier form | `rank_gain` affine 0.1–0.3 against random 1.0; `d(randrep, ap_chain) = 4.02 / 2.05 / 2.68 / 4.02 / 4.02` → **not supported** as written (3 of 5) [2.05 / 2.68 / 4.02 / 4.02 / 4.02] |
| **H2** | **excluded as the mechanism of the factor-base effect** [same] |
| **P3a** `overlap_rate(TinV) > iid` at 5 of 5 | **false** (max `d = 1.97`) [false] |
| **P3b** `link1_frac(ToutV) = 0` | true (harness assertion, every cell) [true] |
| **P3c** = P1c | false [false] |
| **H3** | **excluded** (the effect exists with zero same-sign lag-1 linkage) [excluded] |
| **O1** ToutV effect at 5 of 5 | true [true] |
| **O2** `link_frac(ToutV) = ap_chain` (`|d| < 1`) | true (`d = 0.02, 0.89, −0.05, 0.61, −0.57`) [true] |
| **O3** orbit degree within 10 % of `4·probes·n/r` | true (max rel. error 2.5 %) [true] |
| **O4** `link1_frac(ToutV) = 0` | true [true] |
| **O** | **supported** [supported] |
| **decision word** | `mechanism identified` — step-orbit linkage [`mechanism identified`] |

## Independent checks, replay and data

- **A/A against #8170** (test `aa_fixture_reproduces_two_sizes` in `cargo test`; the full 100-cell check is run
  inside both panel drivers and recorded as `aa_fixture` in the receipts): the target points and matrices of arms (a)
  and (d) are #8170's, byte for byte, for all 50 `ap_chain` and all 50 `iid` primary cells `[pcc:unverified]`.
- **Planted control** (test `planted_tin_has_lag1_links_and_tout_has_none`): a constructed `T = P₁ − P₂` chain has
  lag-1 linked rows (`link1_frac > 0`, `k1_linkable ≥ 2`); a chain with `T ∉ D` has `link1_frac = 0` exactly while
  links through other lags persist (`link_frac > 0`) — the planted pattern the measurement then finds at every size.
- **Replay**: every panel is run twice in a fresh pass in the same process; the per-cell records are byte-identical
  with `wall_s` zeroed (`replay_byte_identical: true` in both `results-summary.replay.json`); the first primary run,
  made before a harness fix to the carrier-rule lookup, is preserved as `results-summary.first-run.decisions.json`
  (its decision word and every statistic are those of the final run; only the carrier-form field was empty).
- **Identity I** holds in every matrix (`rank_uf = rank_gauss`; 0 mismatches in 700 matrices); every harvested row
  and every carrier row is checked on the curve to be a true relation (tests `rows_are_true_relations`,
  `carrier_rows_are_true_relations`); the sparse elimination is checked against dense elimination on random rows.
- **Calibration**: the pair (`ap_chain_noQ`, `ap_chain`) is identical by construction on all 85 factor-base
  comparisons — 0 with `|d| ≥ 1`.
- **Data**: per-cell receipts (287 KB each, over the 64 KiB line limit) are in the `isogeny-labs/artifacts` store,
  study `20261217-prime-correlated-la-ap-mechanism` (PR isogeny-labs/artifacts#10, merged `fae29f6`), pointed to by
  `results/{primary,confirm}/.artifacts.json` (`ff521667…`, `1f4e11cc…`). Hydrate:
  `ARTIFACTS_REMOTE=file://<clone>/store python3 tools/artifacts/artifacts.py pull research/prime_correlated_la_ap_mechanism_20261215`.
- No cell was censored, re-rolled or replaced; 0 shortfalls; 0 duplicate `±`-targets in any `ap_chain_ToutV` cell.
- `cargo test --release`: 46 tests pass; `cargo clippy --all-targets --release -- -D warnings`: clean.

## Cost accounting (same binary, same counters; `[pcc:unverified]`)

Harvest group additions / field multiplications / field inversions per matrix (primary means), AP arms including
window production in setup: 14 bits `ap_chain` 20307 / 60919 / 20306 against `iid` 22245 / 67396 / 22178;
22 bits `ap_chain` 5293454 / 15880359 / 5293453 against `iid` 5319797 / 15998798 / 5317608; `ap_chain_TinV` and
`ap_chain_ToutV` within 2 % of `ap_chain` at every size. The difference-set pair hash costs `n_cols²` additions once
per instance (51 200 at 14 bits, 2 888 000 at 22 bits; 3 multiplications and 1 inversion per addition); forcing `T`
out of `D` took 32.5 / 8.7 / 2.7 / 1.7 / 2.5 draws on average (one scalar multiplication each); the BSGS that recovers
the scalar of a forced-in step is instance-generator work and is not charged. Wall time per panel 88 s single thread
on CPU 27 (replay included). `C_LA`, `C_descent`, `C_recovery`, `C_cold`: **unknown, never zero**.

## Lean (`lean/ApMechanism.lean`, `leanprover/lean4:v4.35.0`, core only via `Init.Grind.{Ring,Module}.Basic`)

Core Lean 4 of this toolchain ships no algebra hierarchy outside the `Lean.Grind` structures, so rows are functions
`Fin n → K` with hand-made pointwise instances and spans are finite coefficient streams. Built with the proof gate's
standalone commands (`lean -o`, then `tools/lean/AuditAxioms.lean`): **PASS, 38 theorems, 0 trusted
(`native_decide`), 0 `sorry`**, transitive axioms `propext`, `Classical.choice`, `Quot.sound` only; receipt in
`lean/receipt/`. `lake build` does not apply (no lakefile); `lean4checker` is not installed, so the kernel re-check it
would give is **not** done `[pcc:unverified]`. (The repository-wide `tools/lean/proof-gate.sh` driver timed out on this
host while enumerating targets; its standalone branch was reproduced command for command.)

| report statement | Lean declaration | hypotheses | status |
|---|---|---|---|
| `T = P₁ − P₂`, `R_{j+1} = R_j + T`, `R_j = P_a + P_b` ⟹ `R_{j+1} = P_a + P_b + P₁ − P₂` | `derived_four_term` | any `AddCommGroup` | in receipt |
| consecutive rows sharing a point with the same sign force `T` into the difference set | `consecutive_same_sign_needs_diff`, `not_in_diffset_forbids_same_sign_sharing` | weight-2 rows; `P_b, P_b' ∈ V` | in receipt |
| the 4-term row is `r' − τ`; adjoining it leaves the row space unchanged | `derivedRow_eq`, `row_space_unchanged_by_derived_row` | `InSpan` as a finite-coefficient span | in receipt |
| `(a_j, b_j)` is an affine image; the G/Q block lies in the span of two vectors (rank ≤ 2; the brief's "2 + 1" a fortiori) | `ap_carrier_affine_image`, `ap_carrier_in_span_of_two`, `ap_carrier_homogenized_in_span_of_two` | any `Field` | in receipt |
| a valid carrier adds at most one rank (point identity makes the two carrier conditions dependent) | `null_vector_point_identity` | every row a true relation | in receipt |

**Recorded gaps.** (a) "Rank" needs dimension theory (Mathlib); statements are span inclusions. (b) That *every*
left-null vector of an AP factor-base block is orthogonal to `1` and to the index vector — which would make
`rank_gain = 0` for the affine carrier in every cell — is not formalized; the measurement gives 0 in 70–90 % of cells and
1 in the rest. (c) `F_r` and `E(F_p)` are not constructed; lemmas hold over any `Lean.Grind.Field` / `AddCommGroup`.
(d) The step-orbit statement itself (rows linked through `[k]T`, the orbit-degree formula) is a measurement plus
#8170's `shift_support_edge`, not a theorem about counts.

## Limitations and honesty

Toy sizes 14–22 bits, one curve and one factor-base shape per size, 10 seeds per cell, `|d| ≥ 3` as the only
threshold. The brief's prediction "effect tracks `P[T ∈ V−V]`" was contradicted before the run by the exact instance
constant (`p_tin` far above the brief's formula) and by the run itself. The carrier rule is reported as not supported
although the qualitative statement (affine carrier mostly absorbed, random carrier never) holds: the frozen threshold
is not met at 16 and 18 bits. The `|d|` of `ap_chain_ToutV` against `ap_chain` is within ±0.56 at all sizes, but the
sd of `giant` within cells is large (22–90 columns), so "the same effect" is a statement about means. Nothing here is
evidence about cryptographic sizes, where `probes · n_cols / r` is a different regime.

## What is still open

1. The 10–30 % of `ap_chain` cells with `rank_gain = 1`: which left-null vectors escape the `{1, ι}^⊥` argument
   (candidates: cycles whose rows carry mixed overall signs `ε`).
2. A pre-registered test of a harvesting rule that undoes the orbit closure (one decomposition per target chosen by an
   independent descent), with the prediction that the `ap_chain`/`iid` giant ratio returns to `|d| < 1`.
3. The counting form of the orbit mechanism (a theorem relating `giant/n_cols` to `link_frac` and `orbit_degree`).

## Files

`PROTOCOL.md` (frozen + dated pre-measurement corrections), `SEEDS.json`, `native/ap-mechanism/` (Rust, zero
dependencies: `ec`, `rng`, `sha256`, `json`, `stats` vendored from #8170's `apctl` with credit; `diffset`, `harvest`,
`graph`, `linalg`, `links`, `carrier`, `jsonparse`, `run`, `figure`; 46 tests; fixture
`tests/fixtures/ap8170_primary.jsonl` = #8170's committed per-cell receipts from store object `1fbd1d17…`),
`results/instances.json`, `results/{primary,confirm}/{results-summary.json, results-summary.replay.json,
figure-d.svg, figure-overlap.svg, .artifacts.json}`, `results/primary/results-summary.first-run.decisions.json`,
`lean/ApMechanism.lean`, `lean/lean-toolchain`, `lean/receipt/…`. Commands:
`cargo test --release`; `cargo clippy --all-targets --release -- -D warnings`;
`taskset -c 27 ./target/release/ap-mechanism run --panel <primary|confirm> --out ../../results/<panel> --protocol ../../PROTOCOL.md --seeds ../../SEEDS.json`.
