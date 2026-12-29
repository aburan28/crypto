# Plan C rerun — results

Study `research/rho_audit_rerun_C_20261229`, executing AUDIT.md (revision 5) "Step 5 — Plan C:
row 16 (and row 28 at q = 991 and 2011), GHS-weak B0/B2 vs a batched negation rho at mid q".
Protocol, seed manifest and freeze: `PROTOCOL.md`, `seeds.json`, `FROZEN.sha256`
(source commit `1fa2f029432161aa2c90de1a80b0a70673c71df2`, frozen 2026-12-29T05:34:22Z, before any
panel measurement). Raw data: `raw/`, 5,180 runs in the frozen panel plus the declared pilot in
`raw/pilot/`. Analysis: `analyze.py` → `analysis.json`. Figure: `figure.svg`, `figure.png`.
Bench record: `benchmarks/records/20261127T0609Z-rho-audit-rerun-ghs-weak-batched-row16.json`.

**Every number below is an unverified assertion.** No pcc claim id was signed for this study.
`research-kb` was unavailable (`ToolSearch` for `search_knowledge` found no such MCP tool); prior
art is cited by `repo:path`.

## Verdict

**NOT DECIDED BY BATCHING** for row 16, and the batching lever itself is **dead**. [pcc:unverified]

Batching the inversion of the negation-map rho walk does not make it measurably cheaper. Over the
whole at-risk range the best batched arm is within the A/A noise of plain unbatched `rho_neg`:
φ = M-eq(`rho_neg`) / M-eq(best batched arm) is 1.040 [0.974, 1.115] at q = 991, 0.894
[0.808, 0.983] at q = 2011, 1.087 [0.969, 1.238] at q = 4051, 0.977 [0.884, 1.078] at q = 8191,
1.084 [0.963, 1.231] at q = 16363 and 1.038 [0.916, 1.186] at q = 32719 — every point inside the
A/A spread of ±0.211 measured on this host, and at q = 2011 the batched arm is *slower* with its
interval entirely below 1. [pcc:unverified]

The two cells the audit put at risk through the *negation map* (row 28's q = 991 and q = 2011,
whose published reference is **plain** rho) do move, but by the negation map alone, not by batching,
and by less than the audit's assumed strong-rho factor F = 1.7-2.3: the measured
M-eq(`plain`)/M-eq(best batched) is only 1.17-1.57 across the panel. [pcc:unverified]

| row | arm | reference | q | published IC/rho (w=0) | repriced against the batched rho (w=0) | w=1 | verdict |
|--:|:--|:--|--:|:--|:--|:--|:--|
| 16 | B0 | `neg` | 991 | 2.237 [2.013, 2.473] | 2.328 [1.960, 2.756] | 0.984 [0.839, 1.158] | UNRESOLVED (unchanged) |
| 16 | B0 | `neg` | 2011 | 1.822 [1.666, 1.998] | 1.629 [1.346, 1.964] | 0.676 [0.561, 0.814] | UNRESOLVED (unchanged) |
| 16 | B0 | `neg` | 4051 | 1.188 [1.088, 1.303] | 1.292 [1.054, 1.614] | 0.554 [0.455, 0.686] | UNRESOLVED (unchanged) |
| 16 | B0 | `neg` | 8191 | 0.909 [0.832, 1.005] | 0.888 [0.736, 1.083] | 0.395 [0.328, 0.480] | UNRESOLVED (unchanged) |
| 16 | B0 | `neg` | 16363 | 0.706 [0.643, 0.779] | 0.765 [0.619, 0.960] | 0.346 [0.279, 0.436] | SURVIVES (unchanged) |
| 16 | B0 | `neg` | 32719 | 0.482 [0.433, 0.541] | 0.501 [0.397, 0.642] | 0.232 [0.183, 0.298] | SURVIVES (unchanged) |
| 16 | B0 | `plain` | 991 | 1.688 [1.490, 1.909] | 1.976 [1.582, 2.461] | 1.541 [1.261, 1.875] | REVERSED (unchanged) |
| 16 | B0 | `plain` | 2011 | 1.081 [0.966, 1.213] | 1.344 [1.082, 1.675] | 1.121 [0.920, 1.369] | UNRESOLVED (unchanged) |
| 16 | B0 | `plain` | 4051 | 0.735 [0.662, 0.816] | 1.107 [0.862, 1.415] | 0.987 [0.777, 1.249] | **SURVIVES → UNRESOLVED** |
| 16 | B0 | `plain` | 8191 | 0.477 [0.438, 0.522] | 0.694 [0.570, 0.844] | 0.662 [0.544, 0.805] | SURVIVES (unchanged) |
| 16 | B0 | `plain` | 16363 | 0.384 [0.347, 0.425] | 0.603 [0.470, 0.781] | 0.584 [0.459, 0.753] | SURVIVES (unchanged) |
| 16 | B0 | `plain` | 32719 | 0.334 [0.302, 0.374] | 0.406 [0.322, 0.516] | 0.407 [0.323, 0.518] | SURVIVES (unchanged) |
| 28 | B2 | `plain` | 991 | 0.791 [0.710, 0.881] | 0.925 [0.754, 1.136] | 0.613 [0.479, 0.797] | **SURVIVES → UNRESOLVED** |
| 28 | B2 | `plain` | 2011 | 0.434 [0.388, 0.485] | 0.540 [0.435, 0.670] | 0.352 [0.287, 0.432] | SURVIVES (unchanged) |
| 28 | B2 | `plain` | 4051 | 0.257 [0.231, 0.288] | 0.388 [0.300, 0.499] | 0.265 [0.207, 0.337] | SURVIVES (unchanged) |
| 28 | B2 | `plain` | 8191 | 0.153 [0.139, 0.168] | 0.222 [0.181, 0.271] | 0.156 [0.128, 0.190] | SURVIVES (unchanged) |
| 28 | B2 | `plain` | 16363 | 0.103 [0.094, 0.114] | 0.162 [0.127, 0.209] | 0.116 [0.091, 0.149] | SURVIVES (unchanged) |
| 28 | B2 | `plain` | 32719 | 0.082 [0.074, 0.091] | 0.099 [0.079, 0.126] | 0.072 [0.057, 0.091] | SURVIVES (unchanged) |

No cell is **REVERSED** by batching. One row-28 cell (q = 991) and one row-16-against-plain cell
(q = 4051) move from SURVIVES to UNRESOLVED, and in both cases the whole of the move is the
negation map, which AUDIT.md already charges as part of F. [pcc:unverified]

**Distance remaining to the strongest rho measured here** (point IC/rho at w = 0, against
`lanesQ`-batched `rho_neg`): row 16 B0 is 1.29× above rho at q = 4051, 0.89× at q = 8191, 0.77× at
q = 16363, 0.50× at q = 32719; row 28 B2 is 0.93× at q = 991, 0.54× at q = 2011 and 0.10× at
q = 32719. [pcc:unverified]

## Each prediction scored

| id | prediction (frozen in PROTOCOL.md §1) | outcome |
|:--|:--|:--|
| P1 | `rho_neg_lanes` at L = 1 equals `rho_neg` step for step | **CONFIRMED, exactly.** 240 (q, seed, i) pairs compared over q ∈ {991, 2011, 4051, 8191}, seeds 1-3, i = 0..9, both `lanesK1` and `lanesQ1`; 0 mismatches in all 15 fields `ok`, `steps`, `adds`, `dps`, `restarts`, `lookahead`, `cycles`, `cycle_adds`, `c.mul`, `c.inv`, `c.add`, `c.lmul`, `c.ladd`, `c.hash`, `c.cmp` |
| P2 | mean steps about `sqrt(pi*ell/4)`, i.e. steps/sqrt(ell) ≈ 0.886 | **CONFIRMED for the negation arms.** `neg`: 0.960, 0.866, 0.913, 0.894, 0.887, 1.013 at q = 991…32719. Batched lanes run 1.07-1.25× longer by construction (L unfinished distinguished-point tails): `lanesQ16` 0.983-1.158. `plain` is 1.23-1.39, as the source study records. No arm was excluded by the frozen calibration rule |
| P3 | row 16 B0 / batched rho near 1 at q = 8191, 0.6-0.8 at q = 32719 | **FAILED against `neg`** (0.888 at 8191 — near 1, so the 8191 half holds; but 0.501 at 32719, outside 0.6-0.8). **FAILED against `plain`** (0.694 at 8191, 0.406 at 32719). The audit's prediction assumed a batching gain that does not exist |
| P4 | row 16 B0 stays below 1 at w = 0 and w = 1 at q ≥ 16363 | **CONFIRMED.** Against `neg`: 0.765 [0.619, 0.960] and 0.346 at 16363; 0.501 [0.397, 0.642] and 0.232 at 32719. Against `plain`: 0.603 and 0.584; 0.406 and 0.407 |
| P5 | row 28 B2 / batched rho about 1.1-1.4 at q = 991 and 0.74-1.0 at q = 2011 | **FAILED at both.** 0.925 [0.754, 1.136] at 991 (below the predicted band) and 0.540 [0.435, 0.670] at 2011 (below it). The realised strong-rho factor against `plain` is 1.17-1.24 at these q, not the assumed 1.7-2.3 |
| P6 | this session's own prior: K-batching buys φ ≈ 1.08/addition, norm-batching φ ≈ 1.20/addition, realised φ 1.00-1.15 | **CONFIRMED, closely.** Measured M-eq per walk step relative to `rho_neg`: `lanesK16` 1.061-1.070, `lanesQ16` 1.165-1.187 at q ≥ 2011 (predicted 1.08 and 1.20). Realised whole-run φ against `neg`: 0.894-1.087 (predicted 1.00-1.15) |

## Why batching cannot win here, in two numbers

The lever decomposes exactly into an arithmetic gain per step and a step-count loss.
[pcc:unverified]

| arm | q | M-eq per step | ÷ `neg` | steps/sqrt(ell) | ÷ `neg` | whole-run φ |
|:--|--:|--:|--:|--:|--:|--:|
| `neg` | 8191 | 74.8 | 1.000 | 0.894 | 1.000 | 1.000 |
| `lanesK16` | 8191 | 70.1 | 1.067 | 1.082 | 1.210 | 0.882 |
| `lanesQ16` | 8191 | 63.3 | 1.182 | 1.082 | 1.210 | 0.977 |
| `neg` | 16363 | 74.0 | 1.000 | 0.887 | 1.000 | 1.000 |
| `lanesQ8` | 16363 | 63.2 | 1.171 | 0.959 | 1.081 | 1.084 |
| `lanesQ16` | 16363 | 62.4 | 1.187 | 1.112 | 1.254 | 0.946 |
| `lanesQ32` | 16363 | 62.1 | 1.192 | 1.172 | 1.321 | 0.902 |
| `lanesQ64` | 16363 | 62.2 | 1.190 | 1.211 | 1.366 | 0.872 |

1. **The arithmetic gain is capped at about 1.19, not 1.2-1.6.** AUDIT.md L500-502 prices "a
   K-inversion per step … at r_inv = 15-26 F_q mults". That is the price of an **F_q** inversion.
   The K-inversion this code actually performs (`research/quartic_n4_20261019/common.rs` L312-327,
   `Kf::inv`) is already a Frobenius/norm inversion: 4 + 11 + 5 + 3 = 23 F_q-multiplications plus
   **one** F_q inversion, i.e. 38 M-eq at r_inv = 15, inside an addition of 56 F_q-mul + 1 inv =
   71 M-eq. Montgomery batching **in K** — the literal Plan C arm — replaces 23 mul + 1 inv by
   3 K-mul = 33 mul, saving 5 of 71 (φ = 1.076 per addition). Batching the **F_q norm** inside
   `Kf::inv` instead saves 12 of 71 (φ = 1.203). Measured: 1.061-1.070 and 1.165-1.187. There is no
   third factor to find; the inversion is already most of the way to free. [pcc:unverified]
2. **L lanes cost L distinguished-point tails.** The walk's DP mask is fixed at
   `dbits = floor(log2(sqrt(ell)/64))`, so the mean DP interval is about `sqrt(ell)/64`
   independently of L; L lanes leave L unfinished tails of about half that, i.e. about
   `L/128 · sqrt(ell)` extra steps, which is `L/128 / 0.89 ≈ 14%` at L = 16 and about 56% at
   L = 64 — and the measurement reproduces that shape (steps ÷ `neg` 1.08 at L = 8, 1.21-1.25 at
   L = 16, 1.32 at L = 32, 1.37 at L = 64). The product of the two effects peaks just above 1 at
   L = 8-16 and falls below 1 beyond that. [pcc:unverified]

A batched rho on this family would need its DP rate re-tuned jointly with L to recover even the
1.19 arithmetic gain; that is a different experiment, and even if it recovered the whole of it, it
moves no verdict in the table above (multiplying the `neg` column by 1.19 leaves q = 4051 at
1.41 and q = 16363 at 0.91). [pcc:unverified]

## Controls

- **C1, identity (frozen pass/fail gate).** 240 paired comparisons, **0 mismatches** in 15 counted
  and structural fields. `rho_neg_lanes` at L = 1 is `rho_neg`. [pcc:unverified]
- **C2, calibration.** No arm was excluded at any q by the source study's rule
  (`research/quartic_n4v2_20261020/summ2.rs` L221-226, [1.0, 1.5] for plain, [0.75, 1.15] for neg,
  [0.75, 1.5] for the lanes arms as frozen here). [pcc:unverified]
- **A/A noise floor.** Two independent 150-run samples of `neg` on the same instances:
  0.989 [0.902, 1.086] at q = 991, 1.078 [0.969, 1.211] at q = 4051, 1.008 [0.900, 1.129] at
  q = 16363. Worst-case A/A spread **±0.211**, which is larger than every measured
  batched-vs-`neg` effect. [pcc:unverified]
- **Reproduction of the published rho side.** This session's mean whole-run M-eq, at each size's
  published r_inv, against `research/quartic_n4v2_20261020/results/summary.json`:
  `neg` +5.5%, +2.8%, +2.7%, +4.1%, +2.4%, +5.5% and `plain` +5.4%, +3.8%, +5.5%, +0.3%, −1.6%,
  +4.8% at q = 991…32719. All inside the 15% gate frozen in PROTOCOL.md §6.4, so the published IC
  side is reused with confidence. [pcc:unverified]

## Panel actually run, and what was dropped

5,180 runs: G1 (q ∈ {991, 2011, 4051, 8191} × seeds 1-5 × {plain, neg, lanesK16, lanesQ16} × 30),
G2 (q ∈ {16363, 32719}, same arms, 20 runs), G3 (L sweep, q ∈ {991, 4051, 16363} × seeds 1-3 ×
{lanesK8, lanesQ8, lanesQ32, lanesQ64} × 20), G4 (A/A, 60 runs of `neg` at three q × 5 seeds),
C1 (identity, 360 runs). Every run succeeded (`ok` true, 5,180/5,180); no trial, failure or timeout
was discarded. Measurement wall time 13 minutes on two pinned vCPUs (`taskset -c 2`, `-c 3`).
[pcc:unverified]

Dropped from the plan's grid, frozen in PROTOCOL.md §7 before the run: q ≥ 65479 (already ROBUST
with a margin of about 2.9 against F_high = 2.3; a φ ≤ 1.19 cannot move it), the B0/B2 **IC**
re-runs (the IC side is untouched by a rho-side change, so the published IC M-eq is reused and only
the rho side is re-measured — the exact-repricing convention of AUDIT.md Plan B step 1), and
L ≥ 128. `published.jsonl` is a verbatim machine transcription of the published inputs already
quoted in PROTOCOL.md §6.3; it adds no number that was not frozen.

## Limits

- The IC side is **not** re-measured; it is carried from the frozen summaries of
  `research/quartic_n4v2_20261020` and `research/quartic_n4_la_20261021`. If those IC numbers are
  wrong, every repriced cell is wrong by the same factor.
- The repriced intervals are the outer product of the published interval and this session's φ
  interval, which over-covers; they are conservative, not exact bootstrap intervals of the joint.
- Wall and CPU times are secondary and **unverified**: the host is a shared 4-vCPU VM with another
  agent running. Only the counted M-eq carries the verdict.
- `rho_neg_lanes` batches only the walk; the per-run setup (target and the 32 partition points) is
  unbatched in every arm, as in the published convention. At the smallest q that setup is a large
  share of the whole run, which is why φ at q = 991 is below its asymptote.
- Threads and SIMD do not enter M-eq. This study says nothing about a wall-time batched rho.
