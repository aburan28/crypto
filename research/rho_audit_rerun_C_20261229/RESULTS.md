# Plan C rerun — results

Study `research/rho_audit_rerun_C_20261229`, executing AUDIT.md (revision 5) "Step 5 — Plan C:
row 16 (and row 28 at q = 991 and 2011), GHS-weak B0/B2 vs a batched negation rho at mid q".
Protocol, seed manifest and freeze: `PROTOCOL.md`, `seeds.json`, `FROZEN.sha256`
(source commit `1fa2f029432161aa2c90de1a80b0a70673c71df2`, frozen 2026-12-29T05:34:22Z, before any
panel measurement). Raw data: `raw/`, 5,180 records in the frozen panel plus the declared pilot in
`raw/pilot/`. Analysis: `analyze.py` → `analysis.json`. Figure: `figure.svg`, `figure.png`.
Bench record: `benchmarks/records/20261127T0609Z-rho-audit-rerun-ghs-weak-batched-row16.json`.

**This is revision 2 of the analysis**, after an independent verifier rejected revision 1; its
reporting was corrected a second time on 2026-12-30 after an independent re-verification rejected
it again on three reporting items. Every repair, what caused it and what number it moved is in
`ADDENDUM-20261229.md` items 5-13 (the first round) and 14-16 (the second). No measurement was
added, removed or re-run in either round: the raw data is the same 5,180 records, and the second
round changed no number computed from the data. [pcc:unverified]

**Every number below is an unverified assertion.** No pcc claim id was signed for this study.
`research-kb` was unavailable (`ToolSearch` for `search_knowledge` found no such MCP tool); prior
art is cited by `repo:path`.

## Verdict

**NOT DECIDED BY BATCHING** for row 16 and row 28, and the batching lever itself is **dead**.
[pcc:unverified]

Batching the inversion of the negation-map rho walk does not make it measurably cheaper. Over the
whole at-risk range the best batched arm sits inside the A/A noise of unbatched `rho_neg`:
φ = M-eq(`rho_neg`) / M-eq(best batched arm) is 1.044 [0.966, 1.122] at q = 991, 0.902
[0.813, 0.996] at q = 2011, 1.076 [0.952, 1.222] at q = 4051, 0.992 [0.899, 1.098] at q = 8191,
1.094 [0.969, 1.241] at q = 16363 and 1.038 [0.911, 1.189] at q = 32719 — every point inside the
A/A spread of ±0.206 measured on this host, every interval containing 1 except q = 2011, where the
batched arm is the slower of the two with its interval entirely below 1. [pcc:unverified]

The two cells the audit put at risk through the *negation map* (row 28's q = 991 and q = 2011,
whose published reference is **plain** rho) do move, but by the negation map alone, not by
batching, and by less than the audit's assumed strong-rho factor F = 1.7-2.3: the measured
M-eq(`plain`) / M-eq(best batched) is 1.17, 1.24, 1.51, 1.45, 1.57 and 1.21 at
q = 991, 2011, 4051, 8191, 16363 and 32719. [pcc:unverified]

| row | arm | reference | q | published IC/rho (w=0) | repriced against the batched rho (w=0) | w=1 | verdict |
|--:|:--|:--|--:|:--|:--|:--|:--|
| 16 | B0 | `neg` | 991 | 2.237 [2.013, 2.473] | 2.336 [1.945, 2.776] | 0.988 [0.833, 1.166] | UNRESOLVED (unchanged) |
| 16 | B0 | `neg` | 2011 | 1.822 [1.666, 1.998] | 1.643 [1.354, 1.991] | 0.682 [0.565, 0.825] | UNRESOLVED (unchanged) |
| 16 | B0 | `neg` | 4051 | 1.188 [1.088, 1.303] | 1.278 [1.036, 1.593] | 0.549 [0.447, 0.677] | UNRESOLVED (unchanged) |
| 16 | B0 | `neg` | 8191 | 0.909 [0.832, 1.005] | 0.902 [0.748, 1.103] | 0.402 [0.334, 0.489] | UNRESOLVED (unchanged) |
| 16 | B0 | `neg` | 16363 | 0.706 [0.643, 0.779] | 0.772 [0.623, 0.967] | 0.349 [0.281, 0.440] | SURVIVES (unchanged) |
| 16 | B0 | `neg` | 32719 | 0.482 [0.433, 0.541] | 0.501 [0.395, 0.643] | 0.232 [0.182, 0.299] | SURVIVES (unchanged) |
| 16 | B0 | `neg` | 65479 | 0.403 [0.361, 0.453] | 0.441 [0.350, 0.562] | 0.211 [0.168, 0.269] | SURVIVES (unchanged); **extrapolated φ, no run at this q** |
| 16 | B0 | `plain` | 991 | 1.688 [1.490, 1.909] | 1.976 [1.576, 2.441] | 1.541 [1.256, 1.860] | REVERSED (unchanged) |
| 16 | B0 | `plain` | 2011 | 1.081 [0.966, 1.213] | 1.344 [1.087, 1.673] | 1.121 [0.925, 1.368] | UNRESOLVED (unchanged) |
| 16 | B0 | `plain` | 4051 | 0.735 [0.662, 0.816] | 1.107 [0.866, 1.415] | 0.987 [0.780, 1.249] | **SURVIVES → UNRESOLVED** |
| 16 | B0 | `plain` | 8191 | 0.477 [0.438, 0.522] | 0.694 [0.574, 0.845] | 0.662 [0.547, 0.806] | SURVIVES (unchanged) |
| 16 | B0 | `plain` | 16363 | 0.384 [0.347, 0.425] | 0.603 [0.471, 0.779] | 0.584 [0.460, 0.751] | SURVIVES (unchanged) |
| 16 | B0 | `plain` | 32719 | 0.334 [0.302, 0.374] | 0.406 [0.324, 0.516] | 0.407 [0.325, 0.517] | SURVIVES (unchanged) |
| 28 | B2 | `plain` | 991 | 0.791 [0.710, 0.881] | 0.925 [0.751, 1.126] | 0.613 [0.477, 0.790] | **SURVIVES → UNRESOLVED** |
| 28 | B2 | `plain` | 2011 | 0.434 [0.388, 0.485] | 0.540 [0.437, 0.670] | 0.352 [0.289, 0.432] | SURVIVES (unchanged) |
| 28 | B2 | `plain` | 4051 | 0.257 [0.231, 0.288] | 0.388 [0.302, 0.499] | 0.265 [0.208, 0.337] | SURVIVES (unchanged) |
| 28 | B2 | `plain` | 8191 | 0.153 [0.139, 0.168] | 0.222 [0.182, 0.271] | 0.156 [0.128, 0.190] | SURVIVES (unchanged) |
| 28 | B2 | `plain` | 16363 | 0.103 [0.094, 0.114] | 0.162 [0.128, 0.209] | 0.116 [0.092, 0.149] | SURVIVES (unchanged) |
| 28 | B2 | `plain` | 32719 | 0.082 [0.074, 0.091] | 0.099 [0.079, 0.126] | 0.072 [0.057, 0.091] | SURVIVES (unchanged) |

Which published inputs were quoted in `PROTOCOL.md` §6.3 before the freeze, and in what form, is
marked row by row in `published.jsonl` (`prereg` and the new `prereg_ends` field) and explained in
`ADDENDUM-20261229.md` items 6 and 14. Counted directly from that file, the 19 rows above carry
9 `point+interval` labels, 3 `point only` and 7 `no`: 12 rows were quoted in §6.3 in some form and
7 were not quoted at all. Every verdict in the table needs both ends of the §5a band, and by that
measure only **2** of the 19 rows are preregistered — row 16 B0 vs `neg` at q = 4051 and at
q = 65479, the only two rows §6.3 quotes with a w = 1 band. The other 17 are 7 rows with a
preregistered w = 0 band only (the six row-16-vs-`plain` rows, which §6.3 quotes "all w = 0", and
row 28 B2 at q = 2011), 3 rows quoted as a bare point with no band at either end, and 7 rows not
quoted at all. [pcc:unverified]

Revision 2 of this report stated this split as 11 preregistered and 8 not. That count reproduces
from no labelling of `published.jsonl` — the file marks 7 rows `prereg: "no"`, not 8 — and it is
withdrawn and replaced by the recount above. [pcc:unverified]

Of the two cells whose standing changes, only row 16 B0 vs `plain` at q = 4051 moves on a
preregistered input: §6.3 quotes its w = 0 band 0.735 [0.662, 0.816], and repricing that band
alone gives 1.107 [0.866, 1.415], which contains 1, so the cell is already UNRESOLVED without its
post-freeze w = 1 end. Row 28 B2 at q = 991 does **not**: §6.3 quotes only the bare point 0.791
for that cell, with no band and no w = 1 reading, while its UNRESOLVED verdict is carried by the
repriced interval 0.925 [0.751, 1.126], which cannot be formed without the post-freeze band
[0.70982, 0.88091], and its w = 1 end 0.613 [0.477, 0.790] rests on the post-freeze reading
0.52363 [0.45146, 0.61815]. Revision 2's claims that "both cells whose standing changes are
preregistered" and that "no conclusion of this study rests on a post-freeze input" are therefore
false and are withdrawn: one of the two standing changes rests on a post-freeze input, and since
only 2 of the 19 rows are preregistered at both ends of the band, so does the w = 1 half of almost
every cell in the table. [pcc:unverified]

No cell is **REVERSED** by batching. One row-28 cell (q = 991) and one row-16-against-plain cell
(q = 4051) move from SURVIVES to UNRESOLVED, and in both cases the whole of the move is the
negation map, which AUDIT.md already charges as part of F. [pcc:unverified]

### The frozen decision rule: its antecedent holds, its consequent does not

`PROTOCOL.md` §7 is frozen and is not reworded here. It defines **NOT DECIDED BY BATCHING** as
taken when "φ_best(q) ≤ 1, or φ_best(q)'s interval contains 1, or φ_best(q) lies inside the A/A
spread, at every at-risk q of the panel", and attaches to it the consequent "Then every cell keeps
the standing AUDIT.md revision 5 gives it, and the remaining lever is named."

The antecedent holds, on the reading this study uses: φ_best is measured against the unbatched
negation-map walk `rho_neg`, the walk the batching lever is a lever on, and at every at-risk q its
point lies inside the A/A spread of ±0.206 and its interval contains 1 — except q = 2011, where
the interval lies entirely below 1 and the batched arm is the slower of the two, which is the
"φ_best ≤ 1" branch of the same antecedent. [pcc:unverified]

The consequent does not hold. Two cells do not keep the standing AUDIT.md revision 5 gives them:
row 16 B0 vs `plain` at q = 4051, repriced to 1.107 [0.866, 1.415] at w = 0, and row 28 B2 at
q = 991, repriced to 0.925 [0.751, 1.126] at w = 0, both SURVIVES → UNRESOLVED. The frozen rule is
falsified by this data: its antecedent is satisfied and its consequent is not. [pcc:unverified]

The two can come apart because both of those cells have `plain` as their published reference arm,
and both move on the **negation map**, which the antecedent does not cover: it compares batched
arms with unbatched `rho_neg` only, and says nothing about replacing `plain` by a negation-map
walk. The size of the two effects is different — M-eq(`plain`) / M-eq(best batched) is 1.17 at
q = 991 and 1.51 at q = 4051, against 1.044 and 1.076 for the same arms measured against
`rho_neg`. The frozen rule assumed a dead batching lever implies no standing moves; on this data
it does not. [pcc:unverified]

Read strictly against §6.2, which assigns `plain` as the reference arm for row 28, the antecedent
also fails for that row: φ_best against `plain` at the at-risk q = 2011 is 1.244 [1.126, 1.380],
above 1, with an interval excluding 1 and a point outside the ±0.206 A/A spread. This study reads
"the unbatched reference" in §7 as unbatched `rho_neg` instead, because that is the comparison the
batching lever is about. That reading is an interpretive choice made after the freeze; it is
recorded as such in `ADDENDUM-20261229.md` item 16. [pcc:unverified]

The verdict is therefore reported with that limitation attached, and no new verdict word is
invented for it: **NOT DECIDED BY BATCHING** — at every at-risk q, batching buys no measured
difference against the unbatched negation-map walk, and the lever is dead — while, contrary to the
consequent the frozen rule attaches to that verdict, two cells do change standing, on the negation
map and not on batching. [pcc:unverified]

**Distance remaining to the strongest rho measured here** (point IC/rho at w = 0, against
`lanesQ`-batched `rho_neg`): row 16 B0 is 1.28× above rho at q = 4051, 0.90× at q = 8191, 0.77× at
q = 16363 and 0.50× at q = 32719; row 28 B2 is 0.93× at q = 991, 0.54× at q = 2011 and 0.10× at
q = 32719. [pcc:unverified]

### The q = 65479 number `PROTOCOL.md` §7 promised

`PROTOCOL.md` §7 froze "one repriced number is still reported for q = 65479 from the published
ratio, without a run". It is the row above, and it is produced as follows. [pcc:unverified]
No arm was run at q = 65479, so there is no measured φ there; the factor applied is the **largest φ
measured anywhere in the panel**, 1.094 [0.969, 1.241] (`lanesQ8` against `neg` at q = 16363),
which is an upper bound on what batching buys at any size tested, used here as an extrapolation to
a larger size and marked `extrapolated: true` in `analysis.json`. [pcc:unverified]
Repricing the published 0.403 [0.361, 0.453] (w = 0) and 0.192 [0.173, 0.217] (w = 1) by it gives
0.441 [0.350, 0.562] and 0.211 [0.168, 0.269], both intervals entirely below 1, so q = 65479 keeps
the ROBUST/SURVIVES standing AUDIT.md revision 5 gives it; even the arithmetic ceiling φ = 1.19 of
the next section leaves it at 0.479 [0.429, 0.539] and 0.229 [0.206, 0.258]. [pcc:unverified]
Revision 1 of this report asserted in its caveats that this number had been reported when no such
row existed anywhere in the study; that was the verifier's defect 3. [pcc:unverified]

## Each prediction scored

| id | prediction (frozen in PROTOCOL.md §1) | outcome |
|:--|:--|:--|
| P1 | `rho_neg_lanes` at L = 1 equals `rho_neg` step for step | **CONFIRMED, exactly.** 240 (q, seed, i) pairs compared over q ∈ {991, 2011, 4051, 8191}, seeds 1-3, i = 0..9, both `lanesK1` and `lanesQ1`; 0 mismatches in all 15 fields `ok`, `steps`, `adds`, `dps`, `restarts`, `lookahead`, `cycles`, `cycle_adds`, `c.mul`, `c.inv`, `c.add`, `c.lmul`, `c.ladd`, `c.hash`, `c.cmp` |
| P2 | mean steps about `sqrt(pi*ell/4)`, i.e. steps/sqrt(ell) ≈ 0.886 | **CONFIRMED for the negation arms.** `neg`: 0.964, 0.874, 0.903, 0.908, 0.895, 1.013 at q = 991…32719. Batched lanes run 1.02-1.25× longer by construction (L unfinished distinguished-point tails): `lanesQ16` 0.983-1.158. `plain` is 1.228-1.391, as the source study records. No arm was excluded by the frozen calibration rule |
| P3 | row 16 B0 / batched rho near 1 at q = 8191, 0.6-0.8 at q = 32719 | **FAILED against `neg`** (0.902 at 8191 — near 1, so the 8191 half holds; but 0.501 at 32719, outside 0.6-0.8). **FAILED against `plain`** (0.694 at 8191, 0.406 at 32719). The audit's prediction assumed a batching gain that does not exist |
| P4 | row 16 B0 stays below 1 at w = 0 and w = 1 at q ≥ 16363 | **CONFIRMED.** Against `neg`: 0.772 [0.623, 0.967] and 0.349 at 16363; 0.501 [0.395, 0.643] and 0.232 at 32719. Against `plain`: 0.603 and 0.584; 0.406 and 0.407 |
| P5 | row 28 B2 / batched rho about 1.1-1.4 at q = 991 and 0.74-1.0 at q = 2011 | **FAILED at both.** 0.925 [0.751, 1.126] at 991 (below the predicted band) and 0.540 [0.437, 0.670] at 2011 (below it). The realised strong-rho factor against `plain` is 1.17 and 1.24 at these q, not the assumed 1.7-2.3 |
| P6 | this session's own prior: K-batching buys φ ≈ 1.08/addition, norm-batching φ ≈ 1.20/addition, realised φ 1.00-1.15 | **CONFIRMED, closely.** Measured M-eq per walk step relative to `rho_neg`, seed-matched: `lanesK16` 1.053-1.070 and `lanesQ16` 1.157-1.187 at q ≥ 2011 (predicted 1.08 and 1.20). Realised whole-run φ against `neg`: 0.902-1.094 (predicted 1.00-1.15) |

## Why batching cannot win here, in two numbers

The lever decomposes exactly into an arithmetic gain per step and a step-count loss.
[pcc:unverified]

| arm | q | M-eq per step | ÷ `neg` | steps/sqrt(ell) | ÷ `neg` | whole-run φ |
|:--|--:|--:|--:|--:|--:|--:|
| `neg` | 8191 | 74.4 | 1.000 | 0.908 | 1.000 | 1.000 |
| `lanesK16` | 8191 | 69.8 | 1.067 | 1.082 | 1.191 | 0.896 |
| `lanesQ16` | 8191 | 63.0 | 1.182 | 1.082 | 1.191 | 0.992 |
| `neg` | 16363 | 73.9 | 1.000 | 0.895 | 1.000 | 1.000 |
| `lanesQ8` | 16363 | 63.0 | 1.172 | 0.959 | 1.071 | 1.094 |
| `lanesQ16` | 16363 | 62.3 | 1.186 | 1.112 | 1.243 | 0.954 |
| `lanesQ32` | 16363 | 62.0 | 1.191 | 1.172 | 1.310 | 0.910 |
| `lanesQ64` | 16363 | 62.0 | 1.191 | 1.211 | 1.354 | 0.879 |

1. **The arithmetic gain is capped at about 1.19, not 1.2-1.6.** AUDIT.md L500-502 prices "a
   K-inversion per step … at r_inv = 15-26 F_q mults". That is the price of an **F_q** inversion.
   The K-inversion this code actually performs (`research/quartic_n4_20261019/common.rs` L312-327,
   `Kf::inv`) is already a Frobenius/norm inversion: 4 + 11 + 5 + 3 = 23 F_q-multiplications plus
   **one** F_q inversion, i.e. 38 M-eq at r_inv = 15, inside an addition of 56 F_q-mul + 1 inv =
   71 M-eq. Montgomery batching **in K** — the literal Plan C arm — replaces 23 mul + 1 inv by
   3 K-mul = 33 mul, saving 5 of 71 (φ = 1.076 per addition). Batching the **F_q norm** inside
   `Kf::inv` instead saves 12 of 71 (φ = 1.203). Measured, seed-matched, per q = 991…32719:
   `lanesK16` 0.984, 1.053, 1.060, 1.067, 1.069, 1.070 and `lanesQ16` 1.065, 1.157, 1.172, 1.182,
   1.186, 1.187. There is no third factor to find; the inversion is already most of the way to
   free. [pcc:unverified]
2. **L lanes cost L distinguished-point tails.** The walk's DP mask is fixed at
   `dbits = floor(log2(sqrt(ell)/64))`, so the mean DP interval is about `sqrt(ell)/64`
   independently of L; L lanes leave L unfinished tails of about half that, i.e. about
   `L/128 · sqrt(ell)` extra steps, which is `L/128 / 0.89 ≈ 14%` at L = 16 and about 56% at
   L = 64. The measurement reproduces the shape but not the size, and it is noisy: seed-matched
   steps ÷ `neg` is 1.064, 1.080, 1.067 at L = 8 (q = 991, 4051, 16363); 1.020, 1.282, 1.189,
   1.191, 1.243, 1.144 at L = 16 (q = 991…32719); 1.358, 1.068, 1.305 at L = 32 and 1.317, 1.217,
   1.349 at L = 64 (q = 991, 4051, 16363). The product of the two effects peaks just above 1 at
   L = 8-16 and falls below 1 beyond that. [pcc:unverified]

A batched rho on this family would need its DP rate re-tuned jointly with L to recover even the
1.19 arithmetic gain; that is a different experiment, and even in the ceiling case where it
recovered the whole arithmetic gain with no step-count loss at all, it moves no verdict in the
table above. [pcc:unverified] Applying φ = 1.19 to the **published** ratio (the same base at both
sizes, which revision 1 did not do — the verifier's defect 4) gives, for row 16 B0 against `neg`,
1.414 [1.295, 1.551] at w = 0 and 0.607 [0.559, 0.659] at w = 1 at q = 4051, whose two ends
disagree in sign and so stay UNRESOLVED, and 0.840 [0.765, 0.927] and 0.379 [0.345, 0.422] at
q = 16363, both entirely below 1 and so still SURVIVES. [pcc:unverified]

## Controls

- **C1, identity (frozen pass/fail gate).** 240 paired comparisons, **0 mismatches** in 15 counted
  and structural fields. `rho_neg_lanes` at L = 1 is `rho_neg`. [pcc:unverified]
- **C2, calibration.** No arm was excluded at any q by the source study's rule
  (`research/quartic_n4v2_20261020/summ2.rs` L221-226, [1.0, 1.5] for plain, [0.75, 1.15] for neg,
  [0.75, 1.5] for the lanes arms as frozen here). [pcc:unverified]
- **A/A noise floor.** Two independent 150-run samples of `neg` on the same instances:
  0.989 [0.904, 1.089] at q = 991, 1.078 [0.961, 1.206] at q = 4051, 1.008 [0.894, 1.124] at
  q = 16363. Worst-case A/A spread **±0.206**, which is larger than every measured
  batched-vs-`neg` effect. [pcc:unverified]
- **Replay check (new in revision 2).** 460 (arm, q, seed, i) keys were executed twice or three
  times across grids, as `seeds.json` declares under `duplicate_streams_declared`; all 520
  repeated records agree with their first execution in all 15 counted and structural fields, which
  is a bitwise replay of 10% of the panel. Those repeats are **dropped** from every aggregate in
  this revision; revision 1 pooled them, which is the verifier's defect 1. [pcc:unverified]
- **Reproduction of the published rho side.** This session's mean whole-run M-eq, priced at each
  size's own `r_inv` and `r_lmul` as published in
  `research/quartic_n4v2_20261020/results/summary.json` (`kind=ic_size`: 11.8614/1.5528 at q = 991
  through 19.4678/1.5510 at q = 32719), against the published `rho_meq` of the same file:
  `neg` +0.5%, +0.0%, −3.6%, +2.6%, +1.1%, +2.7% and `plain` −0.0%, +0.0%, −0.0%, −2.7%, −3.7%,
  +2.1% at q = 991…32719. All inside the 15% gate frozen in PROTOCOL.md §6.4, so the published IC
  side is reused with confidence. Priced instead at this host's own measured `r_inv`
  (14.99…24.37), the same comparison reads −1.3% to +9.4%, also inside the gate. Revision 1 used an
  uncited `r_inv` table matching neither source, which is the verifier's defect 9. [pcc:unverified]

## Seed matching, and what it changes

`PROTOCOL.md` §6.1 freezes "pool the runs of all seeds of that q", and the headline table above
obeys it. The pooling hides a confound the verifier found (defect 5): grid G3, which supplies the
winning arm at q = 4051 (`lanesQ32`) and at q = 16363 (`lanesQ8`), ran seeds 1-3, while the `neg`
and `plain` reference pools at those sizes run seeds 1-5. [pcc:unverified]
Recomputed on the intersection (seeds 1-3 in both arms), φ against `neg` is 1.081 [0.943, 1.247] at
q = 4051 instead of 1.076 and 1.098 [0.962, 1.263] at q = 16363 instead of 1.094; against `plain`
it is 1.560 [1.332, 1.833] instead of 1.507 and 1.591 [1.335, 1.879] instead of 1.571.
[pcc:unverified]
The four other sizes are already seed-matched at 1-5 in both arms, so nothing moves there. Carried
through the repricing, the seed-matched numbers change no verdict: row 16 B0 vs `neg` at q = 4051
reads 1.284 [1.026, 1.626] (w = 0) and 0.551 [0.443, 0.691] (w = 1), still UNRESOLVED; row 16 B0 vs
`plain` at q = 4051 reads 1.146 [0.882, 1.496] and 1.022 [0.794, 1.321], still the same
SURVIVES → UNRESOLVED move; and every q = 16363 cell stays SURVIVES. [pcc:unverified]
`analysis.json` carries both forms for every arm (`phi` and `phi_sm`). [pcc:unverified]

## Panel actually run, and what was dropped

5,180 records: G1 (q ∈ {991, 2011, 4051, 8191} × seeds 1-5 × {plain, neg, lanesK16, lanesQ16} ×
30), G2 (q ∈ {16363, 32719}, same arms, 20 runs), G3 (L sweep, q ∈ {991, 4051, 16363} × seeds 1-3 ×
{lanesK8, lanesQ8, lanesQ32, lanesQ64} × 20), G4 (A/A, 60 runs of `neg` at three q × 5 seeds),
C1 (identity, 360 runs). Every run succeeded (`ok` true, 5,180/5,180); no trial, failure or timeout
was discarded. 520 of those records are declared replays of 460 keys already executed in another
grid, so the panel covers 4,660 distinct runs; the aggregates of this revision use the 4,660.
Measurement wall time 13 minutes on two pinned vCPUs (`taskset -c 2`, `-c 3`). [pcc:unverified]

Dropped from the plan's grid, frozen in PROTOCOL.md §7 before the run: the q ≥ 65479 **runs**
(already ROBUST with a margin of about 2.9 against F_high = 2.3; a φ ≤ 1.19 cannot move it, and the
repriced q = 65479 number the protocol promised instead is in the table above), the B0/B2 **IC**
re-runs (the IC side is untouched by a rho-side change, so the published IC M-eq is reused and only
the rho side is re-measured — the exact-repricing convention of AUDIT.md Plan B step 1), and
L ≥ 128. [pcc:unverified]

## Limits

- The IC side is **not** re-measured; it is carried from the frozen summaries of
  `research/quartic_n4v2_20261020` and `research/quartic_n4_la_20261021`. If those IC numbers are
  wrong, every repriced cell is wrong by the same factor.
- 7 of the 19 published inputs were not quoted in `PROTOCOL.md` §6.3 before the freeze at all
  (`prereg: "no"` in `published.jsonl`), 3 more were quoted as a bare point with no band, and 7
  more with a w = 0 band only; only 2 rows are preregistered at both ends of the §5a band. One of
  the two cells whose standing changes, row 28 B2 at q = 991, therefore rests on a post-freeze
  input — the band and the w = 1 reading its UNRESOLVED verdict needs — and so does the w = 1 half
  of almost every other cell. [pcc:unverified]
- The study verdict satisfies the antecedent of the frozen §7 rule but not its consequent: two
  cells change standing. The rule is falsified on this data, for the reason given above — the two
  moves are negation-map moves, which the antecedent does not cover — and the §7 reading of "the
  unbatched reference" as `rho_neg` rather than §6.2's per-row reference is a post-freeze
  interpretive choice. [pcc:unverified]
- The repriced intervals are the outer product of the published interval and this session's φ
  interval, which over-covers; they are conservative, not exact bootstrap intervals of the joint.
- The q = 65479 row applies a φ measured at q = 16363, not at q = 65479. It is an extrapolation,
  and it is the only row in the table that is not backed by a run at its own size. [pcc:unverified]
- Of the pilot runs declared in `PROTOCOL.md` §9, only the 96-run q = 991 pilot survives, in
  `raw/pilot/p991.jsonl`; the declared 2 runs at q = 32719 and the 3-run L = 1 smoke test were not
  retained and cannot be recovered. No number in this study uses pilot data. [pcc:unverified]
- Wall and CPU times are secondary and **unverified**: the host is a shared 4-vCPU VM with another
  agent running. Only the counted M-eq carries the verdict.
- `rho_neg_lanes` batches only the walk; the per-run setup (target and the 32 partition points) is
  unbatched in every arm, as in the published convention. At the smallest q that setup is a large
  share of the whole run, which is why φ at q = 991 is below its asymptote.
- Threads and SIMD do not enter M-eq. This study says nothing about a wall-time batched rho.
