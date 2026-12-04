# L1 × C1 descent-cost protocol: result

All numbers here are [pcc:unverified] producer results. No pcc claim is registered, and none of them is a validated row.

- Frozen protocol: `../PROTOCOL.md` and `../protocol.json`.
- Freeze commit: `a98d840a3cda704b0a8c9507c8bdc29cf7656ea2`.
- `protocol.json` SHA-256: `f8c3edb9…42bf40`.
- drand round 6657078 (api.drand.sh), nonce `9819c501…cd11a791`, boot seed 5118051983441925024.
- Hardware: one thread, local, non-isolated container. No paid compute was used.

The run finished under Amendment 1 (`../amendment-1/`, freeze record
`../amendment-1/FREEZE.txt`). Amendment 1 was committed and merged in #6245
before the resume step produced any data.

- The resume kept the 53 completed targets of attempt 2 (indices 0..52).
- It discarded the empty partial t0053, ran indices 53..127 with the frozen procedure, and then ran the frozen analysis.
- Attempt 1 is excluded entirely.

The files in this directory are `$S/commit/` copied unchanged. `sha256sum -c COMMIT.sha256` reports 0 failures.

## Verdicts, exactly as `l1c1_analyze` printed them

The endpoint is the cost to reach K = 2 verified descent successes, measured on 128 fresh p1009 targets in a paired 2×2 design. [pcc:unverified]

### Counted (primary: bitop/v1 counted lower bound, learning RREF at its upper bound)

| Ratio | Point | 95% | 99% |
|---|---:|---|---|
| R_L1 (L1 / base) | 0.384 | 0.336–0.439 | 0.323–0.455 |
| R_C1 (C1 / base) | 0.634 | 0.626–0.643 | 0.624–0.646 |
| R_L1C1 (L1+C1 / base) | 0.284 | 0.252–0.321 | 0.242–0.332 |
| I = R_L1C1 / (R_L1·R_C1) | 1.166 | 1.139–1.198 | 1.130–1.209 |
| S_C1\|L1 | 0.739 | 0.720–0.762 | 0.715–0.770 |
| S_L1\|C1 | 0.448 | 0.400–0.501 | 0.387–0.517 |

- **L1: MATERIAL-REDUCTION**
- **C1: MATERIAL-REDUCTION**
- **Interaction: SUB-MULTIPLICATIVE; NOT-SHOWN-WITHIN-10%**
- **Composition: COMPOSES**

### Wall (INDICATIVE: thread CPU ns of the arm window on a non-isolated host, 64 targets)

| Ratio | Point | 95% |
|---|---:|---|
| R_L1 | 0.376 | 0.319–0.446 |
| R_C1 | 0.798 | 0.783–0.812 |
| R_L1C1 | 0.309 | 0.260–0.369 |
| I | 1.030 | 1.000–1.060 |
| S_C1\|L1 | 0.821 | 0.804–0.837 |
| S_L1\|C1 | 0.387 | 0.326–0.462 |

- **L1: MATERIAL-REDUCTION**
- **C1: REDUCES**
- **Interaction: SUB-MULTIPLICATIVE; MULTIPLICATIVE-WITHIN-10%**
- **Composition: COMPOSES**

Wall A/A: the base ratio is 1.009, with a 99% interval of 0.990–1.028. That interval contains 1 and lies within [0.95, 1.05], so both wall gates pass.

## Reading

In this design, both factors reduce descent cost, and their savings compound:

- Combined, L1+C1 reaches two verified successes at about 0.28 of base counted cost and about 0.31 of base wall time. [pcc:unverified]
- That is about 3.5x fewer counted operations and about 3.2x less CPU time.
- L1 contributes most of the gain. Mean residuals to K fall from 1,377 (base) to 526 (L1).
- The extra screening L1 adds is 0.46% of the L1 arm's cost.
- The two factors interact sub-multiplicatively: together they save less than the product of their separate savings, because L1 shortens the streams over which C1's trace learning is amortised. The first-success (K = 1) secondary analysis shows the same pattern more strongly (I = 1.26).

This settles what the l1-paired result left open (critic F6). The descent-cost saving is now measured directly on fresh targets, not inferred from success rates.

**Distance to rho:** not computed. This is a descent-phase component measurement, so it produces no leaderboard row (critic F3/F5).

### Secondary analyses (prespecified; not verdicts)

- **Counted, without the learning bound.** [pcc:unverified]
  - R_C1 = 0.570 (95% 0.5694–0.5700).
  - R_L1C1 = 0.220.
  - I = 1.005.
  - Charging the learning RREF at its upper bound is what makes the counted interaction sub-multiplicative.
- **First success (K = 1).**
  - R_L1 = 0.426 (95% 0.356–0.510).
  - R_C1 = 0.706.
  - R_L1C1 = 0.381.
  - I = 1.264.
- **Geometric mean of the paired ratios.**
  - R_L1 = 0.393.
  - R_C1 = 0.686.
  - R_L1C1 = 0.331.
- **Audit.**
  - F = 257 replay-verified full splits and M = 348 replay-verified L1 rows.
  - ρ̂ = 1.354, consistent with l1-paired's 1.42 (95% 1.27–1.59).

## Gates and controls

| Check | Result |
|---|---|
| PC1 (Run50 / steps 2–3 reproduction, 27 checks) | pass |
| PC1c (C1 counted reproduction, 15 checks) | pass |
| PC1b (l1-paired first target, every column equal) | pass |
| PC2 (two planted targets return the owner answer) | pass |
| DC (byte-identical rerun of the first target) | pass |
| Freshness (`check_unseen.py` + generator check) | pass. 128 measured from a pool of 144, 0 refused. |
| Counted A/A (32 targets; 99% intervals contain 1) | pass: base 1.148 (0.670–1.870), R_L1 0.929 (0.585–1.501) |
| Wall A/A and noise floor | pass (above) |
| Per-target gates | 0 failed. kill_l1 = 0, kill_c1 = 0, censored = 0. |
| C1 trace rejections | 1. It is charged with its fallback F4, as the protocol requires. |
| Budget | not truncated. 12,994 CPU-s in `cpu.tsv` across both segments, against a cap of 28,800 s. |

## Deviations

1. **Two container restarts.**
   - What happened: host restarts interrupted the frozen run twice. Neither was a protocol stop, because no `log/stop.txt` was written.
   - How it was handled: the run resumed under Amendment 1, which was committed before the resume step produced any data.
   - The owner approved the resume route.
2. **Results directory.** The protocol says "`runs/`", and this directory is that one.
3. **Who wrote this README.** The orchestrator wrote it, not the runner. It is not an input to any verdict.
4. **Bench record and visuals.** The protocol lists a `bench.record/v1` and a research-visuals report as orchestrator tasks after the data. They are not done here.
   - The S3 raw upload is blocked: there is no AWS CLI or credential in this container, and the lab's AWS keys are expired.
   - The raw data has no S3 custody yet.

## Files

- **Here:**
  - `analysis.json`, `targets.tsv`, `aa.tsv`, `controls.kv`;
  - `pc1.json`, `pc1c.json`, `refused.tsv` (empty), `publics.jsonl`;
  - `nonce.txt`, `freeze.txt`, `cpu.tsv`, `build.log`;
  - `RAW.sha256.part00..13`, `COMMIT.sha256`.
- **Raw outputs:** about 396 MB, LOCAL in the runner's scratch directory, which is ephemeral. Each file's SHA-256 is in the `RAW.sha256` parts. They are not in custody until they are pushed to the store.
