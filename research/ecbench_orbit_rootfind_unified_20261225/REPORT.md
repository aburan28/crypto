# Orbit-layout IC with the m = 3 root-finding scan, against the m = 2 baseline and rho-frob

**Result: no improvement. On all five curves the unified method (m = 3) costs more counted S than its own m = 2 baseline, by 1.2x to 3.2x; the interval excludes 1 on four of the five.** Class: engineering diagnostic, counted cost at L0 (no wall time, no isolation). The session is a `diagnostic` curve policy and is never current `vs_rho` claim evidence. Recorded as a null/regression result under the frozen decision rule (PROTOCOL.md section 3).

## What was run

`ecbench run` locally on 2026-12-27 with the patched binary (`BINARY.sha256`), the five frozen specs of `specs/` (K0 n=13, K1 n=17, K0 n=19, K0 n=23, K1 n=29), four arms each: `rho-frob` (reference), `ic-gen-layout-m2` (baseline), `ic-gen-layout-m3` (candidate, the oracle id changed to `m=3`, everything else identical), and `rho-frob-aa` (control). 32 targets per curve (64 at n=29), 4 measured rounds plus one warm-up. Every record verified (3,840 of 3,840), and `ecbench verify --replay-all` reproduced all 3,072 replays with 0 problems (`audits/verify-*.json`).

## Result

Ratios of mean counted S (ecbench.gae per sqrt r), paired by target, 95% interval (linearised t over workloads). The band columns price the native work at 0 / 0.1 / 1 GAE per operation (AGENTS.md section 5a).

| curve | columns | m = 3 / m = 2 (95% interval) | band at w = 0 / 0.1 / 1 | m = 2 / rho-frob | m = 3 / rho-frob | pairs |
|:--|--:|:--|:--|:--|:--|--:|
| K0 n=13 | 1 | **1.202 [0.94, 1.54]** | 1.200 / 1.205 / 1.229 | 0.793 [0.67, 0.94] | 0.953 [0.76, 1.19] | 128 |
| K1 n=17 | 1 | **3.170 [1.81, 5.54]** | 3.167 / 3.173 / 3.194 | 1.488 [0.96, 2.31] | 4.716 [2.58, 8.61] | 128 |
| K0 n=19 | 2 | **1.872 [1.54, 2.28]** | 1.872 / 1.854 / 1.723 | 1.177 [0.98, 1.41] | 2.203 [1.68, 2.89] | 128 |
| K0 n=23 | 3 | **2.373 [1.90, 2.97]** | 2.369 / 2.399 / 2.507 | 2.092 [1.72, 2.54] | 4.963 [4.02, 6.12] | 128 |
| K1 n=29 | 1 | **1.872 [1.56, 2.24]** | 1.855 / 1.882 / 1.980 | 0.323 [0.26, 0.40] | 0.605 [0.47, 0.78] | 256 |

- m = 3 / m = 2: above 1 everywhere. The order holds at every band weight on every curve.
- The A/A control (`rho-frob-aa` against `rho-frob`) is exactly 1.000 with a degenerate interval: the rho arm's counted cost is deterministic given the seeds, so it can show no noise; it is a plumbing check, not a noise floor.
- Against rho-frob: both orbit-IC arms are below rho at n=29 (m = 2: 0.32, m = 3: 0.61) and n=13 (m = 2: 0.79; m = 3: 0.95, interval including 1), and above it from n=17 up to n=23 (m = 2: 1.2 to 2.1; m = 3: 2.2 to 5.0). Distance to rho is reported as the distance remaining, not a pass/fail gate.

![m = 3 over m = 2](figures/fig1-m3-over-m2.svg)

![over rho](figures/fig2-over-rho.svg)

## Why, and what it does not say

The m = 3 scan forms R - P_k for every base point on the ledger until the first hit, one group addition each; at m = 2 a target is one table probe. Batching the scan's field inversions (the shared `scan_rests`) lowers native instructions and leaves counted S unchanged by construction, so it cannot make m = 3 cheaper in this unit. The earlier Callgrind counts (n=23, one target: 8,336,310 to 7,613,212 instructions, -8.7%) are a native-work saving, reported separately in `STATUS.md`; they do not appear in counted S.

Not claimed: any wall-time effect, any improvement, any result beyond these five curves, panel-level evidence. The comparison is one pipeline with only the oracle changed; the matched rho is `rho.signed_frobenius_full`, not shown to be the strongest rho.

## Provenance

Specs, protocol (with the 2026-12-27 amendment for the v2 spec and the run route), binary hash, audits, comparisons and `analysis.json` are in this directory. Gates skipped by owner instruction ("locally", 2026-12-27): the S3 resume checkpoint and the benchmark record; no S3 upload token in this session. Not validated under the 2026-10-19 gate (no VALIDATION.json).

## Raw data

The raw session trees (records, plans, hosts, comparisons) are in `runs.tar.xz` (`runs.tar.xz.sha256`); extract with `mkdir sessions && tar -C sessions -xJf runs.tar.xz`, then `ecbench verify --dir sessions/unified-<curve> --replay-all` reproduces the audits. The unpacked `sessions/` directory is not tracked.
