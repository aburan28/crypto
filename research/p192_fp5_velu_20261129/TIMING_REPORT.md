---
title: "P-192 degree-311: local native timing"
date: "2026-11-29"
geometry: margin=20mm
fontsize: 10pt
---

The trace evaluator took a median **2.336 ms of thread CPU time per full-point
evaluation**, against 21.449 ms for original Vélu and 11.045 ms for the paired
implementation, over nine interleaved rounds. Median paired per-round CPU
ratios were 9.503 and 5.047 respectively. The trace wall-clock A/A control
failed the frozen noise interval; this run does **not** admit a wall-time
speedup claim. [pcc:unverified]

## Scope and controls

This continues the owner's local execution instruction. Native source was
published at commit `15b789118b0d` before execution; the full SHA is retained
in `timing/local-20261129-a/source-commit.txt`.
The frozen design is `TIMING_PROTOCOL.md`; the binary/source/library hashes
and toolchain receipt are `TIMING_INPUTS.sha256` and `TIMING_BUILD.txt`.
The prior complete-point qualification and parameter correction are in
[PR #5686](https://github.com/isogeny-labs/crypto/pull/5686).
The source identity is `EC1P192Cp192h20829656e5e9`, with the exact preimage in
`TIMING_CURVE_IDENTITY.json`. The extension field and target are unchanged.

All six nonzero prior fixtures ([1,2,3,5,8,13]G) reproduced their pinned
complete-point images in the original, paired and trace evaluators. Addition
arms used these same points plus [17]G; Rust Fp arithmetic and OpenSSL outputs
agreed with the independent Fp5 group-law reference. Every timed batch retained
and checked the last output for each fixture. All checks passed, as did five
unit tests and the release build. No arithmetic optimization was introduced
for the benchmark. [pcc:unverified]

Each evaluator batch made 24 calls; each Rust affine and OpenSSL affine batch
made 6,144 calls; each OpenSSL projective batch made 24,576 calls. One warm-up
batch per arm preceded nine measured rounds with rotating, alternating order.
The Rust evaluator remains BigUint-based and instrumented. OpenSSL 3.5.7 is
a different optimized arithmetic backend. Its projective arm excludes output
normalization; its affine arm includes uncompressed point encoding. Prepared
inputs were validated before timing; the evaluators retain their per-call
source checks. Allocation, destruction, counters and FFI within each method
remain in its timed interval.

The host is Linux x86-64 on a KVM Intel Xeon Platinum 8573C, five visible CPUs,
four CPUs of cgroup quota. The repository wrapper pinned the run to CPU 0 and
moved 1,138 threads; 44 user threads could not be moved off the reserved core.
PSI data was unavailable. The wrapper observed 0.02 CPU seconds of other-process
work and marked the 11.482-second command uncontended. These are local,
partially observable conditions, not L2 or physical-host isolation. No other
agent build or test was started during timing. One native process completed;
no measurement retry occurred. [pcc:unverified]

## Reproducibility and requirement status

The complete native observations and isolation receipt are under
`timing/local-20261129-a/`. The bench record is
`benchmarks/records/20261129T2143Z-p192-degree311-local-timing.json`.
The raw files, exit status, source/binary/library hashes, exact command and host
manifest are retained in Git; S3 upload is left to repository CI and is not
asserted by this session. The plotting source only renders recorded values.

Correctness, nine CPU sample rounds, identical-arm CPU controls, setup accounting,
local memory observations and the conditional CPU ledger are complete at this
scope. A stable wall comparison is not established; optimized Fp5, E4/walk
costs, an optimal m and Round-72 remain unmeasured or unimplemented. The IC
scoreboard and prior operation-count chart are unchanged because this result
does not alter their mathematical or operation-count evidence.

\newpage

## Recorded CPU measurements

Values below are microseconds of thread CPU time per call. Ranges are observed
min–max over nine batches, not confidence intervals. [pcc:unverified]

| Arm | Minimum | Median | Maximum |
|---|---:|---:|---:|
| Original Vélu | 20,421.814 | 21,449.273 | 26,512.166 |
| Paired Vélu | 10,800.967 | 11,045.496 | 13,470.839 |
| Trace A | 2,076.372 | 2,335.935 | 2,959.958 |
| Trace B | 2,036.484 | 2,199.544 | 2,401.560 |
| Rust Fp affine addition | 16.428 | 17.408 | 19.131 |
| OpenSSL projective A | 0.470 | 0.502 | 0.565 |
| OpenSSL projective B | 0.487 | 0.524 | 0.554 |
| OpenSSL addition + affine encoding | 7.706 | 8.715 | 9.929 |

![Native thread CPU measurements. Source: timing/local-20261129-a/result.json. Logarithmic axis; nine rounds per arm.](timing-cpu.png){width=85%}

The original/trace paired CPU ratio has median 9.503 and range 7.246–12.317.
The paired/trace CPU ratio has median 5.047 and range 4.097–5.436. These ratios
compare the implementations and fixtures above; they are not ratios of the
two marginal medians and do not describe a complete collision walk.
[pcc:unverified]

## Noise and admission

The frozen A/A gate required median A/B in [0.90,1.10] and every paired ratio
in [0.75,1.25]. Trace CPU A/A passed: median 1.071, range 0.900–1.233. OpenSSL
projective CPU A/A passed: median 1.015, range 0.877–1.137. Trace wall A/A
failed at a ratio of 1.333 in round 7; its median was 1.071. OpenSSL wall A/A
passed. The failed wall check is retained and its thresholds unchanged.
The raw file contains wall samples for audit, but the admitted comparison in
this report is the local thread-CPU comparison only. [pcc:unverified]

\newpage

![Identical-arm controls. Green band is the frozen individual-ratio interval; median bounds were checked separately.](timing-aa.png){width=85%}

## Setup and memory

The single cold setup observation consumed 316.481 ms thread CPU, including
reference loading, construction, validation, memory snapshots and context
creation. Its timed components were: reference loading 0.532 ms; all field
candidates/matrix 18.256 ms; source guards/order recurrence 2.849 ms; kernel
construction 59.589 ms; enumeration/map preparation 27.107 ms; fixture and
addition-reference generation with full-map checks 207.715 ms; OpenSSL setup
0.152 ms. These stages are one-time costs and are excluded from per-call
timing; none is silently treated as free. No repeated cold-setup distribution
was measured. [pcc:unverified]

The native process reported VmHWM 5,380 KiB after measurement. The wrapper's
child accounting reported maximum RSS 14,208 KiB across its command lifecycle;
these are different intervals and neither is a per-map allocation peak or an
E4 state-memory measurement. Hardware routing, ASIC/FPGA costs and an optimized
Fp5 implementation were not measured. [pcc:unverified]

## Conditional trigger-cost accounting

For each addition baseline, K below is the median paired thread-CPU ratio
trace/addition. In the explicit model of one such addition per ordinary step
and a trace call once per m steps, the additional CPU fraction is K/m. The
native runner computed the following median-based ceilings; these are a
sensitivity calculation, not a recommended or optimized cadence.
[pcc:unverified]

| Addition baseline | K | m for 10% extra | m for 1% extra |
|---|---:|---:|---:|
| Rust Fp affine | 133.759 | 1,338 | 13,376 |
| OpenSSL projective | 4,542.575 | 45,426 | 454,258 |
| OpenSSL + affine encoding | 253.963 | 2,540 | 25,397 |

These figures exclude carrier updates, return maps, routing, storage, mixing
and setup amortization. Isogeny-trigger frequency is separate from
distinguished-point collection frequency. There is no end-to-end walk
benchmark or measured square-root-of-ten benefit here. Round-72 extraction
remains separate. [pcc:unverified]
