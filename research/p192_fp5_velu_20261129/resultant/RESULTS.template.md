---
title: "P-192 degree-311: native resultant benchmark"
date: "2026-11-30"
geometry: margin=16mm
fontsize: 10pt
papersize: a4
---

**The native resultant evaluator is exact on the frozen qualification, but
slower than the existing rational evaluators at degree 311.** All 432
measured batches completed, with 744,480 map/addition calls after 82,720
warmup calls. The frozen A/A criteria accepted 30 of 48 controls; all 18
failures remain in the record. No unchanged retry was made. [pcc:unverified]

On the six-point workload, every map family's CPU and wall controls pass.
Arm-A CPU medians are 3,503,528.194 ns for the resultant, 100,551.769 ns
for GMP rational and 150,552.343 ns for PARI. The paired resultant/GMP
median is **34.324512** (observed range 27.191044--35.929083, n=9), and
resultant/PARI is **22.827680** (22.286227--24.156491, n=9). Ratios above
one mean the numerator takes longer. The same-backend resultant/Fp5-Horner
median is 18.387090 (15.554272--19.646266). These observations establish
no benefit from this generic resultant implementation at this degree;
they do not measure every possible optimized implementation.

## Exactness and execution boundary

The run `local-20261130-a` used frozen source commit
`2df9b656866aaef1c8a78c131be743bf7eedca3d`, published in PR #5790 before
execution. Result SHA-256:
`7323a49948c55626e40b2ca8c0b286fd3548bfcb96f5797bb6ce32fc79285248`.
All 25 pre/post hashes agree. The source-freeze report and failed development
attempts remain unchanged beside this result report.

The target, root sum, all 72 I/J pair quadratics, four Taylor coefficients
at 382 abscissas, all 310 nonzero kernel points and all 40 signed fixtures
pass. Five map families agree on full 49-byte outputs; three addition
families agree as well. Off-curve, noncanonical and extension inputs are
rejected at the applicable API, and derivative mutation/output negation
are detected. The construction evaluates the same normalized degree-311
map as the existing GMP D/N/M certificate. It introduces no curve transfer
or subgroup change. Standard P-192 UID: EC1P192Cp192h20829656e5e9.

Input parsing/import and reusable setup are outside query timing. Each
query checks its canonical source input, evaluates the map or addition,
checks the target and encodes the complete signed point. Arithmetic
allocation, FLINT-to-integer conversion and encoding are charged. FLINT
Horner uses the same full-point formula and output boundary; degree-one
and degree-five contexts both carry the already descended D coefficients.
The latter is a representation control, not a forced extension-field cost
for those coefficients. The resultant performs actual Fp5 work.

The isolated run took 31.489955 seconds on one reserved CPU (Xeon Platinum
8573C). The wrapper reported uncontended execution, 0.06 seconds other-CPU
activity, 647 involuntary switches, no major faults and max RSS 21,360 KiB.
Host visibility is partial: PSI is unavailable and some host threads remain
visible on the reserved CPU. A/A failures still disqualify their cells;
the uncontended wrapper does not override them. This is no L2 admission or
hardware bandwidth measurement.

## All workloads, including failed controls

![CPU medians and observed ranges. Hollow red marks fail A/A.](resultant-cpu.png)

Native arm-A ns/call, n=9. Min/max are observed ranges, not confidence
intervals. The one-point and signed-40 resultant cells fail both clocks;
their descriptive values remain visible and are not admitted comparisons.
The six-point workload was specified before the run, as were all other
panels and the admission rule. No panel has been discarded.

{{SUMMARY_TABLE}}

## Paired resultant comparisons on all workloads

The table copies native medians and ranges from paired rounds. Admission
requires both A/A controls and, for wall time, the uncontended receipt.
No cross-run ratios or ratios of medians replace paired native ratios.

{{RATIO_TABLE}}

## A/A controls

![All CPU A/A ratios; every failed arm pair stays visible.](resultant-aa.png)

Each family/workload/clock requires median A/B in [0.90,1.10] and all nine
ratios in [0.75,1.25]. The following are the 18 failures; the native record
also retains the 30 passes and every individual ratio.

{{FAILED_TABLE}}

## Setup, dependencies and retained costs

The candidate's kernel-to-resultant/target setup cost is 15,983,004 thread
CPU ns (one observation). This includes constructing the 28 stored kernel
multiples and reciprocal target reconstruction. Candidate contexts and
all reusable state total 16,382,327 CPU ns. Reference construction and
correctness qualification are separate stages, not hidden or amortized
away. Kernel-generator discovery was supplied, not rerun.

{{SETUP_TABLE}}

Nested setup rows overlap their parent and must not be added twice.
Horner/PARI start with a D polynomial; candidate construction starts with
the generator. These differing contracts preclude an unqualified setup
speed comparison. No repeated cold-start distribution or degree-scaling
experiment was performed.

FLINT package 3.1.3-2 (header 3.1.0), PARI 2.19.1, GMP 6.3.0 and OpenSSL
3.5.7 are pinned by hashes. C++17/g++ 14.2.0 performs the arithmetic,
driver, timer and statistics. Python only records/isolate-runs or renders
already-native values. The separate native audit checks all 481 incremental
records, exact batch schedule and counts, summaries, paired ratios and
admission. Four corrupted artifacts (median, missing batch, A/A decision,
round order) are rejected. This is a separate arithmetic replay by the
same author/host, not independent signed replication.

## Coverage and remaining scope

The prior matrix #5785 and this run cover all currently implemented local
map paths: Rust direct, sign-paired, Frobenius trace and polynomial; GMP
direct and rational; PARI; and native FLINT resultant, Fp5 Horner and Fp
Horner. The prescribed compatible local benchmark matrix is exhausted.
The native SQISign Fp2 x-only Montgomery code is not a direct comparator;
Sage/Magma are unavailable native controls in this environment, and the
upstream FLINT-source archive download failed HTTP 502. Those are access
or boundary limitations, not measured negative results.

Potential future work would require a new concrete implementation or
protocol: specialization/allocation reduction, degree scaling, another
host, or the complete E4 walk. Current measurements do not determine an
optimal isogeny cadence, memory-bandwidth behavior or collision law.
Round-72 extraction remains independently open. No new ECDLP solver or
attack-speedup claim is made.

The canonical component dashboard, all its rendered copies, the native-row
progress exporter and benchmark browse copies are updated. Existing result
files and plots remain historical evidence. The frozen source diagram is
unchanged because it documents the earlier pre-run state; this report's
plots describe the completed run. Full raw data is retained in Git; S3
custody availability is recorded separately in the PR and session log.

## Evidence

- `PROTOCOL.md`, `FROZEN_INPUTS.sha256`, `DEPENDENCIES.json`: prospective
  design, primary-source review and dependency receipts.
- `runs/local-20261130-a/`: result, incremental samples, isolation, host,
  linked libraries, pre/post hashes and exit receipts.
- `AUDIT.json`, `audit.cpp`, `check-results.sh`, `VALIDATION.txt`: native
  summary/schedule replay and four corruption controls.
- `REPORT.md` / `REPORT.pdf`: preserved source-freeze and toy report.
- Prior `../external/REPORT.pdf`: separate 594-batch matrix, not pooled
  with this run or silently replaced by it.
- Bench record `20261130T0055Z-p192-degree311-resultant`; new report and
  graphs are also copied to `benchmarks/20261130-p192-degree311-resultant`.
