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

|Workload / family|CPU ns/call median [min,max]|Wall ns/call median [min,max]|CPU/wall admission|
|---|---:|---:|---|
|single / flint resultant fp5|3440098.656 [3333712.125, 3827865.562]|3439963.469 [3333594.438, 3940662.906]|FAIL / FAIL|
|single / flint horner fp5|192413.492 [184908.578, 195082.656]|192407.773 [184900.539, 195076.672]|FAIL / FAIL|
|single / flint horner fp|191980.391 [186412.852, 836180.246]|192138.695 [186405.773, 836400.465]|FAIL / FAIL|
|single / gmp rational|100309.447 [95771.660, 114263.270]|100305.787 [96065.295, 114259.359]|PASS / PASS|
|single / pari|153426.746 [148768.492, 163822.742]|153421.268 [148762.826, 163816.498]|PASS / PASS|
|single / gmp affine|12505.172 [12143.685, 13119.367]|12504.723 [12143.172, 13995.765]|PASS / PASS|
|single / pari affine|3059.923 [2933.208, 3098.592]|3060.009 [2933.173, 3104.617]|PASS / PASS|
|single / openssl affine|8746.476 [8414.559, 9775.228]|8746.163 [8414.221, 9774.961]|PASS / PASS|
|legacy6 / flint resultant fp5|3503528.194 [3377961.972, 3831342.139]|3550295.056 [3378403.694, 3831483.194]|PASS / PASS|
|legacy6 / flint horner fp5|192795.402 [184831.894, 219538.015]|192788.947 [184826.629, 219935.992]|PASS / PASS|
|legacy6 / flint horner fp|191264.612 [186105.244, 202754.426]|191257.019 [186143.709, 202747.508]|PASS / PASS|
|legacy6 / gmp rational|100551.769 [99187.434, 140904.560]|100547.641 [99183.795, 140899.578]|PASS / PASS|
|legacy6 / pari|150552.343 [144429.488, 168895.138]|150546.422 [144445.422, 168889.895]|PASS / PASS|
|legacy6 / gmp affine|12632.082 [12337.914, 15212.640]|12631.551 [12337.386, 15212.194]|PASS / PASS|
|legacy6 / pari affine|3143.398 [3000.953, 4572.296]|3143.314 [3000.844, 4572.045]|FAIL / FAIL|
|legacy6 / openssl affine|8633.526 [8188.697, 15771.285]|8633.186 [8188.411, 15770.745]|FAIL / FAIL|
|signed40 / flint resultant fp5|3472297.500 [3393989.325, 5194897.975]|3472517.825 [3394158.550, 5194684.150]|FAIL / FAIL|
|signed40 / flint horner fp5|194318.462 [186972.744, 213409.775]|194311.094 [186969.000, 213405.781]|PASS / PASS|
|signed40 / flint horner fp|192480.379 [187470.214, 285348.293]|192472.518 [187462.325, 285385.032]|FAIL / FAIL|
|signed40 / gmp rational|100331.771 [96141.733, 342391.333]|100327.598 [96137.890, 342377.179]|FAIL / FAIL|
|signed40 / pari|151396.840 [148177.283, 217497.598]|151391.029 [148171.379, 217488.719]|FAIL / FAIL|
|signed40 / gmp affine|12344.855 [11895.332, 12926.384]|12344.410 [11894.894, 12926.008]|PASS / PASS|
|signed40 / pari affine|3054.332 [2890.235, 3256.840]|3056.342 [2894.712, 3256.693]|PASS / PASS|
|signed40 / openssl affine|8552.143 [8164.401, 9029.340]|8551.844 [8163.979, 9029.067]|PASS / PASS|

## Paired resultant comparisons on all workloads

The table copies native medians and ranges from paired rounds. Admission
requires both A/A controls and, for wall time, the uncontended receipt.
No cross-run ratios or ratios of medians replace paired native ratios.

|Workload / reference / clock|Paired ratio median [min,max]|Admitted|
|---|---:|---|
|single / pari / CPU|22.490 [21.758, 23.366]|FAIL|
|single / pari / wall|22.490 [21.763, 24.055]|FAIL|
|single / gmp rational / CPU|34.275 [29.571, 38.530]|FAIL|
|single / gmp rational / wall|34.275 [29.617, 39.667]|FAIL|
|single / flint horner fp5 / CPU|17.879 [17.356, 20.517]|FAIL|
|single / flint horner fp5 / wall|17.879 [17.357, 21.122]|FAIL|
|single / flint horner fp / CPU|17.541 [4.092, 19.939]|FAIL|
|single / flint horner fp / wall|17.537 [4.091, 20.509]|FAIL|
|legacy6 / pari / CPU|22.828 [22.286, 24.156]|PASS|
|legacy6 / pari / wall|22.830 [22.324, 25.347]|PASS|
|legacy6 / gmp rational / CPU|34.325 [27.191, 35.929]|PASS|
|legacy6 / gmp rational / wall|34.384 [27.193, 36.913]|PASS|
|legacy6 / flint horner fp5 / CPU|18.387 [15.554, 19.646]|PASS|
|legacy6 / flint horner fp5 / wall|18.415 [15.552, 19.648]|PASS|
|legacy6 / flint horner fp / CPU|18.691 [16.842, 20.554]|PASS|
|legacy6 / flint horner fp / wall|18.693 [16.871, 20.556]|PASS|
|signed40 / pari / CPU|22.905 [16.086, 33.194]|FAIL|
|signed40 / pari / wall|22.907 [16.092, 33.025]|FAIL|
|signed40 / gmp rational / CPU|34.769 [15.172, 36.787]|FAIL|
|signed40 / gmp rational / wall|34.771 [15.172, 36.788]|FAIL|
|signed40 / flint horner fp5 / CPU|17.950 [17.504, 26.543]|FAIL|
|signed40 / flint horner fp5 / wall|17.950 [17.505, 26.543]|FAIL|
|signed40 / flint horner fp / CPU|17.920 [13.589, 27.086]|FAIL|
|signed40 / flint horner fp / wall|17.925 [13.587, 27.086]|FAIL|

## A/A controls

![All CPU A/A ratios; every failed arm pair stays visible.](resultant-aa.png)

Each family/workload/clock requires median A/B in [0.90,1.10] and all nine
ratios in [0.75,1.25]. The following are the 18 failures; the native record
also retains the 30 passes and every individual ratio.

|Workload / family / clock|A/B median [min,max]|
|---|---:|
|single / flint resultant fp5 / CPU|1.011 [0.355, 1.129]|
|single / flint resultant fp5 / wall|1.011 [0.355, 1.162]|
|single / flint horner fp5 / CPU|0.983 [0.665, 1.061]|
|single / flint horner fp5 / wall|0.983 [0.610, 1.061]|
|single / flint horner fp / CPU|0.998 [0.973, 4.366]|
|single / flint horner fp / wall|0.998 [0.973, 4.367]|
|legacy6 / pari affine / CPU|0.999 [0.693, 1.237]|
|legacy6 / pari affine / wall|0.999 [0.691, 1.237]|
|legacy6 / openssl affine / CPU|1.009 [0.912, 1.572]|
|legacy6 / openssl affine / wall|1.009 [0.914, 1.572]|
|signed40 / flint resultant fp5 / CPU|1.004 [0.867, 1.510]|
|signed40 / flint resultant fp5 / wall|1.002 [0.867, 1.510]|
|signed40 / flint horner fp / CPU|0.990 [0.259, 1.320]|
|signed40 / flint horner fp / wall|0.990 [0.259, 1.320]|
|signed40 / gmp rational / CPU|1.002 [0.907, 3.444]|
|signed40 / gmp rational / wall|1.002 [0.869, 3.444]|
|signed40 / pari / CPU|0.992 [0.824, 1.402]|
|signed40 / pari / wall|0.992 [0.824, 1.402]|

## Setup, dependencies and retained costs

The candidate's kernel-to-resultant/target setup cost is 15,983,004 thread
CPU ns (one observation). This includes constructing the 28 stored kernel
multiples and reciprocal target reconstruction. Candidate contexts and
all reusable state total 16,382,327 CPU ns. Reference construction and
correctness qualification are separate stages, not hidden or amortized
away. Kernel-generator discovery was supplied, not rerun.

|Scope / stage|Thread CPU ns|Wall ns|
|---|---:|---:|
|parent / native reference contexts|189929230|189911620|
|parent / flint contexts and candidate|16382327|16381523|
|parent / qualification|3294820475|3301787713|
|nested FLINT / flint resultant from kernel with reciprocal target|15983004|15982838|
|nested FLINT / flint full point formula and D fixture import|239524|240235|
|nested reference / gmp field and source validation|8948728|8948617|
|nested reference / gmp kernel D N M construction|117061210|117056789|
|nested reference / gmp certificate validation|48134295|48133023|
|nested reference / gmp fixture import|434508|434883|
|nested reference / pari field curve and D import|333333|333742|
|nested reference / pari rational map construction from D|9444516|9445139|
|nested reference / pari coefficients and fixture import|404956|405111|
|nested reference / addition reference contexts|214020|214408|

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
