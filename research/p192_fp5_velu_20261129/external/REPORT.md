---
title: "P-192 degree-311: matched external evaluator matrix"
date: "2026-11-30"
geometry: margin=17mm
fontsize: 10pt
papersize: a4
---

**All 594 measured batches completed; all 40 signed full-point fixtures agree
across seven map implementations and four addition references.** The one
isolated run took 80.946 seconds and exited 0. The frozen A/A tests accepted
55 of 66 family/workload/clock controls; eleven failed and remain visible.
No unchanged rerun was made. [pcc:unverified]

On the signed 40-point panel, arm-A thread-CPU medians were **108.751 µs** for
GMP rational evaluation, **167.550 µs** for PARI and **174.383 µs** for the
instrumented Rust polynomial evaluator. All three controls pass on this panel.
The paired Rust/PARI median is **1.040784** (observed range 0.933606–1.113434,
n=9); GMP/PARI is **0.651259** (0.607140–0.682269, n=9). A ratio above one
means the numerator takes longer. These are descriptive component observations,
not confidence intervals or evidence of an ECDLP attack speedup. [pcc:unverified]

## Boundary and execution

Curve: standard P-192, `EC1P192Cp192h20829656e5e9`. Degree: 311. The kernel
generator lies in the fixed field Fp[Z]/(Z^5-Z-8), with Frobenius eigenvalue
6 on the kernel. The rational-map coefficients descend to Fp. The GMP,
Rust-polynomial and PARI query paths use those base-field coefficients;
extension arithmetic belongs to construction and the direct/trace paths.
Thus a degree-five kernel does not force every query to use extension arithmetic.

Each query starts with an imported canonical native point, validates the
source, applies the map (or adds [17]G), validates the output and encodes a
full 49-byte point. Native allocation and output encoding are inside timing.
Import, reusable setup and comparison to the expected output are outside.
All implementations retain their original internal checks; Rust counters
remain enabled. One C++ FFI crossing per batch is charged. The 40-point
addition panel includes doubling and cancellation. This boundary differs
from older runs; do not combine their ratios.

![Frozen inputs, native query boundary and admission.](matrix-flow.png){width=95%}

Nine rounds, two identical arms per family, three workloads, 66 warm-ups and
788,256 measured calls. Arm and workload orders rotate as specified in
PROTOCOL.md. Every batch checks the last full output for every input; all
calls perform curve guards. The separate native audit recomputes every
stored timing summary, paired ratio, model threshold and admission decision,
and checks all 661 incremental records against the final JSON.

Host: Intel Xeon Platinum 8573C, Linux 6.18.57, CPU0, one native thread,
2-GiB virtual-memory limit, 256-MiB PARI stack, 240-second process cap.
Rust 1.100.1, g++14.2, GMP6.3.0, PARI2.19.1 and OpenSSL3.5.7. The wrapper
reports uncontended execution, 0.210 other CPU seconds, zero major faults
and 907 involuntary switches. PSI is unavailable and some threads cannot
be moved: this is partial host observability, not exclusive hardware or L2
admission. The process reports HWM 25,180 KiB; wait4 reports 25,100 KiB.
These are distinct receipts, not per-walk carrier memory.

\newpage

## All families and timing controls

![All arm-A CPU medians and observed min–max ranges, nine rounds. Red marks indicate failed CPU A/A controls. No failed cell is omitted.](matrix-cpu.png){width=100%}

![All 66 A/A controls. Each label is the stored median A/B; red cells fail the frozen median or individual-ratio bound.](matrix-aa.png){width=100%}

Acceptance requires median A/B in [0.90,1.10] and every paired ratio in
[0.75,1.25]. A comparison needs both relevant families to pass; wall also
requires the isolation receipt. Failed controls: Rust direct and PARI on
single-point reuse (both clocks), GMP affine on six points (both), Rust
direct and Rust affine on forty points (both), and OpenSSL affine on forty
points (wall only). All medians alone fall inside the median interval;
the outlying individual ratios cause rejection. No cause is established.

The primary Rust-polynomial/PARI comparison is admitted on six and forty
points, both clocks. Single-point comparisons against PARI are inadmissible.
The six-point CPU ratio is 1.037057 (0.974576–1.082811); forty-point wall
ratio is 1.039207 (0.933557–1.113382). No statistically resolved ordering
between the close Rust/PARI timings is claimed. [pcc:unverified]

## Setup, costs and conditional cadence

The combined setup and qualification took 3.026144 CPU seconds and 3.032057
wall seconds once. This is not a repeated cold-start estimate. Rust field/
Frobenius preparation cost 4.918 ms CPU, kernel/map preparation 26.630 ms,
D construction/descent 49.535 ms and certificate checking 564.712 ms.
GMP field validation cost 9.175 ms, kernel/D/N/M construction 120.887 ms and
certificate checking 51.140 ms. PARI curve/D import cost 0.135 ms and map
construction **from D** 9.452 ms. Obtaining D is an additional cost when
starting from the supplied kernel generator. Generator discovery is excluded.
These stage inputs differ, so their ratios would not be matched setup comparisons.

The original Rust operation counters are preserved per fixture in result.json.
They exclude wrapper checks/encoding and native-library internals; timings
charge those operations. The polynomial path's base-field arithmetic should
not be confused with the extension-field direct paths or a complete walk.

For the admitted signed40 CPU comparison, GMP rational/PARI addition has
median K=33.055315; GMP rational/OpenSSL full-output addition has K=11.529384.
In the conditional model K/m <= epsilon, these give respectively m>=331 or
116 for 10% added cost and m>=3306 or 1153 for 1%. These thresholds use the
**observed median K**, not a worst-case guarantee. Setup, carrier updates,
return maps, routing, storage and mixing are excluded. They neither optimize
m nor establish a distinguished-point frequency. All 168 model rows, with
their individual admission status, are retained in AUDIT.json.

## Coverage and remaining obligations

This completes the frozen matrix of all seven currently implemented map
paths and four matched addition references at three reuse levels. It does
not exhaust every possible implementation. The external-engine inventory
in REQUIREMENTS.md distinguishes unavailable engines from unimplemented
ports. Sage is absent and its Python-backed execution conflicts with the
repository's explicit native research requirement. Magma is absent; its
remote calculator cannot provide matched local timings. A generic native
square-root Vélu path with this exact short-Weierstrass/Fp5 input and signed
base-field output contract has not been implemented here. The upstream
C+FLINT archive fetch returned HTTP502; no result is attributed to it.

Round-72 extraction, the E4 carrier/return map, complete orbit walks, hardware
bandwidth and attack-level performance remain outside these measurements.
There is no new PCC claim, novelty claim or globally fastest-tool claim.
PARI and the separate GMP implementation share GMP integer arithmetic;
their isogeny and polynomial implementations differ. This is same-author,
same-host evidence, without an external reviewer signature.

## Reproduction and custody

Source/protocol and 19 hashes were published before timing in PR #5781,
execution commit `6100d3cfe985` (full ID in source-commit.txt). Build logs retain
the initial unavailable-PARI-symbol error and its pre-run correction; eight
native test functions passed before freeze. Result SHA256:

```text
53575ee6b089b49e9c3501a6d7701e6e25b9f15a925423a08465e28674ec343f
```

Pre/post manifests match. All raw samples, host receipts and command status
are under `runs/local-20261130-a/`. No scientific retry occurred.

`build.sh` builds the measured native sources. `run-local.sh`, invoked through
the registered benchrec record, applies the frozen resource/isolation limits.
`audit.cpp` reads retained outputs only; `check-results.sh` reproduces its
validation and corruption controls. `render.py` formats native measurements
without recomputing statistics; `build-report.sh` renders both report copies.
No S3 upload is claimed; local/Git custody continues the recorded exception.
The global benchmark gate retains 121 historical problems across its prior
454 records; this run's changed-record check is reported separately.

Primary sources reviewed: the official PARI ellisogeny API and released
ellisog.c; Sage's standard/square-root Vélu documentation; the Magma
IsogenyFromKernel handbook; and the original square-root Vélu software page.
Links and availability receipts are in REQUIREMENTS.md. The research KB
wrapper is unavailable. Frozen historical measurements remain unchanged.

\newpage

## Complete arm-A table: single

Microseconds per call, native median [min, max], nine rounds. “Fail” means the family’s timing control rejects that clock; it is not a correctness failure.

| Family | CPU µs [min, max] | CPU A/A | Wall µs [min, max] | Wall A/A |
|---|---:|---|---:|---|
| Rust direct | 20820.173 [19602.040, 33449.842] | **Fail** | 20818.781 [19604.487, 33465.046] | **Fail** |
| Rust paired | 11179.225 [10645.255, 12599.962] | Pass | 11178.386 [10644.558, 12599.035] | Pass |
| Rust trace | 2280.412 [2090.147, 2395.007] | Pass | 2280.179 [2089.977, 2394.775] | Pass |
| Rust polynomial | 171.353 [165.292, 184.016] | Pass | 171.336 [165.276, 183.993] | Pass |
| GMP direct | 16835.802 [16276.805, 18698.746] | Pass | 16837.692 [16275.854, 18684.755] | Pass |
| GMP rational | 107.911 [102.567, 113.989] | Pass | 107.902 [102.558, 113.885] | Pass |
| PARI map | 167.282 [156.849, 176.815] | **Fail** | 169.637 [156.857, 176.803] | **Fail** |
| Rust affine add | 19.032 [17.954, 23.774] | Pass | 19.030 [17.951, 23.771] | Pass |
| GMP affine add | 13.147 [12.895, 14.241] | Pass | 13.146 [12.896, 14.240] | Pass |
| PARI affine add | 3.237 [2.965, 3.464] | Pass | 3.236 [2.965, 3.464] | Pass |
| OpenSSL affine add | 9.511 [8.939, 10.051] | Pass | 9.510 [8.938, 10.050] | Pass |

| Map / PARI paired ratio | CPU median [min, max] | Admit | Wall median [min, max] | Admit |
|---|---:|---|---:|---|
| Rust direct | 126.291262 [120.598720, 191.953364] | **No** | 126.291613 [114.347574, 192.054886] | **No** |
| Rust paired | 67.869571 [64.767723, 74.278222] | **No** | 67.861610 [61.741746, 74.270584] | **No** |
| Rust trace | 14.050563 [11.994398, 14.813056] | **No** | 13.409678 [11.994315, 14.812803] | **No** |
| Rust polynomial | 1.024336 [0.948535, 1.116206] | **No** | 1.024307 [0.948513, 1.116143] | **No** |
| GMP direct | 102.121592 [96.612978, 110.231252] | **No** | 101.770952 [96.631008, 110.145555] | **No** |
| GMP rational | 0.646326 [0.610304, 0.670348] | **No** | 0.646241 [0.590322, 0.670278] | **No** |

Full A/B arms, every paired ratio and all conditional models are retained in result.json and AUDIT.json. [pcc:unverified]

\newpage

## Complete arm-A table: legacy6

Microseconds per call, native median [min, max], nine rounds. “Fail” means the family’s timing control rejects that clock; it is not a correctness failure.

| Family | CPU µs [min, max] | CPU A/A | Wall µs [min, max] | Wall A/A |
|---|---:|---|---:|---|
| Rust direct | 21018.900 [20436.889, 23625.971] | Pass | 21017.604 [20435.668, 23624.473] | Pass |
| Rust paired | 10988.880 [10542.663, 12223.846] | Pass | 10989.072 [10542.819, 12224.099] | Pass |
| Rust trace | 2245.175 [2174.003, 2441.044] | Pass | 2244.979 [2173.803, 2440.817] | Pass |
| Rust polynomial | 171.736 [166.506, 178.507] | Pass | 171.714 [166.688, 178.485] | Pass |
| GMP direct | 16921.116 [16100.935, 22104.966] | Pass | 16920.216 [16101.795, 22112.539] | Pass |
| GMP rational | 109.377 [101.532, 115.155] | Pass | 109.369 [101.524, 115.145] | Pass |
| PARI map | 163.524 [158.528, 177.264] | Pass | 163.513 [158.516, 177.250] | Pass |
| Rust affine add | 19.594 [18.124, 20.461] | Pass | 19.592 [18.122, 20.459] | Pass |
| GMP affine add | 14.315 [12.598, 16.381] | **Fail** | 14.314 [12.597, 16.380] | **Fail** |
| PARI affine add | 3.361 [3.212, 3.832] | Pass | 3.360 [3.211, 3.831] | Pass |
| OpenSSL affine add | 9.298 [8.708, 10.263] | Pass | 9.297 [8.708, 10.262] | Pass |

| Map / PARI paired ratio | CPU median [min, max] | Admit | Wall median [min, max] | Admit |
|---|---:|---|---:|---|
| Rust direct | 126.456758 [119.620143, 145.981312] | Yes | 126.444576 [119.607885, 145.983124] | Yes |
| Rust paired | 67.148839 [64.328453, 74.993454] | Yes | 67.149568 [64.343972, 74.995214] | Yes |
| Rust trace | 13.826159 [12.421866, 15.177912] | Yes | 13.825876 [12.421679, 15.180708] | Yes |
| Rust polynomial | 1.037057 [0.974576, 1.082811] | Yes | 1.037007 [0.974407, 1.082761] | Yes |
| GMP direct | 104.880352 [98.779443, 125.442201] | Yes | 104.881925 [98.784994, 125.479791] | Yes |
| GMP rational | 0.653485 [0.619651, 0.686532] | Yes | 0.653400 [0.619639, 0.686523] | Yes |

Full A/B arms, every paired ratio and all conditional models are retained in result.json and AUDIT.json. [pcc:unverified]

\newpage

## Complete arm-A table: signed40

Microseconds per call, native median [min, max], nine rounds. “Fail” means the family’s timing control rejects that clock; it is not a correctness failure.

| Family | CPU µs [min, max] | CPU A/A | Wall µs [min, max] | Wall A/A |
|---|---:|---|---:|---|
| Rust direct | 21166.313 [19983.348, 21807.645] | **Fail** | 21165.655 [19984.835, 21939.789] | **Fail** |
| Rust paired | 11237.857 [10690.846, 12298.482] | Pass | 11237.538 [10690.549, 12303.120] | Pass |
| Rust trace | 2295.858 [2169.514, 2798.802] | Pass | 2295.702 [2169.360, 2869.746] | Pass |
| Rust polynomial | 174.383 [162.156, 189.715] | Pass | 174.364 [162.136, 189.696] | Pass |
| GMP direct | 17045.474 [16390.353, 18554.588] | Pass | 17044.893 [16391.787, 18553.908] | Pass |
| GMP rational | 108.751 [105.453, 113.754] | Pass | 108.742 [105.465, 113.745] | Pass |
| PARI map | 167.550 [158.638, 175.883] | Pass | 167.785 [158.627, 175.871] | Pass |
| Rust affine add | 18.400 [16.911, 20.316] | **Fail** | 18.397 [16.909, 20.313] | **Fail** |
| GMP affine add | 13.429 [12.886, 14.023] | Pass | 13.428 [12.885, 14.024] | Pass |
| PARI affine add | 3.285 [2.855, 4.072] | Pass | 3.291 [2.855, 4.072] | Pass |
| OpenSSL affine add | 9.389 [8.807, 10.810] | Pass | 9.388 [8.806, 11.947] | **Fail** |

| Map / PARI paired ratio | CPU median [min, max] | Admit | Wall median [min, max] | Admit |
|---|---:|---|---:|---|
| Rust direct | 126.328476 [115.053474, 133.008384] | **No** | 126.147138 [115.069619, 133.009460] | **No** |
| Rust paired | 67.391542 [61.703495, 74.553957] | Yes | 67.394120 [61.705737, 74.553085] | Yes |
| Rust trace | 13.789451 [12.534380, 16.021212] | Yes | 13.790573 [12.534280, 16.428431] | Yes |
| Rust polynomial | 1.040784 [0.933606, 1.113434] | Yes | 1.039207 [0.933557, 1.113382] | Yes |
| GMP direct | 101.782171 [94.366923, 106.212227] | Yes | 102.374497 [94.381398, 106.215522] | Yes |
| GMP rational | 0.651259 [0.607140, 0.682269] | Yes | 0.651245 [0.607254, 0.682264] | Yes |

Full A/B arms, every paired ratio and all conditional models are retained in result.json and AUDIT.json. [pcc:unverified]
