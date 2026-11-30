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

<!-- GENERATED TABLES -->
