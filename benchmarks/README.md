# Benchmarks

The visual record of every performance measurement and speedup: report PDFs,
graphs (SVG) and PNG renders, one directory per entry
(`<YYYYMMDD>-<slug>/`). The study directory linked from each row holds the
raw records, sources and inputs and is the source of truth; the files here
are copies for browsing (AGENTS.md "Performance results also land in
`benchmarks/`"). Not to be confused with `benches/` (Cargo bench sources).

**Validation gate (owner, 2026-10-19).** A row is listed here only with a replay
certificate, a validator report and a matched rho reference named by its
directory's `VALIDATION.json` (AGENTS.md, "Validation gate";
[`docs/VALIDATION_GATE.md`](../docs/VALIDATION_GATE.md)). Every row below that
predates the gate is frozen in [`PRE_GATE.json`](PRE_GATE.json) and is
**unvalidated (pre-gate)** until a validation sweep verdict or a
`VALIDATION.json` validates it. `python3 scripts/validation_gate.py check`
lists each row's standing.

Prime-field rootfinder v1-vs-v2 isolated paired A/B (diagnostic, outside
admitted performance results): [frozen p31 control, 2026-12-10](20261210-rootfind-v1-v2-p31-isolated/README.md).
The formal run of the same two arms as the pinned entry above, under
`tools/isolated_bench.py` (cpus 2-11,34-43, other-CPU ≤ 4, host load 2.7,
`contended: false`): full-method wall medians v1 37.92 ms vs v2 21.89 ms →
**1.73x**; relations 23.06 → 7.79 ms (2.96x); prepare 11.10 → 10.00 ms.
Both arms recover and verify scalar 20261127; charged `S` per target
unchanged; the trial stream differs (256 vs 8 walk lanes), as documented
for the identity. A second quiet window of the same code measured 1.87x
(`research/rootfind_runtime_reduce_20261210/results/isolated2/`).
[chart](20261210-rootfind-v1-v2-p31-isolated/chart.svg) ·
[study](../research/rootfind_runtime_reduce_20261210/). `[pcc:unverified]`

Prime-field rootfinder v1-vs-v2 pinned contended A/B (diagnostic, outside
admitted performance results): [frozen p31 control, 2026-12-10](20261210-rootfind-v1-v2-p31/README.md).
The custom prime-field rootfinder's production pipeline (p = 2^31−1,
y² = x³−3x+21, r = 2147487637, factor base A = 640, one target, seed
20261126) on a shared Threadripper PRO 9975WX at load ≈ 60:
`rootfind-floor-batch-v1:m=3` + `walk-prime-batch-8` against
`rootfind-floor-batch-v2:m=3,threads=8` + `walk-prime-batch-256`,
interleaved ABAB rounds, 5 repeats per arm per round, pinned taskset 2-11.
Full-method wall medians 63.53 ms vs 55.88 ms (ratio 1.137 at contended
load; the threaded arm degrades more as the host fills; the isolated paired
A/B under `tools/isolated_bench.py` follows in the same branch). Both arms
recover and verify scalar 20261127; charged S per target unchanged.
[chart](20261210-rootfind-v1-v2-p31/chart.svg) ·
[study](../research/rootfind_runtime_reduce_20261210/). `[pcc:unverified]`

Diagnostic prime-field m3 projected-AllSAT B8 control (outside admitted performance results):
[four required p131071/B8 solver rows, 2026-12-08](20261208-m61-m3-projected-allsat-b8/README.md).
CaDiCaL exhausted the absent target and CryptoMiniSat exhausted the planted
target after one checked relation; the complementary two cells timed out at
the frozen 120-second cap. The registered G0 gate therefore stopped before
rank, B16 and held-out B32. The exact normalized native 2+1 comparator used a
112-addition/112-entry shared table plus 32 query additions across both
targets; its wall readings rebuilt setup per target and are not a shared-table
timing comparison. [Run report](20261208-m61-m3-projected-allsat-b8/RUN_REPORT.pdf) ·
[result PDF](20261208-m61-m3-projected-allsat-b8/RESULTS.pdf) ·
[study](../research/m61_m3_projected_allsat_20261208/). `[pcc:unverified]`

Diagnostic E40 five-column selector-SAT G0 control (outside admitted performance results):
[six required p8191/B8 solver rows, 2026-12-08](20261208-m61-dickson-m5-selector-sat-g0/README.md).
CaDiCaL and CryptoMiniSat ordinary CNF completed the planted and absent
controls with checked models or proof custody; the CryptoMiniSat CNF-XOR
absent row timed out at the frozen 120.014-second runner wall without a
verdict, so the registered mixed-rendering protocol stopped before B16. The
shared five-vCPU Xeon 8573C host, one-thread/2 GiB child limits, and solver-
native counters are diagnostic only; no cross-backend speed, asymptotic, or
end-to-end ECDLP claim is made. [Run report](20261208-m61-dickson-m5-selector-sat-g0/RUN_REPORT.pdf) ·
[result PDF](20261208-m61-dickson-m5-selector-sat-g0/RESULTS.pdf) ·
[study](../research/m61_dickson_m5_sat_20261208/). `[pcc:unverified]`

Diagnostic E40 five-column ordinary-CNF B16 control (outside admitted performance results):
[four required p8191/B16 solver rows, 2026-12-08](20261208-m61-dickson-m5-cnf-b16/README.md).
CaDiCaL completed the planted row with an independently replayed SAT model;
both CryptoMiniSat rows and the CaDiCaL absent row timed out at the frozen
120-second cap without verdicts. The registered protocol therefore rejects
this exact direct selector representation at B16 and does not admit the held
field. The shared five-vCPU Xeon 8573C host, one-thread/2 GiB child limits and
solver-native counters are diagnostic only; no cross-backend speed,
asymptotic or end-to-end ECDLP claim is made.
[Run report](20261208-m61-dickson-m5-cnf-b16/RUN_REPORT.pdf) ·
[result PDF](20261208-m61-dickson-m5-cnf-b16/RESULTS.pdf) ·
[study](../research/m61_dickson_m5_cnf_b16_20261208/). `[pcc:unverified]`

Diagnostic scaled Rust split-domain operation counts (outside admitted performance results):
[six planted S4 cases, 2026-12-08](20261208-split-domain-scaling/README.md).
On the 4,096,000-cell, 528-point case, grid charges fell from 46,513,050 to
18,213,850 field operations and interpolation charges from 309,157,200 to
208,548,796. These are partial operation counts, not complete-solver or
elapsed-time results; cached helpers are not source-pinned.
[Report](20261208-split-domain-scaling/chart.pdf) ·
[study](../research/summation_split_scaling_20261208/). `[pcc:unverified]`

Diagnostic conditional Rust tensor-loop comparison (outside admitted performance results):
[28 previously inspected S4 cases, 2026-12-07](20261207-split-domain-axis-adaptive/README.md).
The candidate reduced simulated L1 misses in five of eight larger cases versus
the reordered loop, but used more instructions in all 20 small cases. This
producer-checked simulation does not establish wall-time performance.
[Report](20261207-split-domain-axis-adaptive/report.pdf) ·
[study](../research/summation_split_axis_adaptive_20261207/). `[pcc:unverified]`

Diagnostic Rust prefix-local power-table comparison (outside admitted performance results):
[28 previously inspected S4 cases, 2026-12-07](20261207-split-domain-axis-powertable/README.md).
The candidate reduced simulated L1 misses on seven of eight larger cases versus
the reordered loop, but used more instructions on all 20 small cases. This
producer-checked model does not establish wall-time performance.
[Report](20261207-split-domain-axis-powertable/report.pdf) ·
[study](../research/summation_split_axis_powertable_20261207/). `[pcc:unverified]`

Diagnostic Rust tensor reciprocal reduction (outside admitted performance results):
[28 previously inspected S4 cases, 2026-12-07](20261207-split-domain-axis-barrett/README.md).
The candidate used fewer instructions on 12 smaller-field cases and more on
eight larger-field cases. This producer-checked model does not price divisions
or establish wall-time performance.
[Report](20261207-split-domain-axis-barrett/report.pdf) ·
[study](../research/summation_split_axis_barrett_20261207/). `[pcc:unverified]`

Diagnostic guarded Rust tensor reciprocal (outside admitted performance results):
[28 previously inspected S4 cases, 2026-12-07](20261207-split-domain-axis-barrett-guarded/README.md).
The candidate used more instructions on 12 smaller-field cases and fewer on
eight larger-field cases. This producer-checked model does not price divisions
or establish wall-time performance.
[Report](20261207-split-domain-axis-barrett-guarded/report.pdf) ·
[study](../research/summation_split_axis_barrett_guarded_20261207/). `[pcc:unverified]`

Diagnostic Rust bounded tensor-loop comparison (outside admitted performance results):
[28 previously inspected S4 cases, 2026-12-07](20261207-split-domain-axis-blocked/README.md).
The blocked loop reduced simulated L1 data misses on all eight larger cases
versus the reordered loop, but used more instructions on eight of 20 small
cases. This producer-checked model does not establish wall-time performance.
[Report](20261207-split-domain-axis-blocked/report.pdf) ·
[study](../research/summation_split_axis_blocked_20261207/). `[pcc:unverified]`

Diagnostic Rust tensor loop-order cache model (outside admitted performance results):
[eight correlated larger S4 grids, 2026-12-07](20261207-split-domain-axis-cache/README.md).
The contended-host Callgrind two-level model recorded more L1 data misses for
the reordered loop in all eight cases; candidate/baseline ratios ranged from
1.068 to 24.998. Baseline repeats matched. This is a producer-checked model,
not a hardware-counter or wall-time comparison.
[Report](20261207-split-domain-axis-cache/report.pdf) ·
[study](../research/summation_split_axis_cache_20261207/). `[pcc:unverified]`

Diagnostic Rust tensor loop-order per-case profile (outside admitted performance results):
[20 previously inspected S4 systems, 2026-12-07](20261207-split-domain-axis-cells-ir/README.md).
On the contended AMD Threadripper PRO 9975WX, the candidate recorded fewer
Callgrind instructions in all 20 separate case profiles, ranging from 0.533%
to 17.958% fewer; every baseline repeat matched. This post-hoc, producer-checked
observation is not a wall-time comparison.
[Report](20261207-split-domain-axis-cells-ir/report.pdf) ·
[study](../research/summation_split_axis_cells_20261207/). `[pcc:unverified]`

Diagnostic Rust tensor loop-order screen (outside admitted performance results):
[20 fixed S4 systems, 2026-12-07](20261207-split-domain-axis-ir/README.md).
On the contended AMD Threadripper PRO 9975WX, Callgrind recorded 76,207,508
baseline and 69,416,834 candidate instructions over 220 basis calls per
arm; the baseline repeat matched. The candidate count was 8.911% lower on
this panel. This producer-checked observation is not a wall-time comparison.
[Report](20261207-split-domain-axis-ir/report.pdf) ·
[study](../research/summation_split_axis_20261207/). `[pcc:unverified]`

Diagnostic Rust power-cache same-crate control (outside admitted performance results):
[20 previously inspected S4 systems, 2026-12-07](20261207-split-domain-powercache-samecrate-ir/README.md).
The contended-host Callgrind run on AMD Threadripper PRO 9975WX recorded
74,656,775 baseline and 75,533,673 candidate instructions over 220 calls per
arm; the baseline repeat matched. The candidate count was 1.175% higher. This
post-hoc producer-checked control is not a wall-time comparison.
[Report](20261207-split-domain-powercache-samecrate-ir/report.pdf) ·
[study](../research/summation_split_powercache_20261207/). `[pcc:unverified]`

Diagnostic Rust interpolation power-cache screen (outside admitted performance results):
[20 fixed S4 systems, 2026-12-07](20261207-split-domain-powercache-ir/README.md).
On the local AMD Threadripper PRO 9975WX, the contended-host Callgrind run
recorded 74,884,376 baseline and 75,636,314 candidate instructions over 220
basis calls per arm; the baseline repeat matched. The candidate count was
1.004% higher and was not integrated. This is an unreviewed instruction count,
not a wall-time comparison. [Report](20261207-split-domain-powercache-ir/report.pdf) ·
[study](../research/summation_split_powercache_20261207/). `[pcc:unverified]`

Diagnostic native split-domain polynomial kernel (outside admitted performance results):
[20 fixed S4 systems, 2026-12-07](20261207-split-domain-s4-confirm-ir/README.md).
The local Callgrind run recorded 100,754,454 baseline and 73,631,571
candidate instructions across 220 basis calls per arm; a baseline repeat
recorded the same instruction count. Full basis outputs matched on every
call. These are unreviewed instruction counts, not isolated wall times or an
end-to-end solve. [Report](20261207-split-domain-s4-confirm-ir/report.pdf) ·
[raw data](../research/summation_split_groebner_20261207/reports/run-20261207T2207Z-callgrind-confirmation/).
`[pcc:unverified]`

Diagnostic E40 m8 coordinate-filter control (outside admitted performance results):
[18 fixed p8191/B32 partitions, 2026-12-04](20261204-m61-dickson-m8-coordinate-filter/README.md).
The source-frozen Rust producer explicitly tested 14,976 middle pairs,
emitting 25 distinct rows of rank 18/18; a held-out coordinate target
descended after 256 query joins. Producer/verifier walls were
18.596/26.018 ms on the shared AMD EPYC 9V74 Cloud CPU under 10 s and
512 MiB child caps. The `D_512` coordinate predicate is cheap, but this
reference still discovers pairs in `Θ(B⁴)` time. The timing is diagnostic,
with no matched-rho speed ratio. [Study](../research/m61_dickson_m8_coordinate_filter_20261204/REPORT.md) ·
[run PDF](20261204-m61-dickson-m8-coordinate-filter/RUN.pdf) ·
[result PDF](20261204-m61-dickson-m8-coordinate-filter/REPORT.pdf).

Diagnostic E40 m8 signed-relation census (outside admitted performance results):
[one p8191/B32 residual, 2026-12-04](20261204-m61-dickson-m8-toy/README.md).
The exact 4+4 reference used 48,960 table entries and 7,314,834 recorded
field multiplications to find 1,385 relations, with 18/18 rank over `F_59`;
producer call wall was 0.100904 s. AMD EPYC 9V74, shared Cloud CPU with no
core pinning, 512 MiB/120 s child caps. The fixed-residual toy has no
fast extractor or arbitrary-target descent. [Study](../research/m61_dickson_m8_census_20261204/) ·
[run PDF](20261204-m61-dickson-m8-toy/RUN.pdf) ·
[result PDF](20261204-m61-dickson-m8-toy/REPORT.pdf). `[pcc:unverified]`

Diagnostic E40 six-column census (outside admitted performance results):
[256 complete toy coordinate decisions, 2026-12-04](20261204-m61-dickson-m6-census/README.md).
At p131071/B16 and B32, the native 3+3 reference found 2/29 exact
relations with modular ranks 2/8 and 11/11. The signed triple tables
had 448/1,320 entries; local combined producer wall was 0.0992 s on
an AMD EPYC 9V74 shared 5-vCPU Cloud host under a 2 GiB address-space
and 120 s wall cap. The independent verifier accepted every row and
rejected one raw x-field mutation. This cubic-table toy result has no
complete M61 or matched-rho speed ratio.
[Study](../research/m61_dickson_m6_20261204/REPORT.md) ·
[run PDF](20261204-m61-dickson-m6-census/RUN.pdf) ·
[results PDF](20261204-m61-dickson-m6-census/RESULTS.pdf).

Diagnostic Dickson y-chart Rust coordinate-input panel (outside admitted performance results):
[13 scheduled cells, 2026-12-04](20261204-m61-dickson-y-matrix-rust/README.md).
Four B4 coordinate verdicts completed; five B8 allocation failures and
four B16 gated constructions were censored. At p367/B4 the two F4
inputs used 669 terms each and 2,181,830,911/2,179,827,850 partial
row-reduction equivalents; child walls were 0.725/0.624 s on a shared
five-vCPU local host. The separate Rust analyzer verified build/pre/post
custody, complete replay and mutations. No full-query or matched-rho
speed ratio follows. [Native run report](20261204-m61-dickson-y-matrix-rust/RUN.pdf) ·
[native results PDF](20261204-m61-dickson-y-matrix-rust/RESULTS.pdf).

Diagnostic five-column Dickson coordinate panel (outside admitted performance results):
[Eight native paired toy cells, 2026-12-04](20261204-m61-dickson-m5/README.md).
The F4 coordinate solver completed the B8 planted relation and absent miss;
four B16 and two B32 cells were resource-censored. B8 F4 row reduction alone
counted 76,861,528/36,618,144 multiplication equivalents, while the full
2+3 comparator query counted 162/2,160 Fp multiplications; these scopes do
not form a cost ratio. Complete F4 work, relation rank, descent and matched
rho remain open. The shared five-vCPU AMD EPYC 9V74 Cloud host and 2 GiB
child cap give local diagnostics only. Historical Python-scheduled controls
remain labeled in the entry.
[Study](../research/m61_dickson_m5_20261204/) ·
[native report](../research/m61_dickson_m5_20261204/reports/native-20261204T0347Z/REPORT.md) ·
[result PDF](20261204-m61-dickson-m5/REPORT.pdf).

Historical Python-scheduled Dickson y-chart diagnostic panel (retained provenance):
[13 scheduled cells, 2026-12-04](20261204-m61-dickson-y-matrix/README.md).
Four coordinate verdicts completed; nine were censored (five B8 external
allocation failures, four gated B16 constructions). At p367/B4 the two F4
cases used 669 input terms each and 2,181,830,911/2,179,827,850 row
multiplication equivalents; external child wall was 0.834/0.607 s. AMD EPYC
9V74, shared 5-vCPU Cloud host, 2 GiB child cap, no CPU pinning; local EKS
deviation. These are partial counters, with no full-query or matched-rho
speed ratio. [Study](../research/m61_dickson_y_matrix_20261204/) ·
[run report](20261204-m61-dickson-y-matrix/RUN.pdf) ·
[result PDF](20261204-m61-dickson-y-matrix/RESULTS.pdf).

Diagnostic Dickson quartic coordinate-input panel (outside admitted performance results):
[13 exact target/control cells, 2026-12-04](20261204-m61-dickson-quartic-solver/README.md).
At B16 the native symbolic phase used 51,825–155,654 recorded Fp multiplications
against 7,776–7,840 for the exact 2+2 table plus one query; native F4 reported
2.206–2.208 billion charged row equivalents and producer wall 0.669–0.764 s.
The 5-vCPU AMD EPYC 9V74 cloud-container runs had a 2 GiB child cap and no
CPU pinning. All 13 selected controls completed without censoring; complete
F4 accounting, relation collection, descent and matched rho are missing.
[Study](../research/m61_dickson_quartic_solver_20261203/) ·
[baseline run](../research/m61_dickson_quartic_solver_20261203/reports/run-20261204T0015Z/RUN.md) ·
[native run](../research/m61_dickson_quartic_solver_20261203/reports/run-20261204T0038Z/RUN.md) ·
[result PDF](20261204-m61-dickson-quartic-solver/RESULTS.pdf).

Diagnostic 120-bit prime compact-isogeny construction (outside admitted performance results):
[32 explicit images, 218 independently replayed steps and 64 altered-root rejections](20261130-conductor120-compact-qualification-a-l0/README.md).
Exact prime/order/kernel checks pass; global conductor review, conventional target coefficients and matched120 endpoint measurements remain open. [pcc:unverified]

Diagnostic Fp5 degree311 kernel-pole qualification (outside admitted performance results):
[All310 supplied poles and selected signed cosets,2026-11-30](20261130-p192-degree311-fp5-poles/README.md).
All323 original/fresh/checker inputs match; nine artifact corruptions reject.
Guarded pole624M/622A versus generic160M/158A retains a regression; finite cosets
654M/636A/1I versus947M/938A/1I. Native calls and descriptive resources only;
arbitrary Fp5 outputs and full-order scalar extraction remain untested.

Diagnostic Round72 public-coordinate coverage (outside admitted performance results):
[Fixed prefixes and full controls, 2026-11-30](20261130-p192-round72-public-coverage/README.md).
All 24 original/fresh cases match, with eight corruption rejections; main results
are bounded no-hits through index 4095. Separate native costs and descriptive
resources on Xeon 8573C/CPU 0; no full-order extraction or timing admission.

Diagnostic signed-extension degree311 jets (outside admitted performance results):
[Guarded Fp2 coordinates,2026-11-30](20261130-p192-degree311-signed-extension-jet/README.md).
P192 nonpole core646M/632A/1I,654M/636A/1I with guards versus generic947M/938A/1I;
toy with guards38M/20A/1I versus23M/14A/1I, retaining the regression.
Three fresh semantic comparisons and ten corrupted-record rejections pass;
both wrong-derivative controls stay on curve and reject exact signed equality.
Xeon8573C/CPU0, descriptive resources, no L2/S3 or timing-ratio admission.
[Report PDF](20261130-p192-degree311-signed-extension-jet/RESULTS.pdf).
Full-order extraction and cheap same-curve CM action remain open. [pcc:unverified]

Invalid endpoint-qualification attempt (outside admitted result tables):
[Degree311/Round72 source and codomain, 2026-11-30](20261130-p192-degree311-round72-endpoint/README.md).
Native arithmetic and per-case O2 comparisons passed, but replay aggregation
failed with missing file bindings; planned mutations were not reached.
Existing outputs are retained for separately recorded supplementary qualification.
[Failure report](20261130-p192-degree311-round72-endpoint/FIRST_ATTEMPT.pdf).
[pcc:unverified]

Diagnostic quadratic-input bridge (outside the admitted IC table):
[Degree311 actual Round72 shift, 2026-11-30](20261130-p192-degree311-quadratic-bridge/README.md).
48 toy points and all 23 P192 named checks pass; fresh O2 replay matches.
Actual shift: 947 extension multiply calls, 938 add calls and one inversion,
including two curve guards. These opaque calls have different internal costs.
Xeon8573C/CPU0, no dedicated occupancy monitor or L2 admission; descriptive
timing only. [Report PDF](20261130-p192-degree311-quadratic-bridge/RESULTS.pdf).
[pcc:unverified]

Diagnostic completed compact endpoint panel for an80-bit prime parameter (outside admitted performance results):
[32 targets/six rounds/three arms,2026-11-30](20261130-conductor80-compact-endpoints-resume-v6-f-l0/README.md).
161-bit field/32-bit subgroup; cold E/C medians rho228.063/241.172ms,
BSGS395.606/407.982ms; bounded IC0/192 each at B32/cap10,000.
6179 endpoint plus1601 compact GP checks pass;301056 scalar calls/100352 actual lifts.
AMD EPYC9V74/localLinux; L0 clocks unadmitted. Whole-round restart preserves all failures
and separate-process provenance; global80End/conventional domain equation remain open.
[Three-page report](20261130-conductor80-compact-endpoints-resume-v6-f-l0/report.pdf). [pcc:unverified]

Diagnostic resource-censored predecessor:
[6342 rows retained at1,800s cap](20261130-conductor80-compact-endpoints-v3-c-l0/report.pdf);
5796 complete-round rows validated for reuse,546 original partial rows preserved.
Closed censored record unchanged; the completed successor is reported separately. [pcc:unverified]

Diagnostic actual80 compact-endpoint failed trials (outside admitted performance results):
[Preparation format failure,2026-11-30](20261130-conductor80-compact-endpoints-a-l0/report.pdf)
and [seven-row assertion format failure](20261130-conductor80-compact-endpoints-v2-b-l0/report.pdf).
Both trials are retained whole and closed invalid; no paired endpoint panel completed.
AMD EPYC9V74/localLinux, L0 only. Versioned correction retains the original cohort/caps;
actual80 conductor/quotient certification remains separate. [pcc:unverified]

Diagnostic measured44-bit crossing endpoints (outside admitted performance results):
[32 targets/six rounds/three models,2026-11-30](20261130-conductor44-endpoints-l0/README.md).
Full quotient/three images/three normalized dual compositions pass independent GP.
Rho E/C128.355/123.385ms medians; coldBSGS220.757/222.546ms, bounded IC0/192 each.
6178 replay checks pass; all seven scalar native operation-count curves match.
L0 wall unadmitted; original80-bit criterion remains open. [pcc:unverified]

Diagnostic actual44-bit forward crossing (outside admitted performance results):
[Actual quotient/three images,2026-11-30](20261130-conductor44-forward-l0/README.md).
Prime End-ratio12201618579739 passes independent PARI counts/j/subgroup/scalar checks.
One2538.466second wrapper/native observation is L0 unadmitted, with native norm
ledger1inverse/9batchproducts/4reductions/16Newton/48leading cancellations.
AMD EPYC9V74/localcgroup; dual/endpoint work pending, original80-bit criterion open.
[Report](../research/prime_conductor_gap80_20261031/reports/run-20261130T0946Z/REPORT.md)
and [PDF](20261130-conductor44-forward-l0/report.pdf). [pcc:unverified]

Diagnostic measured42-bit crossing endpoints (outside admitted performance results):
[32 targets/six rounds/three models,2026-11-30](20261130-conductor42-endpoints-l0/README.md).
192 measured calls per model/method; E/C rho113.568/108.808ms,
coldBSGS207.093/205.422ms, bounded IC0/192 each at fixed budget.
All seven scalar native count curves match; independent PARI replay passes6174 checks.
AMD EPYC9V74/localCPU4; L0 wall unadmitted, no causal/admitted speed ratio.
[Report](../research/prime_conductor_gap80_20261031/reports/run-20261130T0911Z/REPORT.md)
and [PDF](20261130-conductor42-endpoints-l0/report.pdf). [pcc:unverified]

Diagnostic complete42-bit crossing (outside admitted performance results):
[Three normalized dual compositions,2026-11-30](20261130-conductor42-forward-l0/README.md).
Actual prime End-ratio3124112184107 and all3 inverse subgroup transfers pass
independent PARI. One dual process observation1717.951seconds is L0 unadmitted;
endpoint measurements and original80-bit minimum remain open.
[Study](../research/prime_conductor_gap80_20261031/reports/run-20261130T0804Z/REPORT.md)
and [PDF](20261130-conductor42-forward-l0/full-crossing-report.pdf). [pcc:unverified]

Diagnostic42-bit auxiliary probe (outside admitted performance results):
[Exact-order image/dual input,2026-11-30](20261130-conductor42-forward-l0/README.md).
Independent PARI twist/count/exact-prime-order checks pass; one849.214second
observation is L0 unadmitted. Actual dual/ECDLP panel pending.
[Study](../research/prime_conductor_gap80_20261031/reports/run-20261130T0730Z/REPORT.md)
and [PDF](20261130-conductor42-forward-l0/probe-report.pdf). [pcc:unverified]

Diagnostic42-bit forward conductor crossing (outside admitted performance results):
[Actual quotient/three images,2026-11-30](20261130-conductor42-forward-l0/README.md).
Prime End-ratio3124112184107, independent PARI endpoint/order/scalar checks pass;
one process observation1695.499seconds is L0 unadmitted. Dual/endpoint stages
pending; original80-bit minimum unchanged. [Study](../research/prime_conductor_gap80_20261031/reports/run-20261130T0654Z/REPORT.md)
and [PDF](20261130-conductor42-forward-l0/report.pdf). [pcc:unverified]

Censored original80-bit construction (outside admitted performance results):
[Qualified batch Rust attempt, 2026-11-30](20261130-conductor-batch-original80-cap/README.md).
Exact33-point input,60second/12GiB cap, exit124, no quotient/images. Partial
native progress only; no coverage fraction or speed comparison. Full80-bit
crossing remains open. [Study](../research/prime_conductor_gap80_20261031/reports/run-20261130T0617Z/REPORT.md)
and [PDF](20261130-conductor-batch-original80-cap/report.pdf). [pcc:unverified]

Diagnostic batched norm construction (outside the admitted performance table):
[Degree33555419, 2026-11-30](20261130-conductor-batch-norm-l0/README.md).
All33 images match the prior PARI reference; inverse calls34→1 with99 extra
modular products and34 reductions. Single fixed-order process observations
8.207/6.597seconds remain L0 unadmitted; no established speed ratio.
[Study](../research/prime_conductor_gap80_20261031/reports/run-20261130T0607Z/REPORT.md)
and [PDF](20261130-conductor-batch-norm-l0/report.pdf). [pcc:unverified]

Diagnostic four-arm row evaluation (outside the admitted IC table):
[Round72 paired tails and FLINT rows, 2026-11-30](20261130-p192-round72-tail-multipoint/README.md).
F211 cubic paired/FLINT CPU ratio 0.607389 versus explicit/direct;
paired-tail-only ratio 1.310574 (slower). Nine rounds, two replicas and two
fixed targets per repetition; all F211 A/A conditions pass. P192 timing is
rejected by baseline A/A. All 398 full-CM solver ledgers match per arm, with
transport costs separate. Local CPU0, partial visibility, no L2. External
complete-extractor comparison: not run; this compares four native component
variants, with no fastest-implementation claim.
[Report PDF](20261130-p192-round72-tail-multipoint/RESULTS.pdf). [pcc:unverified]

Diagnostic coordinate-extractor controls (outside the admitted IC table):
[Round72 and CM, 2026-11-30](20261130-p192-round72-extractor/README.md).
450 complete finite cases, 876 zero-denominator controls and 398 cases per CM arm
pass; nine synthetic P192 prefix recoveries. CM complete transport preserves
every solver ledger and adds work. Exact counters, no timing comparison.
Xeon8573C/CPU0, partial host visibility; [report](20261130-p192-round72-extractor/RESULTS.pdf).

Diagnostic native resultant matrix (outside the admitted IC table):
[P-192 degree-311, 2026-11-30](20261130-p192-degree311-resultant/README.md).
Legacy-six CPU median 3,503,528.194 ns/call; paired resultant/GMP 34.324512
and resultant/PARI 22.827680 (higher means slower), nine rounds with those
controls passing. All 432 batches complete; 30/48 A/A controls pass, all
18 failures retained. Xeon8573C/CPU0, partial host visibility, no L2.
[Study](../research/p192_fp5_velu_20261129/resultant/RESULTS.md) and
[report PDF](20261130-p192-degree311-resultant/RESULTS.pdf). [pcc:unverified]

Diagnostic matched external matrix (outside the admitted IC table):
[P-192 degree-311, 2026-11-30](20261130-p192-degree311-external-matrix/README.md).
Signed40 CPU medians: GMP rational108.751 us, PARI167.550 us,
Rust polynomial174.383 us; paired GMP/PARI0.651259 and Rust/PARI1.040784,
nine rounds. 594 batches complete; 55/66 A/A pass, eleven failures retained.
Xeon8573C/CPU0; local partial host visibility, no L2 or complete-walk claim.
[Study](../research/p192_fp5_velu_20261129/external/REPORT.md) and
[report PDF](20261130-p192-degree311-external-matrix/REPORT.pdf). [pcc:unverified]

Diagnostic local base-field evaluation (outside the admitted IC table):
[P-192 degree-311 kernel polynomial, 2026-11-29](20261129-p192-degree311-basefield-local/README.md).
Nine paired rounds: polynomial162.265 us CPU/call; trace/polynomial
CPU13.022x and wall12.999x. All A/A controls and28 signed full-point
fixtures pass; exact target-equation identity retained. Xeon8573C/KVM,
localCPU0, no L2. Same-map external comparison: not run; OpenSSL is an
addition reference. [pcc:unverified]

Diagnostic local component timing (outside the admitted IC table):
[P-192 degree-311 evaluator, 2026-11-29](20261129-p192-degree311-local-timing/README.md).
Median trace thread CPU 2.336 ms/call; nine paired rounds give original/trace
9.503x and paired/trace 5.047x. Same-host OpenSSL P-192 addition references:
0.502 us projective and 8.715 us including affine encoding. External comparison
for the **same degree-311 computation: not run**; OpenSSL is an addition-cost
reference. CPU A/A passed, trace wall A/A failed. Xeon Platinum 8573C KVM,
local CPU0; no L2 admission. [pcc:unverified]

Diagnostic component record awaiting admission:
[H6 forced-divisor fiber pilot, 2026-11-24](20261124-h6-fiber-pilot-01/README.md).
Nine fibers per arm: recorded F4+linear products 23,196,730 full-reference,
16,414,425 plain and 12,480,689 traced; no new admissible graph rows.
AMD EPYC 9V74, local reserved CPU0, count study only. This unsigned partial
counter record is excluded from the admitted table. [pcc:unverified]

[H6 exact unit-elimination diagnostic, 2026-11-24](20261124-h6-unit-fiber-01/README.md):
same nine fibers, six-variable plain/traced counts23,582,716/19,237,258,
respectively1.4367x/1.5414x their frozen seven-variable solver counts.
All outputs match, no new rows. AMD EPYC9V74, reservedCPU0, partial count
only; unsigned and excluded from the admitted table. [pcc:unverified]

[Anchored graph support-policy diagnostic, 2026-11-24](20261124-anchored-support-policy-01/README.md):
258 matching calls, expanded policy1 extra deferred edge versus0 old,
zero full relations; traced172,312,093 F4+linear products over129 fibers.
AMD EPYC9V74/localCPU0, partial count only, unsigned/unadmitted.
[pcc:unverified]

**Gate audit, 2026-10-24 (base `5cb5538` plus rule-v6/v7 validation):**
all rows remaining in this admitted table have a passing gate standing in the
complete local source tree. Twenty-one post-freeze rows lacking independent
evidence moved to the [unvalidated archive](ARCHIVE.md), with their exact text,
digests, source paths, and graphs retained. Two earlier archive overlaps are
resolved as well. Three other rows (`strong-rho-batchinv`,
`volcano-ecdlp-census`, and `isogeny-volcano-cost-v2`) already had valid
SHA-bound evidence on main; a partial checkout initially hid their manifests
and raw files from the gate. Of the 121 admitted rows on this exact tree,
5 are independently validated and 116 retain the permitted **unvalidated
(pre-gate)** status. A passing gate enforces admission history; it is not a
verdict that every historical measurement is verified. See the
[benchmark gate problem record](../problems/benchmark-validation-gate-postfreeze-rows.md)
for remaining independent validation work. `scripts/validation_gate.py check`
is the machine admission test.

Rows that are removed from this admitted-results table before validation remain
in the [unvalidated benchmark archive](ARCHIVE.md), with their exact former row
text, digest, reason, and source provenance. Archived rows are not measurements
admitted by this table and cannot satisfy the validation gate.
The [N53 root-batching evidence awaiting validation](N53_ROOT_BATCH_UNADMITTED_20261021.md) is retained separately from the admitted index.

The [retained N83 study rows](N83_UNADMITTED_20261021.md) remain outside the admitted table pending the validation gate.
The [retained wide-variable engine report](WIDE_VARS_UNADMITTED_20261021.md)
remains outside this table pending validation admission.
The [retained cross-layout screen](N83_CROSSLAYOUT_UNADMITTED_20261021.md)
is preserved separately pending validation admission.

The [27 November fair-baseline ablation of that study](20261127-norm-one-torus-m5-ablation/)
retains a report PDF plus SVG and 150 dpi PNG copies. Against a fair control
(i64 inversion and an Fx hash, 15.410 ms median), the #5229 lane takes
6.195 ms (2.487x [2.476–2.497]) and a new affine x-only query takes 3.358 ms
(4.589x [4.580–4.604]). The #5229 pair reproduces at 4.538x. The host was a
2-vCPU Xeon @ 2.30 GHz with one pinned core, not isolated. There is no matched
rho reference and no signature, so it remains outside the admitted table.
[pcc:unverified]

The [26 November Rust Prime31 norm-one-torus m=5 component study](20261126-norm-one-torus-m5/)
retains a report PDF plus SVG and 150 dpi PNG copies. Its publicly precommitted
producer run reports 48.356 ms versus 10.355 ms median setup-plus-query time
(4.669821x) and 57,052 versus 2 setup inversions. The clock was non-isolated,
there is no matched rho reference, and PCC claim `PCC-20261126-7a50b7` lacks
independent signatures; it remains outside the admitted table.
[pcc:unverified]

The [retained adjacent-K screen](N83_FINEGRID_UNADMITTED_20261021.md)

The [25 November Curve25519 projective-split qualification](20261125-curve25519-projective-split/)
retains the frozen `m=3` counted-F4 comparison: candidate/baseline ratios
`1.001116` at `t=3` and `1.000464` at `t=4`; both `t=5` arms timed out and
both `t=6` arms were memory-killed before one target. It is not qualified for
`m=4`, supplies no exponent or subexponential claim, and remains outside the
admitted table because no independent replay, validator report, matched-rho
reference, or `VALIDATION.json` exists. [Study](../research/curve25519_projective_split_20261118/),
[PDF](20261125-curve25519-projective-split/report.pdf). [pcc:unverified]

The [25 November Curve25519 symmetric-remainder quotient qualification](20261125-curve25519-symmetric-remainder/)
retains 72 counted native-Rust rows. At `d=19`, explicit quotient auxiliaries
lower maximum productive degree from 5 to 4 but raise F4 work: paired Q/D
geometric mean `1.2864624565`, descriptive 95% interval
`[1.2864612925, 1.2864635223]`, against the frozen upper target `<0.50`; peak
RSS reaches 2.4275 times direct. Scaling and `m=4` were not opened. It remains
outside the admitted table because no independent replay, validator report,
matched-rho reference, or `VALIDATION.json` exists.
[Study](../research/curve25519_symmetric_remainder_20261125/),
[PDF](20261125-curve25519-symmetric-remainder/report.pdf). [pcc:unverified]

The [25 November Curve25519 selective-quotient qualification](20261125-curve25519-selective-quotient/)
retains 72 counted native-Rust rows over six frozen cut policies at `d=19`.
The primary last-two-nonlinear-square policy lowers maximum productive degree
from 5 to 4 on 8/8 random targets, but its paired B/D geometric mean is
`1.3292420766`, descriptive 95% interval
`[1.3292409735, 1.3292431924]`, against the frozen upper target `<0.75`; peak
RSS reaches 2.2876 times D. Scaling and `m=4` were not opened. It remains
outside the admitted table because no independent replay, validator report,
matched-rho reference, or `VALIDATION.json` exists.
[Study](../research/curve25519_selective_quotient_20261125/),
[PDF](20261125-curve25519-selective-quotient/report.pdf). [pcc:unverified]

The [25 November Curve25519 quotient-layout qualification](20261125-curve25519-quotient-layout/)
retains 60 counted native-Rust rows over five frozen layouts at `d=19`, plus
12 fresh-seed reproduction rows from the predecessor binary. The primary
quotient-first F layout retains maximum productive degree 4 but its paired F/D
geometric mean is `1.2934390725`, descriptive 95% interval
`[1.2934369447, 1.2934413625]`, against the frozen upper target `<0.75`; peak
RSS reaches 2.3766 times D. This ordinary-grevlex variable permutation is not
a true block-order solver. Scaling and `m=4` were not opened. It remains
outside the admitted table because no independent replay, validator report,
matched-rho reference, or `VALIDATION.json` exists.
[Study](../research/curve25519_quotient_layout_20261125/),
[PDF](20261125-curve25519-quotient-layout/report.pdf). [pcc:unverified]

The [25 November Curve25519 pair-trace 2+1 split screen](20261125-curve25519-pair-trace/)
retains 24 counted native-Rust rows at the first frozen `d=7` gate, plus 16
baseline-reproduction rows. The primary P arm combines an exact unordered-pair
trace quotient with two quadratized S3 links. It lowers maximum productive
degree from 5 to 4, but its paired P/D geometric mean is `2371.7222843`, with
descriptive 95% interval `[2371.7202857, 2371.7238337]`, against the frozen
upper target below `1.00`; peak RSS reaches 14.4512 times D. The raw split R
is already 1,143.94 times D. The gated `d=9`, `d=19`, scaling, and `m=4`
stages were not opened. It remains outside the admitted table because no
independent replay, validator report, matched-rho reference, or
`VALIDATION.json` exists.
[Study](../research/curve25519_pair_trace_20261125/),
[PDF](20261125-curve25519-pair-trace/report.pdf). [pcc:unverified]

The [17 November native Rust identity component study](20261117-native-identity/) has checked pipeline full-paid paired medians1.306792/1.286039/1.254269 and work medians3.242510/3.067128/2.907275 at n3/4/6,25mainblocks each,AMD EPYC9V74 localL0. Ordinary95 controls reject n4/n6; prospective simultaneous screens pass. The unsigned synthetic polynomial-kernel result remains outside the admitted table; no15x claim. [Study](../research/relation_degree_trace_20261115/native-identity-20261117/RESULT.md),[PDF](20261117-native-identity/results-report.pdf). [pcc:unverified]

The [29 October synthetic generator-study planning record](20261029-generator-preflight/)
has documentary browsing copies (0.040s / 0.170s / 0.458s; n=1 per phase,
shared host, no admitted performance comparison). It remains outside the
admitted table because no matched rho reference or timing validation exists.

The [29 October strict-splitting self-test planning record](20261029-strict-elkies-preflight/)
has documentary PDF/graph copies (0.005s / 0.004s / 0.024s, n=1 per
phase, shared host). It remains outside the admitted table: these are
planning controls with no validated performance comparison or matched rho.


The [2026-10-26 full-D18 cadence-32 constructed control](20261026-n83-d18-cadence32-control/)
records 85.564 s import, 0.153 s formula construction, 0.352 s SAT search,
and 86.603 s worker wall on the shared Apple M4 Pro (L0), with group, row,
and retained-assignment replay. Its timing wrapper exited 1 on a denied
macOS `kern.clockrate` query, and the natural arm was held. The report PDF,
SVG and PNG are copied there from the [study directory](../research/koblitz_n83_factor_base_sweep_20261008/verification/d18-full-orbit-20261025/native-cadence-replay-20261026/attempt-5/REPORT.md).
It has no matched rho or cold total-runtime row and remains outside the
admitted table under the validation gate.

The [2026-10-30 RTX PRO 6000 explicit-relation diagnostics](20261030-explicit-relations-gpu/)
retain normalization and query reports, SVG/PNG copies and their source hashes.
Each earlier panel contains 120 executions (12 warmups and 108 measured),
with a separate strict coverage audit. They are L0 observations; the full
recovery ladder and its failures are linked from the same entry. These
records remain outside the admitted table: matched rho and independent
scientific validation have not been supplied. No fastest-tool or certified
speedup claim follows from these diagnostic copies.

The [retained characteristic-two k=4 observations](UNADMITTED_PR2596_20261030.md)
include unreplayed and interrupted sessions and remain outside the admitted
results table pending the required independent validation. Original reports,
figures and exact proposed row are preserved there.

| date | entry | measured | headline (as reported) | host | study |
|:--|:--|:--|:--|:--|:--|
| 2026-11-19 | [`20261119-genus-ladder-scaling`](20261119-genus-ladder-scaling/) ([README](20261119-genus-ladder-scaling/README.md); [validation](20261119-genus-ladder-scaling/VALIDATION.json)) | Hyperelliptic IC (`genus_ladder`) on prime-order Jacobians, 3 curves × 6 targets × 2 seeds per cell, frozen protocol (lead C): genus 4 at a third prime p = 54293 (#J ≈ 2^63; D1 replaced 60013, which the 63-bit #J guard rejects), arms x (cc 2.0) and x\* (cc 1.4), both double large prime; genus 5 at p = 2357 and 4099 (#J ≈ 2^56, 2^60, matched to genus-4 p = 16411 and 32771), arm x5 (double large prime, cc 2.0) and arm x5\* (cc 2.8, which is **full-factor-base IC with no large primes**, ERRATA E1); reference the ideal negation-rho bound sqrt(πr/4); group operations plus w GAE per counted native F_p / mod-r operation (§5a) | IC / ideal negation rho at w = 1 [pcc:unverified]: genus 4 p = 54293 x\* **0.524 [0.523, 0.526]**, x 0.645; genus 5 double-large-prime arm x5 **0.437 [0.427, 0.445]** (p = 2357) and **0.224 [0.222, 0.227]** (p = 4099); full-factor-base x5\* 0.419 and 0.201; below the bound at w = 0, 0.1 and 1 in every cell. Genus 5 against genus 4 at matched N (double-large-prime arms): x5 / x\* = 0.499 [0.487, 0.508] at N ≈ 2^56 and 0.351 [0.347, 0.354] at N ≈ 2^60. x\* three-point exponent 1.568, but the fit is curved (E2); genus-5 slopes are two-point fits (E3); hash and table bookkeeping uncounted (≤ 0.3%, E4). Confirms known asymptotics on this implementation; hyperelliptic, not an elliptic-curve result | 4-core shared VM, local, single-threaded, counts deterministic | [`research/genus_ladder_scaling_20261119`](../research/genus_ladder_scaling_20261119/) (lane PR #5031) |
| 2026-11-24 | [`20261124-quartic-diem-la`](20261124-quartic-diem-la/) ([README](20261124-quartic-diem-la/README.md); [validation](20261124-quartic-diem-la/VALIDATION.json)) | Diem 2LP IC on prime-order plane quartics (genus 3, non-hyperelliptic), p = 4099–131101, 5 curves × 2 seeds per prime, 80 paired runs, frozen protocol: arm `2lp-sfb-sge` (trim + SGE + coordinate Wiedemann on a square subsystem, counted fallback) against baseline `2lp-sfb` (scalar Wiedemann on AᵀDA) on identical instances; reference the ideal negation-rho bound sqrt(πr/4); group operations plus w GAE per counted native operation (§5a) | Component speed-up, frozen rule IMPROVEMENT [pcc:unverified]: pooled paired GAE ratio sge/sfb **0.371 [0.340, 0.406]** at w = 1, 0.372 at w = 0.1, 1.0028 [1.0010, 1.0048] at w = 0 (inside the preregistered 1.01 tolerance; order reverses at w = 0, so not a §5a ranking, ERRATA E2). IC / ideal negation rho at p = 131101, w = 1: 7.75 → **2.78 [2.02, 3.80]**; UNRESOLVED at every prime. Validated with errata E1–E6 | 4-core shared VM, local, ≤ 2 threads, counts deterministic | [`research/quartic_diem_la_20261123`](../research/quartic_diem_la_20261123/) (lane PR #5081) |
| 2026-11-26 | [`20261126-quartic-diem-nofb`](20261126-quartic-diem-nofb/) ([README](20261126-quartic-diem-nofb/README.md); [validation](20261126-quartic-diem-nofb/VALIDATION.json)) | Diem 2LP IC on prime-order plane quartics (genus 3, non-hyperelliptic), p = 4099–131101, 5 curves × 4 solver seeds per prime, 160 paired runs, frozen protocol with seed manifest: arm `2lp-sfb-sge-nofb` (skips the full-core Wiedemann fallback after a failed square solve) against `2lp-sfb-sge` on identical instances and draws; held-out seeds 3–4 primary; reference the ideal negation-rho bound sqrt(πr/4); group operations plus w GAE per counted native operation (§5a) | Component speed-up, frozen rule IMPROVEMENT with the order holding across the band [pcc:unverified]: held-out pooled paired GAE ratio nofb/sge **0.832 [0.758, 0.907]** at w = 1, 0.997 [0.9959, 0.9984] at w = 0; nofb no costlier on every counter (all 80 pairs); 0 rescues of 16 fallbacks. IC / ideal negation rho at p = 131101, w = 1: 2.63 → **1.98 [1.84, 2.16]**; UNRESOLVED at every prime. Validated with errata E1–E5 | 4-core shared VM, local, ≤ 2 threads, counts deterministic | [`research/quartic_diem_nofb_20261126`](../research/quartic_diem_nofb_20261126/) (lane PR #5216) |
| 2026-11-28 | [`20261128-quartic-diem-p0lines`](20261128-quartic-diem-p0lines/) ([README](20261128-quartic-diem-p0lines/README.md); [validation](20261128-quartic-diem-p0lines/VALIDATION.json)) | Diem 2LP IC on prime-order plane quartics (genus 3, non-hyperelliptic), p = 4099–131101, 5 curves × 6 solver seeds per prime, 360 paired runs, frozen protocol with seed manifest: arm `2lp-sfb-sge-p0` (adds the lines through P0 and each factor-base point so the base-point shift leaves the kernel) and `-p0i3` against `2lp-sfb-sge-nofb`; held-out seeds 5–6 primary; reference the ideal negation-rho bound sqrt(πr/4); group operations plus w GAE per counted native operation (§5a) | Frozen rule **INCONCLUSIVE** [pcc:unverified]: held-out pooled paired GAE ratio p0/nofb **0.990 [0.934, 1.045]** at w = 1, 1.018 [0.861, 1.181] at w = 0; all seeds (secondary) 0.951 [0.921, 0.981]; second attempts 25/120 → 12/120. IC / ideal negation rho at p = 131101, w = 1: p0 **1.91 [1.82, 1.99]** vs nofb 2.02; UNRESOLVED at every prime. Not an improvement. Validated with errata E1–E3 | 4-core shared VM, local, ≤ 2 threads, counts deterministic | [`research/quartic_diem_p0lines_20261128`](../research/quartic_diem_p0lines_20261128/) (PRs #5321, #5331) |
| 2026-11-18 | [`20261118-genus4-prime-order`](20261118-genus4-prime-order/) ([PDF](20261118-genus4-prime-order/REPORT.pdf); [validation](20261118-genus4-prime-order/VALIDATION.json)) | Genus-4 hyperelliptic IC (`genus_ladder`, double large prime + prefilter + coordinate Wiedemann + unit-T walk + Ferrari + SGE) on prime-order Jacobians, 5 curves × 6 targets × 2 seeds at p = 16411 and p = 32771 (#J ≈ 2^56, 2^60), frozen protocol; factor-base constant tuned on held-out cofactor-2 curves (x\*, cc 1.4) against the lab setting (x, cc 2.0); reference the ideal negation-rho bound sqrt(πr/4); group operations plus w GAE per emitted native operation (§5a) | x\* / ideal negation rho **0.876 [0.872, 0.880]** (p = 16411) and **0.640 [0.638, 0.641]** (p = 32771) at w = 1, below at w = 0, 0.1 and 1 at both primes (order holds to 1.14 / 1.56 GAE per native op); x (cc 2.0) 0.999 and 0.769; slope of the ratio in ln p −0.45 (x\*); x\*/x 0.877 / 0.832. Confirms known asymptotics (double large prime genus 4 below rho) on this implementation; hyperelliptic, not an elliptic-curve result | 4 vCPU shared VM, local, counts deterministic | [`research/genus4_prime_order_20261118`](../research/genus4_prime_order_20261118/) (PR #4693) |
| 2026-11-18 | [`20261118-genus4-followup`](20261118-genus4-followup/) ([PDF](20261118-genus4-followup/REPORT.pdf); [validation](20261118-genus4-followup/VALIDATION.json)) | Genus-4 hyperelliptic IC (`genus_ladder`, p = 16411, 54 targets on 3 curves × 2 seeds, frozen protocol): arm x (double large prime + prefilter + coordinate Wiedemann + unit-T walk + Ferrari quartic test + SGE) and arm w (without Ferrari and SGE) against window-free plain rho in the same binary, and the ideal negation-rho bound sqrt(πr/4); group operations plus w GAE per native F_p operation (§5a); factor-base size retuned on p = 8209 (frozen rule) | arm x / plain rho at w = 1 (Q3) **0.874 [0.767, 0.9996]**, fragile (upper end below 1 for 18 of 50 bootstrap seeds); against the ideal negation bound 0.126× at w = 0.1, **1.240× [1.185, 1.301] at w = 1**, so the §5a order does not hold across the band; per curve 0.998× plain-rho expectation on the two h = 2 curves, 0.707× on the prime-order one; cc* = 2.0 (no factor-base change) | 4 vCPU shared VM, local, counts deterministic | [`research/genus4_followup_20261118`](../research/genus4_followup_20261118/) (PR #4693) |
| 2026-10-29 | [`20261029-jv-cover-hilbert-stop`](20261029-jv-cover-hilbert-stop/) ([PDF](20261029-jv-cover-hilbert-stop/REPORT.pdf); [validation](20261029-jv-cover-hilbert-stop/VALIDATION.json)) | Hilbert early stop in the Joux–Vitse cover index calculus (`jv_cover --exp dlp`, six-quadric cover over `F_p`, `--stop hilbert:16` with an incremental staircase) against unmodified full F4 and an A/A copy; p = 53, 101, 251, 503 (25 cells, 8/8/6/3 seeds), same relations and relation digest, every logarithm verified; weak class, lower-bound framing (counted `F_p` multiplications only) | paired S_A/S_B 1.848 [1.825, 1.878] (p=53), 1.875 [1.870, 1.879] (101), 1.868 [1.866, 1.870] (251), 1.849 [1.848, 1.850] (503), all 25 cells pass; emitted native-ops ratio 0.988/0.985/0.984/0.983; the as-found `hilbert:1` + scan form is a relabelling (S 2.53–2.64× lower, native ops 8.3–8.5× higher); log–log slope of S/rho −2.27; counted unit only, IC is a lower bound (F4 driver's pair selection, assembly and lookups unpriced); validation is a same-host replay plus a negation-map rho reference measured after the run | Intel Xeon 2.10 GHz, 4 vCPU shared VM, load 3–6, one thread (`RAYON_NUM_THREADS=1`); deterministic counts | [`research/ic_cover_weakclass_20261023`](../research/ic_cover_weakclass_20261023/) ([report](../research/ic_cover_weakclass_20261023/REPORT.md)) |
| 2026-10-29 | [`20261029-ic-aimed-gather`](20261029-ic-aimed-gather/) | IC relation collection (`ic price`, rule v3 `k0n53/T01`, `icv1-f2m53-tm56619371-dac20a85`): the aimed subset's coordinates gathered once per unit instead of on every trial (#2448); 42 same-session rounds of main, main and candidate in all six orders, paired native ratios against a 42-round A/A; independent replay and validator report ([`VALIDATION.json`](20261029-ic-aimed-gather/VALIDATION.json)) | collect phase **1.093× [1.068, 1.136]** (main / candidate, 38/42 rounds above 1; 230.3 → 212.5 ms) against an A/A of [0.977, 1.026]: **established**; whole set-up 1.042× [1.020, 1.082] against [0.946, 1.015]: marginal (+0.005, only after the bootstrap correction), not claimed; intervals corrected: the as-run bootstrap drew only odd-numbered rounds, and a first correction drew every resample half odd and half even ([CORRECTION.md](../research/ic_aimed_gather_20261023/aa2_20261029/CORRECTION.md)); counted operations and the recovered logarithm identical; Callgrind 1.023× fewer instructions at n53 (first session); the board's rule v7 row (IC 8.146 vs rho 1.159 S, 7.03×) predates the change and is not re-priced | Intel Xeon @ 2.10 GHz, 4 vCPU cloud VM, AVX-512, `isolated_bench --cpus 3 --max-other-cpu 0.3`, 0 of 126 runs contended (71 launches refused and retried); local, not Iso Lab (build-vs-build A/A) | [`research/ic_aimed_gather_20261023/aa2_20261029/`](../research/ic_aimed_gather_20261023/aa2_20261029/), [report](../research/ic_aimed_gather_20261023/aa2_20261029/report/report.pdf) |
| 2026-10-29 | [`20261029-prime-fb-size-20bit`](20261029-prime-fb-size-20bit/) ([PDF](20261029-prime-fb-size-20bit/REPORT.pdf); [validation](20261029-prime-fb-size-20bit/VALIDATION.json)) | Prime-field index calculus (`ic.pipeline`, oracle `mitm:negation_folded=1`): low-x factor-base size and exact oracle selected on train curves, decided per size on fresh holdout curves (backlog XP-20261016, frozen protocol; 48 targets × 2 rounds; incumbent `ic-pair`, A/A arms and a same-session negation-map rho on the same targets); deterministic counted cost S = GAE/√r with native work priced at w = 0, 0.1, 1 | 20 bits: N 32 → 45 gives paired S ratio 0.818 [0.773, 0.866] / 0.798 [0.752, 0.847] / 0.726 [0.677, 0.778] at w = 0 / 0.1 / 1 (96 pairs, all verified; A/A 1.000); distance to rho 9.47 → 7.75 (w = 0), 12.88 → 9.35 (w = 1). 24 and 28 bits: a smaller N falls at w = 0 and rises at w = 1, read as relabelling; 32 bits: selection = incumbent. Counted unit only, one holdout curve per size; validation is a same-host replay, and the second-host replay PROTOCOL §13 needs before a leaderboard promotion is outstanding | 4 vCPU Xeon 2.10 GHz cloud container, one core pinned (L0); deterministic counts | [`research/prime_base_oracle_tuning_20261029`](../research/prime_base_oracle_tuning_20261029/) ([report](../research/prime_base_oracle_tuning_20261029/README.pdf)) |
| 2026-10-28 | [`20261028-d4-char2-frob-roots`](20261028-d4-char2-frob-roots/) ([PDF](20261028-d4-char2-frob-roots/REPORT.pdf); [validation](20261028-d4-char2-frob-roots/VALIDATION.json)) | Char-2 D₄ index calculus (`ic.binary_d4`) with Frobenius-semilinear root finding (`BinOptions.frob_roots`, default off) against the unmodified oracle and an A/A copy, on ordinary binary curves over F(2^48) (m = 12, 3 targets) and F(2^56) (m = 14, 1 target), with a same-session negation-map rho on the same targets; deterministic counted cost S = GAE/√r | paired S ratio lever/base 0.8543 (m = 12, all three targets) and 0.8154 (m = 14, one target, just below its pre-registered [0.82, 0.95]); A/A 1.0000. Counted F_q multiplications only: the eigen step's XOR and table-lookup work is emitted by neither IC arm, so IC S is a lower bound and whether the gain survives pricing it is unverified. Counted unit only: oracle wall time about 3% in one in-process comparison, so no wall-clock claim. IC/rho at m = 14: 4.27 → 3.48 (w = 0), 2.13 → 1.74 (w = 1); rho cheaper at every weight on every target. Validated with caveats (same-host same-binary replay) | Intel Xeon @ 2.10 GHz, 4 vCPU KVM cloud VM, L0 shared | [`research/ic_d4_char2_lever_20261023`](../research/ic_d4_char2_lever_20261023/REPORT.md) |
| 2026-10-27 | [`20261027-postgb-linear-stage`](20261027-postgb-linear-stage/) ([PDF](20261027-postgb-linear-stage/REPORT.pdf); [validation](20261027-postgb-linear-stage/VALIDATION.json)) | Linear stage after F4, end to end (monic grevlex basis → every checked F_p point), on 253 Gröbner bases in five families: jv-nagao, gaudry-s4, gaudry-d4, gaudry-s5 (δ = 4096) and a dense control (δ 32–1024). New `zero_dim_la::fast_stage` (transposed Krylov, Berlekamp–Massey, gcd(f, x^p − x) roots, rational univariate read-out, AVX-512/AVX2) against the incumbent sparse FGLM and the dense stage. 7 interleaved rounds, single thread; counts re-measured with the fixed counter (amendment 3); `jv_cover` DLP with each stage beside a same-process negation-map rho | sparse ÷ fast wall time 7.60 [7.43, 7.78] (jv-nagao), 7.13 (gaudry-s4), 17.8 (gaudry-d4), 45.5 (gaudry-s5), 20.0 (dense); all arms agree on all 253 systems; fast gave up on 1. Portable (no SIMD) 6.3–11.1×. Counted sparse ÷ fast 0.77–2.14 (P4's ±25% clause failed). In `jv_cover` the linear stage's wall time falls 4.8–7.2× and counted S 0.6–1.8%; S over the negation-map rho 257–1310 (pooled 497 at w = 0, 64 at w = 1): rho cheaper at every weight. Validated (independent Rust replay, 18/18 logs checked dd·G = Q) | Intel Xeon @ 2.80 GHz, 4 vCPU cloud VM (host B; host A reported separately), quiet-CPU wait, single thread | [`research/postgb_linear_stage_20261026`](../research/postgb_linear_stage_20261026/README.md) |
| 2026-10-24 | [`20261024-ic-m2-linear-ladder`](20261024-ic-m2-linear-ladder/) ([report PDF](20261024-ic-m2-linear-ladder/REPORT.pdf)) | Algebraic index calculus (relations from the Weil descent of Semaev's S3, linear in (x1+x2, x1x2) over the factor base x ∈ span{1..z^(d−1)}) on Koblitz curves n = 13, 17, 19, 19, 23, 23, 41 (cofactor ≤ 4), 52 one-target cold DLPs beside same-process strong rho | slope of log2(decomposition trials) per bit of n 0.647 [0.639, 0.655] (wall 0.717) against 1.079 for the F4 algebraic arm's solver XORs (like-for-like XOR slope 0.780–0.848); n = 41 solved in 424–515 s per target, the largest algebraic solve here (F4 timed out at n = 31); distance to rho (wall) 4× at n = 13, 169–197× at n = 23, 36,440× at n = 41; §5a: rho cheaper at 0, 0.1 and 1 GAE on every rung; every scalar verified (52/52 both arms), fresh-process replay verified, independent validator pass | 4-vCPU cloud container (Intel Xeon @ 2.8 GHz), L0 shared, one thread | [`research/ic_m2_linear_ladder_20261024`](../research/ic_m2_linear_ladder_20261024/REPORT.md) |
| 2026-10-21 | [`20261021-four-followups`](20261021-four-followups/) | five frozen factor-base/jump arms on 21 genus-2 transfer models × 60 targets each (6,300 candidate and 6,300 rho solves source-verified, 35/35 byte replays); point-driven sparse-pencil pilot on nine models × 60 targets (540 candidate/rho pairs source-verified and non-wall replayed), plus one separately replayed 28-bit target (541 distinct pairs total); published projective-law branch checks, 21 exact Kummer ambiguity witnesses and 21 rational two-torsion factorizations | at `M+0.5S+10I`, 0.1 GAE/native operation: full-base 8/16/32-jump arms cost 2.447173/2.448830/2.453278× rho; half/quarter-base arms cost 3.017732/3.919193× rho. Eight jumps cost 0.999323× the 16-jump external arm pooled, cheaper in 15/36 cells. The nine pencil models cost 12.931178, 28.666756, 31.080921, 246.117110, 267.374941, 332.187349, 4331.361006, 3856.238613 and 4250.094923× rho in ascending p. Law branch samples matched Cantor in 13,608 1+1, 12,096 1+2 and 6,551 2+2 cases; full law cohort, full pencil cohort and differential Kummer walk remain open. The independently replayed one-target 28-bit pencil probe is 96,957.132823× rho and not a curve-cohort estimate. | Intel Xeon 6975P-C, 32 visible CPUs; L0 concurrent host; operation-count prices, no qualified wall-speed claim | [study](../research/four_followups_20261021/REPORT.md), [PDF](20261021-four-followups/report.pdf), [factor-base graph](20261021-four-followups/factor-base-grid.svg), [pencil graph](20261021-four-followups/pencil-pilot-cost.svg), [pencil PDF](20261021-four-followups/pencil-pilot.pdf), [law PDF](20261021-four-followups/law-gate.pdf), [Kummer model PDF](20261021-four-followups/kummer-model.pdf), [validation](20261021-four-followups/VALIDATION.json) |
| 2026-10-20 | [`20261020-ic-planner-validation`](20261020-ic-planner-validation/) | the `ic plan` / `ic bench --auto` planner (`ic-planner/1`) on prime curves outside its evidence: ecbench `ic.pipeline` plan (`prime-abscissa` at `#E^{1/3}/2`, `mitm-prime-blocked:m=2`, `incremental-gauss`, `walk`) against one-change alternatives (half and double base, `rootfind-subtract`, full-rank stop, random targets) and an A/A, on registered `icv1-fp24-tm5099-a6f137c6`, `icv1-fp26-tm1775-7e8fb6df`, `icv1-fp28-t28201-65099091` (primary) and three unregistered `prime_search` curves (supplementary); 1,152 measured runs + 384 warmups, all verified, audits OK (72 exact replays) | at w = 0 the plan beats every alternative on all six curves (half base 1.36–1.56×, double 1.49–1.60×, rootfind 150–637×, full rank 3.30–4.81×, random targets 41.5–58.7×); at w = 1 the doubled base is 2–9% cheaper (size rule not separated across the §5a band); predicted gap to rho within 18% of measured (12.6–25.8×); engineering (tooling validation) | 4 vCPU Xeon 2.80 GHz VM, `ecbench run --cpus auto`; counts only | [`research/ic_planner_validation_20261020`](../research/ic_planner_validation_20261020/README.md) ([PDF](20261020-ic-planner-validation/REPORT.pdf)) |
| 2026-10-20 | [`20261020-jv-sieve-strong-rho`](20261020-jv-sieve-strong-rho/) | Retained weak-class IC/rho measurements, 444 rows; original summary replayed exactly | **Comparison withheld:** control acceptance unspecified, original hash charges incomplete, interrupted-attempt costs unavailable. Original PDF/figures preserved; [review qualification](../research/jv_sieve_strong_rho_20261019/review-20261020/README.md) | Original shared cloud host; review is replay only | [`research/jv_sieve_strong_rho_20261019`](../research/jv_sieve_strong_rho_20261019/) |
| 2026-10-19 | [`20261019-s5-plain-c4-options`](20261019-s5-plain-c4-options/) | Plain `S₅` decomposition solve over `F_{269⁴}` (§11.17 curve and residuals, 13 paired residuals, rotated arm order): committed Macaulay solver vs #1792's sparsest pivots, chain eigen step and shape replay; counted `F_p` multiplications, every solve equal to the meet-in-the-middle oracle | `C₄` 1.209·10¹² → 1.675·10¹¹ with sparsest + chains (7.22×, paired 7.12–7.39) → **8.69·10¹⁰** with replay as well (**13.90×** ratio of means, 12 replayed residuals, 1 fallback charged); sparsest alone 3.93× (n = 4); `cost.rs` `C₄` updated, no registry verdict changed (no `k = 4` rows); distance to the matched negation rho on the same curve: one decomposition ≈ 1.1·10⁵× a whole one-target rho solve (7.7·10⁵ `F_p` mult.), order held across the §5a band; validated (replay 91/91 identical, validator 17/17) | Apple M4 Pro, 14 cores, macOS, `RAYON_NUM_THREADS=4`, no isolation (load about 26; counts are contention-independent, wall descriptive) | [`research/s5_plain_c4_options_20261019/`](../research/s5_plain_c4_options_20261019/README.md) ([run report](../research/s5_plain_c4_options_20261019/reports/run-20261019T1851Z/run_report.pdf)) |
| 2026-10-19 | [`20261019-ic-linalg-pipeline-sparse-cado`](20261019-ic-linalg-pipeline-sparse-cado/) | ecbench `ic.pipeline` relation matrix, `linalg=sparse-cado` (CADO-style filter + block Wiedemann) vs `incremental-gauss-full-rank`, same factor base (`prime-abscissa:size=N`, N = 1,024 to 16,384), oracle (`mitm:negation_folded=1`) and relation stream, on registered `icv1-fp32-t7319-90da43e9` against `rho.negation`; 424 measured runs + 92 warmups (all 516 records verified), audits OK (30 exact replays) | S identical (ops ratio 1.0000 [1, 1] at every N; not ranked across the §5a band); sparse-cado counts 1.50–1.53× the dense `row_ops` but spends 0.72× (N = 1,024) to 0.25× (8,192) and 0.28× (16,384) of its linear-algebra wall time (descriptive, L1); oracle |F|² set-up is 84–89% of a run at N ≥ 8,192; gap to rho 149× at best (N = 2,048); engineering, not an advance | 4 vCPU Xeon 2.80 GHz VM, `ecbench run --cpus auto`, IC runs L1 (hypervisor steal), rho L2 | [`research/ic_linalg_pipeline_20261019`](../research/ic_linalg_pipeline_20261019/README.md) ([PDF](20261019-ic-linalg-pipeline-sparse-cado/REPORT.pdf)) |
| 2026-10-18 | [`20261018-blindspots-fp2-gaudry-k2`](20261018-blindspots-fp2-gaudry-k2/) | Gaudry k = 2 index calculus on E(F_{p^2}), four index-calculus arms against matched rho, 24 to 40 bits, native work priced at 0, 0.1, 1 GAE; validated ([`VALIDATION.json`](20261018-blindspots-fp2-gaudry-k2/VALIDATION.json): sampled exact replay 282/945 rows, independent recompute, matched rho-neg in the same binary) | REGRESSES (constant). No arm below matched rho at any size or price; best arms ic-b and ic-c2 50x and 52x rho at 40 bits (w=0), 22x and 14x (w=1), ratio of mean cost over curves; ic-b and ic-c2 not ranked against each other across the §5a band; exponent not separated from rho's. GLS rows against rho-neg are not against the strongest rho. No improvement claimed | Shared 4-vCPU container, isolation L0, toy scale | [study](../research/blindspots_20261018/01-fp2-gaudry-k2/) ([PDF](20261018-blindspots-fp2-gaudry-k2/REPORT.pdf)) |
| 2026-10-18 | [`20261018-blindspots-prime-m4-cells`](20261018-blindspots-prime-m4-cells/) | First prime-field arity m = 4 cost cells, 16 to 28 bit primes: full IC (arm a) and own F4 (arm b) against matched rho; validated ([`VALIDATION.json`](20261018-blindspots-prime-m4-cells/VALIDATION.json): sampled exact replay, independent recompute, negation-map rho added in the same binary with arm (a) rows reproduced exactly) | REGRESSES (primitive): arm (a) full IC 8.2x to 29.5x the negation-map rho at w=0.1 (16 to 28 bits; 6.5x to 35.6x across w = 0, 0.1, 1), dearer than both negation-map and plain rho at every cell and price, 16 of 16 solves per cell; arm (b) cost grows as |F|^11.03 (not a rho comparison); arm (d) BLOCKED. No improvement claimed | Shared 4-vCPU container, isolation L0, toy scale | [study](../research/blindspots_20261018/14-prime-m4-cells/) ([PDF](20261018-blindspots-prime-m4-cells/REPORT.pdf)) |
| 2026-10-18 | [`20261018-blindspots-genus3-la-exponent`](20261018-blindspots-genus3-la-exponent/) | Genus-3 linear-algebra exponent, five arms, counted operations at b = 16 to 20, 4 curves; whole IC against a matched negation-map rho in the same binary at b = 20; validated ([`VALIDATION.json`](20261018-blindspots-genus3-la-exponent/VALIDATION.json): replay of the recorded cells and 7 rho walks, independent recompute) | Phase: arm d LA cost ratio 0.9862 [0.9836, 0.9876] of arm a at b=20, the size of the A/A spread; LA exponent 1.3787 against 1.3846 (exponent rule MATCHES). Whole IC against matched rho: UNRESOLVED across the §5a band, every arm below rho at w=0 (0.38x) and above it at w=0.1 (1.6x to 2.6x) and w=1 (3.7x to 6.5x), with mod-ell products priced as native work per the frozen protocol; the earlier "IC below rho at every price" used c_ell pricing and does not survive §5a. No improvement over rho claimed | Shared 4-vCPU container, isolation L0, toy scale | [study](../research/blindspots_20261018/15-genus3-la-exponent/) ([PDF](20261018-blindspots-genus3-la-exponent/REPORT.pdf)) |
| 2026-10-18 | [`20261018-hec-rho-negation`](20261018-hec-rho-negation/) | DP Pollard rho on hyperelliptic Jacobians (genus 2/3/4, 18 instances, N 1321 to 16790591, 40 seeds each), walk on divisors vs on ±-classes with look-ahead; counted group operations | folded/plain walk ops 0.67 to 0.89 at N ≤ 6·10^4; median 0.968 at N ≥ 10^5 (registered R1, ≤ 0.80, falsified); plain S_walk 1.82 and 2.10 vs ideal 1.2533 at the two largest rows; every run verified | 4 vCPU Xeon 2.80 GHz, isolated_bench reserved CPU 3, uncontended (counts are contention-independent) | [`research/notes/index-calculus/round9/`](../research/notes/index-calculus/round9/) |
| 2026-10-18 | [`20261018-hec-rho-hash-mixing`](20261018-hec-rho-hash-mixing/) | DP Pollard rho on hyperelliptic Jacobians, same 18 instances and 40 seeds as round nine; four arms: plain and ±-folded walks, each with the old divisor hash and with it passed through SplitMix64's finaliser; counted group operations | mixed plain S_walk median 1.406 at N ≥ 10^5, two largest rows 2.240 and 1.696 (registered H1, ≤ 1.55, falsified); mixed fold/plain median 0.960 (H2, ≤ 0.80, falsified); small-N control difference 0.023 (H3 holds); every run verified | 4 vCPU Xeon 2.80 GHz, isolated_bench reserved CPU 3, uncontended (counts are contention-independent) | [`research/notes/index-calculus/round10/`](../research/notes/index-calculus/round10/) |
| 2026-10-19 | [`20261019-hec-rho-branch-width`](20261019-hec-rho-branch-width/) | DP Pollard rho on hyperelliptic Jacobians and on Z/N (same walk), same 18 instances and 40 seeds as rounds nine to eleven; 8-bit vs full-width branch coefficients; counted group operations | full-width Jacobian S_walk median 1.390 at N ≥ 10^5 (registered W2 holds), largest row 2.100 → 1.481 (8-bit/full 1.418); integer model 1.303 (W1 holds); small-N control moves 0.025 (W3 holds); every run verified. Accounting correction against IC: the 8-bit reference was slow at large N | 4 vCPU Xeon 2.80 GHz, isolated_bench reserved CPU 3, uncontended (counts are contention-independent) | [`research/notes/index-calculus/round12/`](../research/notes/index-calculus/round12/) |
| 2026-10-18 | [`20261018-k-conversion`](20261018-k-conversion/) | K = Ir per Macaulay column touch (dense degree-3 MutantXL closure, m = 4 cells N = 36 to 44 and m = 3 N = 34) over Ir per signed-Frobenius strong-rho walk step (n = 83 and n = 61), Callgrind, one binary | K (rho steps per column) pooled m = 4 median 4.48 [3.96, 16.77]; 83 at 17,902 columns (degree 4, N = 26); derived conversion only: +7.62 and +10.32 bit rows become +9.78 and +12.48 at median K (accounting, not an improvement); n = 131 rho step not measurable | 4 vCPU Xeon 2.10 GHz shared VM, no PMU, no isolation tier (Ir is contention-independent) | [`research/k_conversion_20261018/`](../research/k_conversion_20261018/) |
| 2026-10-17 | [`20261017-perf-history-factor-bases`](20261017-perf-history-factor-bases/) | callgrind solve `Ir` of 11 frozen `ic_factor_base` children (rho references and index calculus with 9 factor bases over Koblitz a = 1 n = 17, a 20-bit generic prime curve and a j = 0 prime curve) at `ca00c151`, rendered with the 75-snapshot perf history | Index calculus at 28.1–34.6 M `Ir` against rho at 0.22–0.84 M on the same curves (38–159× above rho); on j = 0 the order-6 GLV base has 3× the signed points of the negation base at 32 columns and costs 4 % more `Ir`; tooling entry, no speedup claimed | Managed Linux x86_64 container, callgrind, not the CI runner | [`docs/perf/PERFORMANCE_INDEX.md`](../docs/perf/PERFORMANCE_INDEX.md) ([PDF](20261017-perf-history-factor-bases/report.pdf)) |
| 2026-10-17 | [`20261017-photo-volcano-restart`](20261017-photo-volcano-restart/) | Fresh 46-curve, five-level photographed 2-volcano: 100 paired ECDLP cases per curve; rho and BSGS stage counters/time; actual IC GB diagnostics | Snapshot 14:50 UTC: rho 4600/4600 verified, BSGS 3297/4600; rho curve-mean count range 107895789.39–134494184.67 group operations (descriptive max/min 1.246519); IC 4600 target GB probes each 217410 field multiplications, elapsed 11.519667–266.013969 ms; zero full IC recoveries; no speedup/hardness claim | Intel Xeon Platinum 8573C, four-CPU cgroup, 16 GiB, CPU-only L0 concurrent | [study](../research/photo_volcano_restart_20261017/) ([run PDF](20261017-photo-volcano-restart/RUN_REPORT.pdf), [results PDF](20261017-photo-volcano-restart/RESULTS_REPORT.pdf)) |
| 2026-10-18 | [`20261018-weil-descent-round4-genus2-ic`](20261018-weil-descent-round4-genus2-ic/) | ECDLP on E/F_{p²} through genus-2 Jacobians over F_p (Addendum H): H1 cofactor law (Scholten family, h = 4…128, log2 #E 32–40, 2,800 runs); H2 general E~E^σ gluing incl. prime-order E (h = 1), log2 #E 28–40, 640 runs, reduced sextic-model formulas; H4 memory-capped IC; H6 44–48 bits (180 runs); counted F_p M / I / native ops over the §5a pricing band (native at 0, 0.1, 1 GAE), Legendre split test at one I | all 3,860 answers verified; validated (VAL-20261024-wd4: nonce-drawn exact replay of all 3,860 rows, independent k·P = Q verifier, 105 headlines recomputed); H1: IC trials ∝ h^-0.402 (95% [0.380, 0.424]) vs rho h^-0.468 → no large-cofactor win; H2 (h = 1): IC 0.43–0.44·p Jacobian ops vs rho 0.78–0.96·p, per op 41M+I vs 12M+I, band 0.59–2.04 with native work in GAE (Erratum V) **unresolved** at 28–40 bits (≈1.8× rho at measured cost, I = 3M, split test included); h = 4: rho cheaper in every cell at 36–40 bits; H4: memory-capped IC reverts to rho; H6: constants hold at 44–48 bits | counted units only; RunPod CPU pods (AMD EPYC 4564P, 16 vCPU) and a 4-vCPU cloud container, L0 | [`research/weil_descent_angles_20261018`](../research/weil_descent_angles_20261018/REPORT_ROUND4.md) ([PDF](20261018-weil-descent-round4-genus2-ic/REPORT_ROUND4.pdf)) |
| 2026-10-18 | [`20261018-weil-descent-n2-routes`](20261018-weil-descent-n2-routes/) | ECDLP on Scholten-type `E/F_{p²}` (`Jac(C) ~ Res E`, C genus 2 over F_p), `log2 #E` 20–40, 3 instances × 10 targets per size: rho (negation map, r = 64, DP trails, fruitless-cycle escape) vs genus-2 first-cycle double-large-prime IC after the transfer τ (Arm J) vs Weil-descended summation-polynomial decomposition (Arm D), c = 1, 2, 4; counted F_p M / I / native ops priced over {I = 3M, 2·log2 p M} × {Jacobian op measured, = one E(F_{p²}) add} × {native 0, 0.1, 1 GAE} | 1,260/1,260 answers verified; validated (VAL-20261024-wd3: nonce-drawn exact replay of all 1,368 rows incl. the control, independent k·P = Q verifier, 62 headlines recomputed); rho steps/p matches 0.886·√ℓ/p (K6); Arm J ≈ 0.27–0.37·p Jacobian ops (independent-trial control agrees) vs rho 0.31–0.44·p; per op 41M+I vs 12M+I; Arm J/rho band 0.51–2.98 with native work in GAE (Erratum V), **unresolved** at every size (rho cheaper in 10/12 cells at 40 bits, 2.8× at measured cost, I = 3M); Arm D 2.7–66× rho, rho cheaper in every cell | counted units only (host-independent); 4 vCPU cloud container, L0 | [`research/weil_descent_angles_20261018`](../research/weil_descent_angles_20261018/REPORT.md) ([PDF](20261018-weil-descent-n2-routes/REPORT.pdf), [run report](20261018-weil-descent-n2-routes/run-report-itemOJ-20261018T2132Z.pdf)) |
| 2026-10-16 | [`20261016-ic-rule-v7`](20261016-ic-rule-v7/) | ledger §23's single-target comparison at baseline v7 (v6 + R11's streamed build): the index calculus against Pollard rho on the same unseen public point, six sizes 2^36.6–2^47.2, 64 targets and 4 A/A repeats a size, 408 rows, each checked and read against §23, rule v6 and rule v3; v7's own strong rho as the reference check | **rho's cold lead narrower again**: 3.43–11.51× (rule v6: 3.78–12.06×; rule v3: 5.23–20.97×), 7.03 / 6.37 / 11.51× at 2^44.3 / 2^44.5 / 2^47.2; online the index calculus is 14.1–37.0× faster; 408/408 checked, every logarithm §23's, reference admissible (rho 0.57–0.78× the strong walk a step); both arms timed in one process, so the §5a band gives one figure — accounting | Emerald Rapids (family 6 model 207), 4 cores, isolated on CPU 2 (`isolated_bench`, PSI gate) | [`research/ic_tool_program/rule/v7`](../research/ic_tool_program/rule/v7/) ([PDF](20261016-ic-rule-v7/report.pdf)) |
| 2026-10-16 | [`20261016-ic-rule-v6`](20261016-ic-rule-v6/) | ledger §23's single-target comparison at baseline v6 (v4 + R06 + R08): the index calculus against Pollard rho on the same unseen public point, six sizes 2^36.6–2^47.2, 64 targets and 4 A/A repeats a size, 408 rows, each checked and read against §23 and rule v3; v6's own strong rho as the reference check | **distance to rho about 40% smaller**: cold, rho still faster at every size, 3.78–12.06× (rule v3: 5.23–20.97×), 7.90 / 7.40 / 12.06× at 2^44.3 / 2^44.5 / 2^47.2; online the index calculus is 14.2–36.4× faster; 408/408 checked, every logarithm §23's, reference admissible (rho 0.70–0.85× the strong walk a step); both arms timed in one process, so the §5a band (0 / 0.1 / 1 GAE) gives one figure — accounting | Emerald Rapids (family 6 model 207), 4 cores, isolated on CPU 2 (`isolated_bench`, PSI gate) | [`research/ic_tool_program/rule/v6`](../research/ic_tool_program/rule/v6/) ([PDF](20261016-ic-rule-v6/report.pdf)) |
| 2026-10-17 | [`20261017-volcano-repaired-2935`](20261017-volcano-repaired-2935/) | Repaired bounded survey checkpoint | 2,935 vertices, all 51 strata; 46,960 records: 30,270 verified, 14,626 exhausted, 2,064 timeout. 1,530,557 relations / 71,296,000 actual calls. One interrupted attempt excluded and retained. No admitted runtime or external fastest claim. | Frozen release runner; native capsule host observations; raw wall unqualified | [Evidence](../research/full_volcano_graphwide_ic_20261017/execution/recovery-20261017T1450Z/README.md), [PDF](20261017-volcano-repaired-2935/report.pdf) |
| 2026-10-17 | [`20261017-rootfinding-native-cycles`](20261017-rootfinding-native-cycles/) | Native exact finite-field component controls, predicate-stage diagnostics, actual GF(2^83) norm search and affine-cone profile | 60 s hard search inconclusive, 0 verified models and no exact count; 66 odd-field extraction controls across11 fields; 16,133 formal cone variables and2,879 parity rows, not measured speedup; no qualified end-to-end gain | Managed Linux x86_64; recorded one-core/4GiB budgets, no qualified isolation | [Study and preservation scope](../research/rootfinding_publication_20261017_v1/README.md), [latest PDF](20261017-rootfinding-native-cycles/research/autolab_cycle_20261017_v7/RESULTS.pdf) |
| 2026-10-17 | [`20261017-volcano-C-finite-field`](20261017-volcano-C-finite-field/) | Original C k=1 reduced Tate and projected-prime subgroup relations; r=7 | 3,738/3,738 prefix targets verified; 15,042 equations / 9,171 queries; exact re-execution. Local labels: 517 vertices / 24 strata, conductor 2,985,984–967,458,816; 1,352 unknown. End-to-end ns min/mean/max 121,110 / 211,175.290 / 3,620,010, n=3,738, unqualified. No external speed claim. | Xeon Platinum 8573C, four-CPU quota, release code; unqualified wall observations | [Study](../research/full_volcano_graphwide_ic_20261017/execution/finite-field-k1-evidence/README.md), [PDF](20261017-volcano-C-finite-field/report.pdf) |
| 2026-10-17 | [`20261017-volcano-repaired-qa`](20261017-volcano-repaired-qa/) | Watchdog recording repair, new control and three-root pilot | 60 attempts: 40 verified, 18 exhausted, 2 timeout. Exact baseline completed pairs 58; censored pairs 2. No runtime improvement or external fastest claim. | Xeon Platinum 8573C, four-CPU quota, release; raw wall unqualified | [Protocol](../research/full_volcano_graphwide_ic_20261017/execution/WATCHDOG_REPAIR_PROTOCOL.md), [PDF](20261017-volcano-repaired-qa/report.pdf) |
| 2026-10-17 | [`20261017-volcano-ic-release-stopped`](20261017-volcano-ic-release-stopped/) | Separate release survey, stopped on failed audit | 70 audited vertices, all 51 strata; 1,120 accepted attempts (810 verified, 280 exhausted, 30 timeouts); one failed 16-record capsule excluded and preserved. 42,746 relations / 1,383,570 actual calls. No admitted runtime comparison or external speed claim. | Xeon Platinum 8573C, Linux x86-64, 4 CPU quota; release build, unqualified wall observations | [Study](../research/full_volcano_graphwide_ic_20261017/execution/README.md), [PDF](20261017-volcano-ic-release-stopped/report.pdf) |
| 2026-10-17 | [`20261017-volcano-ic-campaign`](20261017-volcano-ic-campaign/) | Checked projected-subgroup IC, MITM/subtraction, matched rho/BSGS, two public targets and explicit failures | Dev survey: 99 vertices, all 51 strata; 1,584 attempts, 1,065 verified, 422 exhausted, 97 timeouts. 57,176 relations / 2,223,204 source trials / 2,075,145 actual oracle calls. Release gates: 56 exact completed comparisons, four censored. Not all vertices. External comparison: not run; no runtime speedup claim. | Xeon Platinum 8573C, Linux x86-64, 4 CPU quota, L0/debug counts; raw wall unqualified | [Study](../research/full_volcano_graphwide_ic_20261017/execution/README.md), [pilot PDF](20261017-volcano-ic-campaign/pilot-report.pdf), [all-strata PDF](20261017-volcano-ic-campaign/all-strata-99-report.pdf) |
| 2026-10-17 | [`20261017-generic-dlp-memory-parallelism`](20261017-generic-dlp-memory-parallelism/) | `bsgs_fast` table-slot prefetch (kernels hint each visited x a round ahead) and `prime_fast` Jacobian `mul` / Straus–Shamir `combine` (rho start-up), main `b1bf5b893` vs `c699775dd` with an A/A arm, one target per process, 7 rotated rounds (5 at 52 bits): BSGS chain and paired (K = 16) full group at 40–52 bits (1 thread) and 48 bits (3 threads), `rho_parallel` at 32–52 bits (1 and 3 threads); PARI/GP 2.15.4 `elllog` on the same curves and targets | counted outputs identical in every configuration (answers, steps, table entries, DPs; 120 field-operation rows); BSGS one-target `total_s` baseline/candidate 1.30–1.44× chain and 1.74–1.98× paired at 44–52 bits (verdict improves), 40 bits within noise; rho `solve_s` 5.84× at 32, 3.75× at 36, 1.82× at 40, 1.14× at 48 bits (1 thread), 44 and 52 bits within noise; start-up alone 6.8–16.1×; vs PARI/GP `elllog` (same targets, 1 thread): candidate/PARI 0.020–0.167, baseline/PARI 0.022–0.974 | Intel Xeon @ 2.10 GHz (Sapphire/Emerald Rapids class), 4 vCPU KVM, isolated_bench on CPU 3 (CPUs 1–3 for 3 threads), L0; 26/438 runs contended, left out | [research/generic_dlp_memory_parallelism_20261017](../research/generic_dlp_memory_parallelism_20261017/README.md) ([PDF](../research/generic_dlp_memory_parallelism_20261017/REPORT.pdf), [run report](../research/generic_dlp_memory_parallelism_20261017/reports/run-20261017T0201Z/report.pdf)) |
| 2026-10-17 | [`20261017-generic-dlp-correctness`](20261017-generic-dlp-correctness/) | generic-DLP correctness fixes, deterministic counts before (`main` `b1bf5b893`) and after: `pollard_collab` negation-map 2-cycle escape (512/512/256 walkers on `demo-small`, `demo-mid`, `demo-32`, with and without the negation map); Pohlig–Hellman digits by baby-step giant-step with one `⌈√q⌉` table per prime (24 targets × bounds 2^14, 2^17 on the 47-bit `y² = x³ + 4` curve of order `3·19⁴·151·181·13171`) | collab dead trails with the negation map 50 → 1, 106 → 0, 197 → 15, every DP record verifies, no-negation arm identical; Pohlig–Hellman `total_steps` 284,364 → 10,682 (26.62×, 1.85–46.53× per solve), all 48 answers correct and identical; nothing timed | counts, host-independent; rustc 1.97.0 release | [study](../research/generic_dlp_correctness_20261017/README.md), [report](20261017-generic-dlp-correctness/REPORT.pdf) |
| 2026-10-17 | [`20261017-isogeny-volcano-cost`](20261017-isogeny-volcano-cost/) | Pre-registered ecbench study (PROTOCOL v1/v1.1): rho.negation, bsgs.negation and ic.pipeline (32 smallest abscissae, MITM) on every curve of 6 ordinary 24-bit volcanoes (ℓ = 2, 3; ramified/split/inert craters; 200 curves × 4 isomorphic models, isogeny-transported instance, planted_shared targets) plus j = 0 / 1728 controls; 46,912 measured runs, all verified, 408/408 replays exact | BSGS identical on every curve and model. Rho: floor/crater 1.022 [0.983, 1.062] (90%), no horizontal or coordinate effect (τ inside null). IC yield: floor/crater 0.980 [0.957, 1.004], inconclusive (planted +5% control missed); between isomorphic models τ = 4.7% (p = 0.0005) > between same-level curves τ = 2.2%: a coordinate effect. Exploratory: ℓ = 2 floors ≈ −6.5% yield (cyclic 2-part). Rho below IC on all 800 curves at every §5a weight (IC ≈ 30–60× rho). Controls: IC base+1 1.061 (pred. 1.063), rho.cubic 0.70, rho.quartic 0.71 | Intel Xeon @ 2.80 GHz, 4 vCPU shared VM, L0, counted units only | [`research/isogeny-volcano-cost_20261017`](../research/isogeny-volcano-cost_20261017/README.md) ([PDF](20261017-isogeny-volcano-cost/report.pdf)) |
| 2026-10-16 | [`20261016-isogeny-volcano-rho`](20261016-isogeny-volcano-rho/) | `volcano-rho`: one ECDLP instance (40-bit p, n = 272748451513) carried by explicit, verified Vélu 3-isogenies to every level of a depth-3 3-volcano (curve A: 80 curves, 2 crater / 6 / 18 / 54 floor; curve B: split crater); single-walker DP Pollard rho (32-adding, no negation), 100 paired-seed solves on each of 29 curves + 3 isomorphic controls, group additions and wall time | no level effect: pooled mean iterations L0 700,483 ± 47,849, L1 681,766 ± 26,525, L2 637,158 ± 20,410, floor 659,589 ± 20,993, all 659,263 ± 12,422 (min 8,477, max 2,099,707) vs √(πn/2) = 654,547; control 674,042 ± 40,816; per-curve means 572,846–733,141; 641–661 ns/op on every curve; 3,200/3,200 solves correct. Curve B (`--crater split`, p = 714095314843, prime order, 41 curves, 4,400 solves): L0–L3 1,091,654 / 1,090,391 / 1,081,516 / 1,099,508 (each ± ~35,000), all 1,090,981 ± 17,380 vs √(πn/2) = 1,059,102 (r = 32 walk heuristic ×1.016 = 1,076,000); control 1,097,651 ± 60,787. Curve C (ℓ = 2, `--bits 48`, p ≡ 1 mod 8, the whole depth-3 2-volcano: 30 curves, 2/4/8/16, all measured, 3,300 solves): L0–L3 519,550 / 513,250 / 486,931 / 496,402 (± 39,163 / 26,834 / 18,140 / 12,454), all 497,666 ± 9,336 vs √(πn/2) = 490,158; control 478,319 ± 28,790. Single-solve spread matches the birthday model (sd/mean 0.52 on all three curves). Pull-back control (`--walk pullback`, curve C, 33 arms × 20 seeds): 20/20 seeds took exactly the same number of steps on every curve; cost per step 6.4–7.6 µs vs 0.76 µs native. Curve D (j = 0 crater, D_K = −3, whole depth-5 2-volcano, 32 curves, `ca volcano --automorphisms`, 14,400 solves): plain negation-map rho flat at 140,242 ± 1,053 ops on every level; the order-6-automorphism-folded rho on the crater 74,024 ± 3,560, i.e. 1.89 ± 0.09× fewer ops (√3 = 1.73 predicted; both arms above their ideals by 1.23× / 1.13×), 1.33× in wall time. Curve E (j = 1728 crater, D_K = −4, whole depth-5 2-volcano, 32 curves, 14,400 solves): plain flat at 1,339,300 ± 11,010 ops; the order-4-folded rho on the crater 1,018,110 ± 47,342, i.e. 1.32 ± 0.06× fewer ops (√2 = 1.41 predicted and excluded), but 0.44× (2.3× slower) in wall time: ca folds j = 1728 with the generic `glv_rho_solve` (174 vs 57 ns/op), not a tuned covariant walk. Instance study (`--instance-study`, curve C root, 5 arms × 1,000 solves): redrawing k, the generator, all three, or k ≤ 2^16 against walk-seed-only 487,658 ± 16,110: means 480,254 / 492,522 / 496,427 / 487,206 (each ± ~16,000), every |z| < 0.8, KS p > 0.6, mean differences within ±4.7 %; 5,000/5,000 correct, replay 25/25 | Intel Xeon @ 2.80 GHz, 4 vCPU shared VM, 4 threads, jobs interleaved, no isolation (L0) | [`research/isogeny-volcano-rho`](../research/isogeny-volcano-rho/README.md) ([PDF](20261016-isogeny-volcano-rho/report.pdf)) |
| 2026-10-17 | [`20261017-eigen-seta-pk-degree-test`](20261017-eigen-seta-pk-degree-test/) ([run PDF](20261017-eigen-seta-pk-degree-test/RUN.pdf), [results PDF](20261017-eigen-seta-pk-degree-test/REPORT.pdf)) | Eigen-Séta attacker oracle: testing a candidate secret degree f from the public key alone (`eigenx` `pk_degree_test`, Kani chain of length e on E_A × E_A) against one full decapsulation (chain of length E), L1/L3/L5, one key each, interleaved | chain e/E = 569/1076, 832/1594, 1087/2106; time median 0.79 vs 1.28 s (L1, n=7), 2.72 vs 5.54 s (L3, n=3), 6.84 vs 13.34 s (L5, n=3); 158 wrong candidates, 0 accepted; attack-cost accounting, not a KEM speedup; no external implementation of this computation exists to compare against | Intel Xeon @ 2.10 GHz, 4 vCPU shared VM, unpinned, L0 | [`research/eigen_seta_assessment_20261017`](../research/eigen_seta_assessment_20261017/REPORT.md) |
| 2026-10-17 | [`20261017-gpu-nist-jac-seed`](20261017-gpu-nist-jac-seed/) ([report](20261017-gpu-nist-jac-seed/REPORT.md), [graph](20261017-gpu-nist-jac-seed/seeding.svg)) | `gpu/nist` rho walk-seeding / jump-table build (`EcCurve::double_scalar_mul`) switched from affine double-and-add to the inversion-free a=-3 Jacobian ladder (`n_double`/`n_madd`) with one final `to_affine`; `jmadd` dispatches the equal/inverse cases so the result is bit-identical when Q is a multiple of G (the walk's case, ~2% of seeds) | P-256 seeding 0.66 vs 11.53 ms/seed, 17.4x; field inversions per seed ~750 -> 1 (P-384 ~1150 -> 1, test-verified, not timed); 0 mismatches vs the affine ladder over 3000 random dependent seeds; setup-only (reseeds are rare vs walk steps) | op-count reduction, wall-clock corroboration; 4 vCPU cloud VM, L0, no isolation/PMU | [`benchmarks/20261017-gpu-nist-jac-seed`](20261017-gpu-nist-jac-seed/REPORT.md) |
| 2026-10-17 | [`20261017-n83-e2e-precision`](20261017-n83-e2e-precision/) ([run PDF](20261017-n83-e2e-precision/RUN.pdf), [results PDF](20261017-n83-e2e-precision/RESULT.pdf), [graph PDF](20261017-n83-e2e-precision/precision.pdf)) | N83 K1104/root11 versus K1120/root11, 16 sealed public points, 64 fresh IC processes and 16 same-point rho solves; provider ZIP and every result member bound to independent replay | K1120 mean cold process 119.701 s versus K1104 119.847 s; paired K1104-minus-K1120 mean 145.454 ms, 95% interval [-92.776, 383.684] ms; frozen selection `BOUNDED_UNKNOWN` | Tier 1 cloud instance, exact source and topology receipts | [`research/n83_e2e_precision_20261016`](../research/n83_e2e_precision_20261016/RESULT.md) |
| 2026-10-17 | [`20261017-f5-gf2-defaults`](20261017-f5-gf2-defaults/) | matrix-F5 / GF(2) opt-in switches as defaults: direct pack, direct unpack, table reuse; `f4_f2_bench` F5 (n ≤ 24, Reduced and SelectiveEchelon, 1/4 threads) and matrix F4, `f6_ic_probe` inherited F4; arms on / each off / all off; 3 then 15 rounds, decision rule committed before run 2 | all arms exact (rows, bases, decisions, word counts); direct pack **on by default** (1.006–2.173× every F5 cell); direct unpack stays opt-in (0.986× on n24 d4 Selective 4 t); table reuse stays opt-in (0.955× matrix F4 n16 m24); all three vs previous defaults 1.11–1.27× on the largest F5 cases | Intel Xeon @ 2.10 GHz, 4 vCPU KVM, AVX-512F, shared, unpinned, L0 | [`research/f5_gf2_defaults_20261017`](../research/f5_gf2_defaults_20261017/README.md) ([PDF](20261017-f5-gf2-defaults/REPORT.pdf)) |
| 2026-10-16 | [`20261016-sea-point-count`](20261016-sea-point-count/) | matched BSGS, cached SEA, cold P-192 API and unchanged CM count control; five A/A and five A/B pairs each | BSGS24 61.747→31.495 µs/call (paired 1.98652×), BSGS32 327.251→117.994 µs (2.79019×), BSGS40 1936.899→591.519 µs (3.24310×); SEA40 0.81228×, SEA192 1.02393×, cold API 1.00469× all within A/A envelope; 140/140 verified records | AMD EPYC 9V74 VM, CPU 4 pinned, movable-thread eviction/process monitoring, PSI unavailable, shared host | [study](../research/sea_point_count_20261016/README.md), [run](../research/sea_point_count_20261016/reports/run-20261016T0205Z/REPORT.md) |
| 2026-10-16 | [`20261016-n83-precomputed-rho-control`](20261016-n83-precomputed-rho-control/) | N83 a=1 Koblitz (r = 8569786107849059), 16 public points of `gha-38597929540-1`: frozen IC K3300 (Tier 1) and K600 (hosted) against Pollard rho with a precomputed `G`-only distinguished-point table (Bernstein–Lange, fold step), table time-matched to the IC setup wall or memory-matched to IC max RSS; empty-table fold rho as positive control | online median IC/precomputed rho: K3300 3.74× (95% CI 2.65–11.05, time-matched), 40.61× (24.27–71.72, memory-matched); K600 81.52× (46.35–236.59) and 214.73× (47.94–483.84) time-matched, 395.53× memory-matched — precomputed rho faster in every matched pair, so the 113× and 12.29× "IC beats rho" readings do not survive; empty-table rho/IC 70.9× (K3300), 3.62× (K600); every recovered scalar of every arm replayed, all agree; counts (§5a) unranked | hosted `ubuntu-24.04`, 4 vCPU shared, L0 (EPYC 7763, EPYC 9V45, Xeon 6973P-C; ratios within one runner) | [`research/20261016-n83-precomputed-rho-control`](../research/20261016-n83-precomputed-rho-control/README.md) ([PDF](20261016-n83-precomputed-rho-control/REPORT.pdf)) |
| 2026-10-16 | [`20261016-generalized-rootfinding`](20261016-generalized-rootfinding/) | historical Python complete-separator calibration, 20 fields / 38 curve contexts / 3 cold pairs; compact support verification | prior cached separator / batch whole-cold median 1.3830x; actual GF83 support-only 1.1409x; repeated-root NIST support cases regress; no qualified wall, IC/rho, or F4/F5/F6 claim | managed Linux x86_64, 1 CPU / 4 GiB per worker; isolation unqualified | [`study`](../research/generalized_rootfinding_20261016/README.md), [`results PDF`](20261016-generalized-rootfinding/RESULTS.pdf), [`run reports`](../research/generalized_rootfinding_20261016/reports/run-20261016T0125Z/REPORT.md) |
| 2026-10-17 | [`20261017-prime-order-search`](20261017-prime-order-search/) | `find_prime_order_curve` accepting a curve by `PrimeCurve::prime_order` (one point stepped across the Hasse interval, O(√p) additions) instead of `point_count` + primality (O(p) Legendre symbols); `ecbench plan` wall time on one-curve `prime_search` specs, 16–26 bits, main vs change, 3 runs each | plan time 0.21 → 0.040 s (16 bits), 6.90 → 0.064 s (22), 10.96 → 0.046 s (24), 217.6 → 0.137 s (26; 1,592×); same random draws and curves: all 21 committed `prime_search` sessions re-plan to their 288 recorded workload IDs; unit test agrees with the naive count on 400 curves and the naive search at 8–16 bits — engineering, setup only, no measured result changes | Intel Xeon @ 2.10 GHz, 4 vCPU cloud container, shared, unpinned, L0 | [`research/prime_order_search_20261017`](../research/prime_order_search_20261017/README.md) ([PDF](20261017-prime-order-search/REPORT.pdf)) |
| 2026-10-17 | [`20261017-isogeny-flint-losses`](20261017-isogeny-flint-losses/) | isogeny_algos against FLINT 3.0.1 and PARI/GP 2.15.4 after fixing the 49 cases FLINT won and the SEA case PARI won on 2026-10-16: polynomial products and squares n = 16–16384, x^p mod g deg 32–1024, over 2^61 − 1, 2^127 − 1, 2^255 − 19, CSIDH-512 prime; Φ_ℓ ℓ ≤ 89; SEA on 30 curves. Changes: explicit CRT, lazy input reduction, AVX-512 IFMA NTT (runtime-detected, portable fallback), wrapped products past powers of two, prepared/cyclic Barrett, four-output word kernels | ours/FLINT < 1 in all 114 polynomial cases (max 0.96, median 0.35; was up to 2.98); former losses now 0.16–0.81; 0 output mismatches (114 polynomial cases, 23 Φ_ℓ levels, 30 SEA orders); SEA over 2^127 − 1 (the last loss, to PARI with precomputed seadata: 878 vs 708 ms) now 545 vs 647 ms (0.84) with an Atkin-aware search and stopping rule, 2^61 − 1 18 vs 79 ms; 154/154 tests with IFMA on and off | 4 vCPU Xeon VM (AVX-512 IFMA), 1 isolated CPU, 64 runs none contended, best of 2 rounds per tool | [`isogeny_algos/docs/flint-losses-20261017`](../isogeny_algos/docs/flint-losses-20261017/REPORT.md) ([PDF](20261017-isogeny-flint-losses/REPORT.pdf)) |
| 2026-10-16 | [`20261016-strong-rho-step3`](20261016-strong-rho-step3/) | strong signed-Frobenius rho reference (`koblitz_rho_fixture … strong`), round 3: walk compiled with `pclmulqdq` so field products inline, walk starts formed `lanes` at a time with one batched inversion; Callgrind instructions per walk step at n = 53; native ns/step A/A + 5 A/B rounds at n = 53, 61 | 781 → 718 instructions per step (−8.1%, 1.09×), outputs identical at n = 41, 53, 61; native 1.008× at n53 (A/A 5.6%, not established), 1.025× at n61 (A/A 2.4% from 4 runs, marginal, not claimed); IPC unavailable (no hardware PMU) | Intel Xeon @ 2.10 GHz, 4 vCPU cloud VM, `isolated_bench --cpus 3 --max-other-cpu 0.3`, 4 of 32 runs contended (excluded) | [`research/rho_step3_20261016/`](../research/rho_step3_20261016/), [report](../research/rho_step3_20261016/report/report.pdf) |
| 2026-10-16 | [`20261016-strong-rho-canon2`](20261016-strong-rho-canon2/) | strong signed-Frobenius rho reference (`koblitz_rho_fixture … strong`), canonicalization round 2: `i64` casts in `MulMod`, branchless `rotate`, reused rotations, precomputed ±λ^k with Shoup products, inlined `canonicalize`; Callgrind instructions per walk step at n = 53; native ns/step A/A + 5 A/B rounds at n = 53, 61 | 938 → 781 instructions per step (−16.8%, 1.20×), outputs identical at n = 41, 53, 61; native 1.173× at n53 (A/A 20.6%, not established), 1.135× at n61 (A/A 12.1%); IPC unavailable (no hardware PMU) | Intel Xeon @ 2.10 GHz, 4 vCPU cloud VM, `isolated_bench --cpus 3 --max-other-cpu 0.3`, 0 of 32 runs contended | [`research/rho_canon2_20261016/`](../research/rho_canon2_20261016/), [report](../research/rho_canon2_20261016/report/report.pdf) |
| 2026-10-16 | [`20261016-fp64-branchfree`](20261016-fp64-branchfree/) | `std::hint::select_unpredictable` for the Montgomery reduction's final subtraction, `add` and `sub` in production `fp_backend::Fp64` (p < 2^63) and `prime_fast::Fp64` (p < 2^62), bit-identical results; baseline vs candidate `hwcost` binaries (only the two field files differ) alternated A1 B1 A2 B2: the rho kernel per field and batch size, field-op microbenchmarks, and the production rho `prime_fast::rho_parallel` end to end (44-bit curve, one thread, known-answer solves) | rho kernel 0.40–0.44× (`fp_backend::Fp64`) and 0.45–0.47× (`prime_fast::Fp64`) of baseline time at every B ≥ 4096; `rho_parallel` 98.9/98.6 → 68.2/71.1 ns per step (0.69, 0.72); dependent mul/sqr chains within +1.8%; unchanged controls within 3%; all 9 frozen claims PASS; dependent `sub` chains with a predictable wrap 18–33% slower (controls also moved, −27%/−14%) | Intel Xeon @ 2.10 GHz (family 6 model 207), 4 vCPU KVM, L0, no PMU | [`research/fp64_branchfree_20261016`](../research/fp64_branchfree_20261016/) ([run report](../research/fp64_branchfree_20261016/reports/run-20261016T2319Z/run_report.pdf)) |
| 2026-10-16 | [`20261016-f4fp-blocked-pairs`](20261016-f4fp-blocked-pairs/) | `f4_fp` Faugère–Lachartre pair reduction `D − C·B'` in blocks of 64 rows × 256-column tiles (`reduce_pairs_blocked`) against the row-by-row product (same binary, `F4_FP_FL_BLOCKED=0`) and msolve 0.6.5, 18 F_p systems (13 standard + 5 large: quad n10/n11, cubic n6, quart n4, overdet n14 m28), 1 thread, 3 interleaved rounds | identical bases in every round; blocked/control 0.78× quad_n10 (1.41 s vs 1.80 s), 0.89× quad_n11 (9.37 s vs 10.55 s), ranges disjoint; 0.88× quad_n9 (overlap); other cases within noise; vs msolve (-t 1, process wall): 0.78× / 0.75× quad_n10 / n11, 1.11–1.49× quad_n8, n9, cubic_n5, cubic_n6; no effect seen at 4 threads (exploratory) | Intel Xeon @ 2.10 GHz, 4 vCPU KVM, shared, unpinned, L0 | [`research/f4_fp_blocked_pairs_20261016`](../research/f4_fp_blocked_pairs_20261016/README.md) ([PDF](20261016-f4fp-blocked-pairs/REPORT.pdf)) |
| 2026-10-16 | [`20261016-inherited-f4-eager-runs`](20261016-inherited-f4-eager-runs/) | inherited-F4 eager rewrite through shift runs (the new non-BMI2 path, `KIC_F4_EAGER=runs`) against BMI2 `pdep∘pext`, the lazy rewrite and the bit scatter (the old non-BMI2 path), `f6_ic_probe` one binary, 9 Koblitz cells, f4 and f6p, 5 rounds × 3 reps, x86 proxy | 80/80 targets identical; runs charge exactly BMI2's units; vs bit scatter median CPU 1.22–1.70× lower on 6/9 cells (both engines), 1.27×/1.07× K1/2^19, level on K1/2^17 d6/d7; vs BMI2 2–28% slower (BMI2 stays default there); aarch64 unmeasured | Intel Xeon @ 2.10 GHz, 4 vCPU KVM, BMI2, shared, unpinned, L0 | [`research/inherited_f4_eager_runs_20261016`](../research/inherited_f4_eager_runs_20261016/README.md) ([PDF](20261016-inherited-f4-eager-runs/REPORT.pdf)) |
| 2026-10-16 | [`20261016-f6-gate-first-x86`](20261016-f6-gate-first-x86/) | gate-first F6-IC order (`KIC_F6_GATE_FIRST`, now default on) against the specialise-then-ask order, plus the RREF root (`KIC_F4_INHERIT_ROOT=rref`) and both, `f6_ic_probe` one binary, 9 Koblitz cells (the W5 four + K0/2^19 d7, K1/2^19 d6, K1/2^17 d7, K1/2^29 d8, K0/2^37 d9), x86 eager rewrite, 5 rounds × 3 reps | 80/80 targets decided identically in every arm and round; F6-IC 1.336–1.733× fewer word XORs on all 9 cells, median CPU 1.56–2.12× lower (worst round pairing ≥ 1.25); inherited F4 unchanged; skipped-node counts equal the aarch64 study's; RREF root mixed (1.10–1.23× larger cells, 0.89–0.98× smaller), stays off | Intel Xeon @ 2.10 GHz, 4 vCPU KVM, BMI2, shared, unpinned, L0 | [`research/f6_gate_first_x86_20261016`](../research/f6_gate_first_x86_20261016/README.md) ([PDF](20261016-f6-gate-first-x86/REPORT.pdf)) |
| 2026-10-16 | [`20261016-endo-native-bench`](20261016-endo-native-bench/) | GLV-2 through a cheap isogeny-chain endomorphism vs a width-w NAF baseline, natively (`endo-chain-bench`, curve-generic), on Bandersnatch (short Weierstrass model), Tom-384 and CP6-782 G1: counted field operations M_eq = M + S per k·P (256 pairs) against the frozen model, timed median/min over 20 rounds with an A/A arm, width × table grid, φ(P) stage diagnostics; preregistered (`PROTOCOL.md`), positive control 97/97 arms equal to the CryptoPro-B sweep | all 5 preregistered conditions met on all 3 curves; counted ratio best baseline / best GLV-2 1.525 / 1.521 / 1.492 (model 1.523 / 1.524 / 1.494); declared GLV vs fastest baseline by median 1.504 / 1.504 / 1.570, min 1.528 / 1.530 / 1.520; A/A median ratio 0.997 / 1.001 / 1.038; every total arm within 0.31 % of the model; φ(P) counts 162/162 equal to the model but the one declared exception — engineering, variable-time, Bandersnatch Edwards arithmetic not measured | Intel Xeon @ 2.10 GHz cloud VM, 4 vCPU, timing pinned to CPU 3 via `isolated_bench` (admitted, uncontended), L0 | [`research/endo_native_bench_20261016`](../research/endo_native_bench_20261016/README.md) ([PDF](20261016-endo-native-bench/REPORT.pdf), [run report](../research/endo_native_bench_20261016/reports/run-20261016T1759Z/report.pdf)) |
| 2026-10-16 | [`20261016-j0-parallel-relations`](20261016-j0-parallel-relations/) | j=0 staged IC relation collection serial vs rayon-parallel (index-order-preserving, `RAYON_NUM_THREADS=1` = sequential), `j0_stage_ladder` 16/20-bit, 2 interleaved reps per arm at 14 threads + 1-thread regression check, vs `origin/main` `569b157f3` | engineering (wall scaling, counted work unchanged): relations stage median ~1025 ms → ~234 ms (**4.4×**) at 16 bits and ~39.6 s → ~13.2 s (**3.0×**) at 20 bits on 14 threads; no 1-thread regression beyond unseeded trial-count spread; every run recovered the planted scalar, rho agreement, 48 relations; external comparison: not run (internal parallelization) | Apple M4 Pro, 14 cores, shared, no isolation receipt | [`research/j0_parallel_relations_20261016`](../research/j0_parallel_relations_20261016/) ([run report PDF](20261016-j0-parallel-relations/run-report.pdf)) |
| 2026-10-16 | [`20261016-strong-rho-assurance`](20261016-strong-rho-assurance/) | strong signed-Frobenius rho reference (`koblitz_rho_fixture … strong`): step counts against √(πr/2A) on 400 fixtures at n = 41, 53, 61; Callgrind instructions per walk step at n = 53; native ns/step A/A + 5 A/B rounds at n = 53, 61 for `apply2` basis conversion, reduced `add_mod`, fixed table hasher | steps/ideal mean 0.994, 0.922, 0.943 (95% CI upper 1.044, 0.971, 0.993); 1,196 → 938 instructions per step (−21.5%), outputs identical; native 1.023× at n53 (A/A 10.7%, not established), 1.209× at n61 (A/A 18.3%); IPC unavailable (no hardware PMU) | Intel Xeon @ 2.10 GHz, 4 vCPU cloud VM, `isolated_bench --cpus 3 --max-other-cpu 0.3`, 2 of 32 runs contended (excluded) | [`research/rho_assurance_20261016/`](../research/rho_assurance_20261016/), [report](../research/rho_assurance_20261016/report/report.pdf) |
| 2026-10-16 | [`20261016-hwcost-round2`](20261016-hwcost-round2/) | `hwcost` round 2: (A) baseline vs `-C target-cpu=native` build of the rho kernel over `Fp64`, `FpWide<1..4>`, alternated A1 B1 A2 B2; (B) `Fp64` vs bit-identical branch-free variants (`Fp64Bf` masks, `Fp64Cm` `select_unpredictable`) with disassembly counts; (C) GPU profile (SMs as cores, overlapping pipes) against 46 recorded ECC2K-130 builds; (D) IC vs matched rho in wall time and dollars from frozen campaign records, §5a band | native `fp64` kernel 1.6–2.6× faster (ratio 0.38–0.63), `FpWide` no detected effect at 37/40 batch sizes; `Fp64Cm` kernel 0.40–0.50× `Fp64` at B ≥ 4096 (F1′ PASS), a priori model within 4–8% (F2′ PASS; `Fp64Bf` compiled to the same code, F1 invalid); GPU a priori 17.9% median error over 46 builds, 1.45% with one η per GPU, 19.5% across GPUs; IC > rho in wall time on every §5a-ranked curve (Koblitz 4/8, prime 5/6), none IC < rho; not an IC improvement | A, B: Intel Xeon @ 2.10 GHz (family 6 model 207), 4 vCPU KVM, L0, no PMU; C: recorded RTX PRO 6000 / B200 rates; D: campaign host Xeon 2.30 GHz, L0 | [`research/hwcost_round2_20261016`](../research/hwcost_round2_20261016/) ([run report](../research/hwcost_round2_20261016/reports/run-20261016T1654Z/run_report.pdf)) |
| 2026-10-16 | [`20261016-isogeny-vs-flint-pari`](20261016-isogeny-vs-flint-pari/) | isogeny_algos (round 5) against FLINT 3.0.1 and PARI/GP 2.15.4 on identical full-size inputs with identical outputs (0 mismatches): polynomial products and squares n = 16–16384, x^p mod g deg 32–1024, over 2^61 − 1, 2^127 − 1, 2^255 − 19 and the CSIDH-512 prime; Φ_ℓ mod p for ℓ ≤ 89; SEA on 30 curves (PARI with and without seadata) | **external ratio (ours / fastest external):** products 127-bit 0.42–0.95 (faster at every n), 255-bit 0.59–1.07; 61-bit FLINT nmod_poly faster for n = 32–2048 (to 2.5×), ours faster from 4096; 511-bit FLINT faster for n = 64–2048 (to 2.3×), level from 4096; x^p mod g FLINT faster at 61 bits (1.65–2.1×) and 511 bits (1.3–3.0×); Φ_ℓ ℓ ≤ 89 2.24 s vs PARI 11.4 s (5.1×); SEA 61-bit 41 vs 91 ms (PARI+seadata), 127-bit 1254 vs 1062 ms (PARI 1.18× faster); Magma not run (no licence) | 4-vCPU Xeon VM, tools/isolated_bench.py on one CPU, 121 runs, 0 contended, two rounds with order reversed, single thread | [`isogeny_algos/docs/external-20261016`](../isogeny_algos/docs/external-20261016/REPORT.md) ([PDF](20261016-isogeny-vs-flint-pari/REPORT.pdf), [summary](../isogeny_algos/results/p15-external/SUMMARY.md)) |
| 2026-10-16 | [`20261016-hwcost-rho-model`](20261016-hwcost-rho-model/) | `hwcost` analytical time-and-cost model (counted ops × measured cycles/op, memory roofline, measured thread scaling) calibrated on this host and validated against a batched-affine Pollard rho iteration (r-adding walk, one Montgomery batch inversion per step) over `Fp64` and `FpWide<1..4>` (2^63−25, 2^64−59, 2^128−159, P-192, P-256), B = 2^4 … 2^22 walks, 1 thread; scaling at 1/2/4 threads | calibrated model (one fitted residual per field, fitted on B ≤ 1024): median \|error\| 1.8–5.5% on B ≥ 4096, 5/5 PASS (≤ 30%); a priori (no fitted parameter): 4/5 PASS, `fp64` FAIL at 54.2%; size-extrapolated to P-256 from 1–3 limbs: 7.4%; rho kernel 28.4 (w1) – 196 (w4) ns/iter at B = 1024; 4-thread efficiency 0.83–0.94; clock 2.878 GHz (add) vs 2.797 (imul) | Intel Xeon @ 2.10 GHz (fam 6 model 207), 4 vCPU KVM cloud container, L0, x86-64 baseline build | [`research/hwcost_model_20261016/`](../research/hwcost_model_20261016/), [run report](../research/hwcost_model_20261016/reports/run-20261016T0459Z/run_report.pdf) |
| 2026-10-16 | [`20261016-fixed-degree-isogenies`](20261016-fixed-degree-isogenies/) | isogeny_algos fixed-degree isogenies (Benčina–Kutas–Merz–Petit–Stopar–Weitkämper) end to end at p = 1605631, steps 2–5 per norm-equation solver at 61/127-bit p, MITM/vOW baselines for d = 2^e, Strassen ℓ! mod (2^61 − 1), one CSURF-512 action | pipeline: 6/6 planted prime d (log_p d 0.51–0.57) found by Cornacchia and Kani-certified, 3/3 random targets with d ≈ 8–12p found (pairing-checked), Coron 0/2 at this small p; 1.9–3.9 s per instance, 94–99 % in End(E); steps 2–5 at 61 bits: Cornacchia and Coron 8/8 each to log_p d 0.64 (Coron faster in 7/8 setting–repetition pairs), trivariate 2/6; 127 bits Coron 6/6 in 0.04–4.3 s; Strassen 0.42× / 0.26× / 0.24× naive at ℓ = 10^5 / 10^6 / 4·10^6; CSURF-512 action 25.8 ms | 2 vCPU Xeon 2.8 GHz container, shared with the build, one run per setting, L0 wall | [`research/fixed_degree_isogenies_20261016`](../research/fixed_degree_isogenies_20261016/README.md) ([PDF](20261016-fixed-degree-isogenies/REPORT.pdf)) |
| 2026-10-15 | [`20261015-pair46-factor-bases`](20261015-pair46-factor-bases/) | pair-46 (53-bit CM(-19), p = 5t²+19t+19) factor-base campaign, 14 families; timed items: 01 endo-chain (ψ-chain DLP vs ±BSGS and rho on CM(-19) toys at 16–22 bits, 40 targets per arm and size; ψ x-evaluation vs affine addition on pair 46) and 06 PKM chained rational-map bases (one Buchberger relation system per target, p = 17–17921, 12 targets per level, vs matched rho) | 01: best ψ-chain S = 1.47 [1.28, 1.69] per √N vs ±BSGS 0.955 [0.86, 1.05] (ratio 1.54 [1.30, 1.82]) at 22 bits; ψ x-evaluation 454 ns vs addition 462 ns (c_E 0.98) on pair 46 — negative, constant; 06: per-system cost slope p^2.02 [2.00, 2.04] (chained A1, local toy range) vs rho p^0.52, projected relation stage about 4e6× rho at n1 = 5 (Python constants) — negative; campaign: no factor-base advantage found, 12/13 red-team upheld, item 14 refuted to empirical_negative, item 11 blocked | shared Linux host, 1 pinned core (taskset), L0, standalone Rust/Python instruments (no ecbench session) | [`research/pair46_factor_bases_20261015`](../research/pair46_factor_bases_20261015/) ([campaign PDF](20261015-pair46-factor-bases/REPORT.pdf), [01 report](20261015-pair46-factor-bases/01-endo-chain-report.pdf), [06 report](20261015-pair46-factor-bases/06-pkm-rational-map-report.pdf)) |
| 2026-10-16 | [`20261016-binary-mitm-ladder-l11-l12`](20261016-binary-mitm-ladder-l11-l12/) | binary MITM oracle ladder, `ℓ = 11` over `F_{2^33}` and `ℓ = 12` over `F_{2^37}` on the non-Koblitz `y^2+xy=x^3+zx+1` (2,017 / 4,023-point bases; pair tables 2,033,876 / 8,092,016 sums, 65 / 259 MB), 64 targets each, vs Gaudry pairs-and-solve on the same subspace | 0 disagreements on all 128 targets; median 1.746 ms vs 1.62 s (928.0×) at ℓ=11 and 8.566 ms vs 18.7 s (2,187.2×) at ℓ=12 — the largest rung pairs-and-solve was historically usable at; max 8,068 / 16,092 counted point-adds vs 2,098,176 / 8,390,656 quartic solves; all witnesses group-verified — engineering, no exponent or vs_rho claim | arm64 macOS, shared, unpinned (L0 wall, contended by other builds) | [`research/binary_mitm_oracle_l11_l12_20261016`](../research/binary_mitm_oracle_l11_l12_20261016/) ([PDF](20261016-binary-mitm-ladder-l11-l12/REPORT.pdf)) |
| 2026-10-16 | [`20261016-isogeny-large-ell`](20261016-isogeny-large-ell/) | isogeny_algos kernel → codomain and one point image at large prime degree ℓ = 101–10007 (pair-by-pair vs remainder tree to ℓ = 250007), 256- and 511-bit p: √élu (Montgomery, short Weierstrass) vs projective / x-only Vélu; CSIDH-512 with √élu leaves | Montgomery √élu codomain 5.58× (256-bit) / 5.27× (511-bit) Vélu at ℓ = 10007 (was 1.51× / 1.62×), crossover ≈ ℓ 150 (was ≈ 1000); images 1.27–1.51×; Weierstrass √élu 2.7–2.8× x-only Vélu (was slower), x-only Vélu itself 15–25 % faster; remainder-tree path slower than pair-by-pair to ℓ = 250007; CSIDH-512 no change outside noise; all outputs equal Vélu (130/130 tests) | 4 vCPU shared VM, one run per setting, L0 wall | [`isogeny_algos/docs/large-ell-20261016`](../isogeny_algos/docs/large-ell-20261016/REPORT.md) ([PDF](20261016-isogeny-large-ell/REPORT.pdf)) |
| 2026-10-16 | [`20261015-ic-improve4-01-genus3-relations`](20261015-ic-improve4-01-genus3-relations/) | genus-3 IC after cubic GHS, relation phase vs round 3's R2 (`r2:lpsgebw2`): C1 = field-level splitting test (Lucas test of the Cardano resolvent's cubic character, V_{n/3}(2+27·disc/P'^3)=2, n=q−(−3\|q); identical relations, shadow-verified every trial); C2 = 32 lockstep walks sharing one inversion (Montgomery); C3 = 70% oversampling + clique removal + SGE cx 32; C4 = C1+C2+C3 with κ re-tuned on training; held-out curves 0–4, q = 2^12–2^22; F_q-mult equivalents | C1 ADVANCES (exponent, constant, primitive): whole 0.756× at 2^22, exponent Δ −0.015 (12..22) / −0.034 (16..22), local 21–22 1.364 vs 1.408, per-trial log slope 9.75→2.71 units/bit. C2 ADVANCES (constant) 0.959×; C1+C2 0.715×, local 1.356. C3 TRADES (0.979×, LA 0.78×, gain shrinks with q). C4 TRADES: 0.690× at 2^22 but steep κ schedule, exponent +0.0045 (16..22). Distance to 4/3 (16..22 fit): 0.035 (C1+C2) vs 0.075. A/A Δ −0.0012; gate 0 41/41; every log verified | 4-core host, ≤ 3 single-threaded jobs, 4.5 GB cap (2^23 memory-limited) | [`research/ic_improve4_20261015/01-genus3-relations`](../research/ic_improve4_20261015/01-genus3-relations/README.md) |
| 2026-10-15 | [`20261015-genus3-2lp-rebalance`](20261015-genus3-2lp-rebalance/) | genus-3 index calculus with double large primes on GHS cubic covers (q prime ≈ 2^10–2^20), whole method in F_q plus mod-ℓ multiplications: rebuilt baseline (κ = 2, tree-cycle elimination + Lanczos) against a factor base retuned per size (κ ∈ {0.5…2} on training curves) and structured Gaussian elimination before Lanczos; 12 paired test instances per size, all 360 logs verified | baseline fit q^1.383 over 2^14–2^20 (99% [1.382, 1.384]), relation phase q^1.332, linear algebra q^1.447 (row weight 7.8 → 14.4); retuned κ: q^1.373, paired ratio 0.961 at 2^20; SGE: q^1.419, ratio 0.781 at 2^14 → 0.906 at 2^20; rebuilt baseline / rho on Jac(C) 0.16 raw at 2^14 (n = 4) | 4-vCPU Xeon cloud container, unisolated (counts are the metric) | [study](../research/ic_improve_20261014/04b-genus3-2lp-rebalance/README.md), [run report](../research/ic_improve_20261014/04b-genus3-2lp-rebalance/reports/run-20261015T0200Z/run-report.pdf) |
| 2026-10-15 | [`20261015-p61-adjacency-pilot`](20261015-p61-adjacency-pilot/) | selected-degree 5/13/37/59 adjacency generation and distinct kernel-first replay on admitted vertices of the certified `p61-i0025` class over `p = 2^61 - 1`; nested one-, 64-, and 4,096-vertex windows | 4,096 vertices, 28,672 edges and 471,040 kernel coefficients: 191.551 s generation, 296.931 s replay, 41,543,871 logical and 8,552,556 gzip bytes; exact shard, chain, source, and summary replay; one shared-host observation, L0 descriptive; full-class projection 3.632 TB logical / 0.748 TB gzip | macOS arm64, shared and unisolated; concurrent 8-thread p61 census | [`research/p61_isogeny_class_20261014`](../research/p61_isogeny_class_20261014/) ([PDF](20261015-p61-adjacency-pilot/p61-adjacency-pilot-report.pdf)) |
| 2026-10-15 | [`20261015-pdp-root-shape-replay`](20261015-pdp-root-shape-replay/) | the inherited-F4 decomposition stage (Koblitz curves over `F_{2^n}`, `n` prime) with and without cross-target root shape replay (F4Remake's idea, `KIC_F4_ROOT_REPLAY=1`), on the stage bench's `chain`, `chain-holdout` and `holdout` ladders, one binary; and `decompose_by_e3` (exact `m = 3`) against the pair-table oracle, 8 `(n, ℓ)` cells × 16 targets | default ÷ replay word operations **0.970, 0.954, 0.983**: replay costs more on all 9 cells (0.753–0.985×), verdicts identical; pilot on the frozen ladder 1.016 — a recorded null, the switch stays off; `decompose_by_e3` costs **553–34,901×** the table oracle's field multiplications — engineering, stage diagnostic | 4 vCPU Xeon 2.10 GHz, shared; deterministic counts | [`research/pdp_shape_replay_20261015`](../research/pdp_shape_replay_20261015/) ([report](../research/pdp_shape_replay_20261015/REPORT.pdf)) |
| 2026-10-15 | [`20261015-binary-mitm-ladder-l9-l10`](20261015-binary-mitm-ladder-l9-l10/) | binary MITM oracle ladder, `ℓ = 9` over `F_{2^27}` and `ℓ = 10` over `F_{2^31}` on the non-Koblitz `y^2+xy=x^3+zx+1` (519 / 1,053-point bases; pair tables 134,594 / 554,304 sums, 4.1 / 16.9 MiB), 64 targets each, vs Gaudry pairs-and-solve on the same subspace | 0 disagreements on all 128 targets; median 0.293 ms vs 724.9 ms (2,473.9×) at ℓ=9 and 0.735 ms vs 3,119.2 ms (4,244.2×) at ℓ=10; max 2,076 / 4,212 counted point-adds vs 134,912 / 525,312 quartic solves; all witnesses group-verified — engineering, no exponent or vs_rho claim | arm64 macOS, shared, unpinned (L0 wall, contended by other builds) | [`research/binary_mitm_oracle_l9_l10_20261015`](../research/binary_mitm_oracle_l9_l10_20261015/) ([PDF](20261015-binary-mitm-ladder-l9-l10/REPORT.pdf)) |
| 2026-10-15 | [`20261015-f4-generic-field`](20261015-f4-generic-field/) | PKM tower F4 engine generic over `PrimeField` (`f4_tower_generic`) against the u32 `f4_fp_tower`, and the new AVX-512 IFMA backend `Fp52` against `Fp64`; one system per run, Kummer / split / torus Dickson towers, m = 2 N = 16 and m = 3 N = 12; engine cost per multiply-add at 31, 32, 45, 61 bits, P-192, P-224 | 5/5 pre-registered claims PASS: generic Fp32 vs f4_fp_tower 1.09× / 1.06× at p < 2^31 (no regression; 182 rows field-for-field identical), 2.18× / 2.24× at 3·2^30 + 1 (Shoup lazy rows vs eager Barrett); Fp52 IFMA 2.57× Fp64 at 27·2^40 + 1; engine ns/muladd 0.48 (31-bit) … 0.72 (45-bit Fp52) … 2.0 (61-bit) … 8.5 (P-192) … 14.5 (P-224); D at v2 = 40/48/56, P-224 and torus P-192/P-256 equals the recorded small-prime D in every cell | 4 vCPU Xeon 2.10 GHz (AVX-512 IFMA), shared with another lane, single core, L0, 7 interleaved reps | [`research/f4_generic_field_20261015`](../research/f4_generic_field_20261015/README.md) |
| 2026-10-15 | [`20261015-ecc2k130-modal-rollout`](20261015-ecc2k130-modal-rollout/) | campaign-compatible σ-table kernel against the fused-control kernel in a five-pair RTX PRO 6000 panel, followed by a Modal DP32 rollout observation | matched medians 15.884369 vs 15.513653 billion scalar updates/s; paired median ratio 1.023930 (range 1.023803–1.024086), A/A max drift 0.099%, 300/300 replay per arm and identical DP corpora; new call 8011 reported 15.8931 billion iterations/s and uploaded points/checkpoint (descriptive live sample); no whole-campaign cost claim | RTX PRO 6000, same-device benchmark; Modal production call | [`ecc2k130/benchmarks/modal-sigma-table-live-20261015`](../ecc2k130/benchmarks/modal-sigma-table-live-20261015/) ([PDF](20261015-ecc2k130-modal-rollout/REPORT.pdf)) |
| 2026-10-15 | [`20261015-ic-frontier-campaign`](20261015-ic-frontier-campaign/) | one-target cold counts of every ECDLP method family on fixed ladders (8 Koblitz curves log2 r 11–39, 6 a=-3 prime curves 20–40 bits, 5 PKM curves), IC parameters selected on separate train targets, every arm priced across the AGENTS.md §5a band | 4,848 executions (3,178 verified, 54 exhausted shared-rank), 19/19 replay-all audits identical; no IC arm beats rho on any curve at any weight; compact orbit 3.8–15× signed-Frobenius rho (w=0), prime pair table 10.5→101.8× rho-neg (w=0.1, 20→40 bits); no IC exponent below rho's | Linux x86_64 cloud container, 4 vCPU, L0 counts only | [`research/ic_frontier_campaign_20261015`](../research/ic_frontier_campaign_20261015/) ([run report](../research/ic_frontier_campaign_20261015/reports/run-20261015T0709Z/report.pdf)) |
| 2026-10-15 | [`20261015-isogeny-p192-search`](20261015-isogeny-p192-search/) | PKM isogeny-tower auxiliary-curve search at the NIST P-192 prime by 2-Sylow halving (`pkm-aux-search`, `two_sylow_search.rs`): µs per curve draw, three arms (baseline: 3 sqrt per halving, halves tested by Legendre; fast-chi; fast: test = next level's `(p−3)/4` addition-chain exponentiation), families `z2xz8` (X₁(2,8)) and `z2xz2`, 7 × 65,536 draws interleaved; depth distribution over 2^28 / 2^25 draws against the pre-registered Haar model | `z2xz8` fast 10.06 µs/draw (min–max 9.78–10.19) vs baseline 30.83 (0.326×), fast-chi 12.48; `z2xz2` 13.89 vs 24.74 (0.561×); S1–S4 pass; P(b ≥ t) = 2^(3−t) consistent at every tested t; t = 48 derived 98,352 core-hours; ordinary curve with a point of order 2^38 found in 45.6 core-min; supersingular y² = x³ + x gives order 2^48/2^64 in one draw | one core (`taskset`), shared 4-core host with another lane, noisy | [study](../research/pkm_isogeny_tower_p192_20261015/README.md) |
| 2026-10-15 | [`20261015-binary-mitm-oracle-l8`](20261015-binary-mitm-oracle-l8/) | first binary-regime sub-$2^{2ℓ}$ decomposition oracle at $ℓ = 8$: group-law MITM pair table (all $P_i+P_j$, charged to the factor-base stage) vs Gaudry pairs-and-solve on a non-Koblitz curve $y^2+xy=x^3+zx+1$ over $F_{2^{25}}$, 256-point subspace base, 64 targets (48 natural + 16 planted) | median per-target 0.120–0.155 ms vs 11.7–42.8 ms (94×–277× across three runs; gate "≤ half" passed by 47×–138×), max 1,068 counted point-adds vs 32,896 quartic solves, 20 found / 44 refuted, 0 disagreements vs pairs-and-solve, all witnesses group-verified; table 32,896 sums, ~1 MiB, ~21 ms build — engineering, no exponent or vs_rho claim | arm64 macOS, shared, unpinned (L0 wall) | [`research/binary_mitm_oracle_l8_20261015`](../research/binary_mitm_oracle_l8_20261015/) ([PDF](20261015-binary-mitm-oracle-l8/REPORT.pdf)) |
| 2026-10-15 | [`20261015-fp-backend`](20261015-fp-backend/) | variable-time prime-field backends (`fp_backend::PrimeField`: `Fp32`, `Fp64`, `FpWide<N>`, `FpWide<4,true>`, Solinas `FpP192`) with lazy accumulators, against the f4_fp_tower u32 kernels (verbatim copies), `prime_fast::Fp64`, `ct_bignum` and `BigUint`; ns/op for mul, sqr, inv, sqrt, Legendre, batch inverse, F4 row update (10^4/10^5) and dot product at p31, p32, p61, p63, P-192, P-224, P-256, 200-bit | 39/39 pre-registered claims PASS: F4 dense row Fp32 vs f4_fp_tower 1.31× (p31, same arithmetic: no regression), 2.65× (p32); lazy vs eager row update 9.5× (p31), 4.0× (p61), 1.6–2.0× (192–256-bit); mul vs ct_bignum: FpP192 1.95× tp / 2.71× lat, Fp224 1.56× / 2.10×, P-256 1.26× / 1.48×; inverse 2.4 µs P-192, 2.6 µs P-224 (3.3× Fermat); sqrt P-224 14.4 µs (windowed TS 3.7× plain) | 4 vCPU Xeon 2.10 GHz, shared with another lane, single core, L0, 9 interleaved reps | [`research/fp_backend_20261015`](../research/fp_backend_20261015/README.md) |
| 2026-10-15 | [`20261015-d4-weighted-s5`](20261015-d4-weighted-s5/) | `C₄`, one `k = 4` decomposition over `F_{p⁴}` on 2-torsion curves (FGHR `Y`-line): the `D₄`-symmetrised `S₅` as four weighted unknowns `(σ₁, σ₂, σ₃, π)` (weights 2,2,2,1, weighted Macaulay degree 26) against C8's five-unknown form on the same targets, `p = 13…4093`, 102 targets, brute-force and meet-in-the-middle ground truth; plain `S₄` form quoted (over the 2.5 GB cap) | `C_w = 1.41–1.44·10⁹` `F_p` multiplications (flat in `p`), C8 `2.54–2.56·10¹⁰`: paired ×17.8–18.5 (min 7.7), ×844–863 below the quoted `1.213·10¹²` (projection 630×); lift-back ≤ 2·10⁻⁴ of a solve; 1 of 102 targets degenerate (unsolved by both arms); handover in E18's τ_T frame `2^{157.9}` → `2^{118.9}` (derived) — engineering, a constant | 4 vCPU Xeon, shared, 1 thread, L0 | [`research/d4_symmetrised_s5_20261015`](../research/d4_symmetrised_s5_20261015/) ([PDF](../research/d4_symmetrised_s5_20261015/REPORT.pdf)) |
| 2026-10-15 | [`20261015-conductor-gap-cm-orbits`](20261015-conductor-gap-cm-orbits/) | 44,000 orbit controls; 500 primary and 265 replication attempts verified; 145 exact same-crater solve comparisons | Primary floor/crater native CPU 0.980 [0.866, 1.111], descriptive L0 with endpoint-wave confounding; pinned construction: CM 5.464 ms, floor recurrence 6.857 ms; incomplete common price | 5 visible CPUs, 4-core quota; local CPU-0 orbit reservation; primary solves L0 | [study](../research/conductor_gap_cm_orbits_20261015/REPORT.md), [PDF](../research/conductor_gap_cm_orbits_20261015/Conductor_Gap_Native_Progress.pdf) |
| 2026-10-15 | [`20261015-factor-base-evaluation`](20261015-factor-base-evaluation/) | historical Sage/C stage diagnostic: four matched point factor bases, 48 prime-order curves, 16/20/24 bits; independent fixed-column relation rank | 24-bit rows/CPU s: low-x 1,352, coset 1,167, random 1,144, low digit weight 859; coset/random 1.020 (95% field-bootstrap 0.959–1.083); norm solver 90 rows/229.902 CPU s vs exact join 115/0.268; no full-DLP or rho ratio | Xeon Platinum 8573C, pinned CPU 0, no repository isolation/A/A receipt; historical Python/Sage timings, exploratory | [`study`](../research/factor_base_evaluation_20261015/README.md) ([combined run/results PDF](20261015-factor-base-evaluation/REPORT.pdf)) |
| 2026-10-15 | [`20261015-ic-improve2-01-genus3-linalg`](20261015-ic-improve2-01-genus3-linalg/) | genus-3 IC-2LP after cubic GHS: linear-algebra arms (large primes as columns + SGE + Wiedemann `lpsgewd`, BFS cycle basis, SGE, Wiedemann; tuned on training curves) against round-1 IC-2LP (DFS substitution + Lanczos on normal equations), paired on instance/target/walk, q = 2^10–2^20 (+2^21), 3 curves per size; F_q-mult equivalents | ADVANCES (constant, small exponent): whole q^1.380 [1.376, 1.384] vs q^1.398, Δ −0.018; ratio 0.653× [0.647, 0.660] at 2^20; LA 0.463× but LA exponent 1.70 vs 1.52 (TRADES); local-exponent trend still +0.020/bit, not 4/3; exploratory κ = 1.41: q^1.357, 0.638× at 2^21; A/A Δ 0.000 [−0.004, 0.004]; 474/474 logs verified | 4-core shared, load 4–14, single thread | [`research/ic_improve_20261015/01-genus3-linalg`](../research/ic_improve_20261015/01-genus3-linalg/README.md) |
| 2026-10-15 | [`20261015-cyclotomic-falsifier`](20261015-cyclotomic-falsifier/) | D4/A2 cyclotomic γ-weight base `C_w` (w = 1, 2, 3) on Koblitz n = 23 (a = 0, 1): exact 2-sum / 3-sum coverage and additive energy over all r targets against 1999 random Frobenius-stable bases of equal columns, compact-orbit-scan, the matched ONB base and a planted λ-progression control; ecbench end to end, cyclotomic vs compact-orbit-scan at equal columns vs rho-frob, 16 public targets × 2 rounds | yield: every n = 23 cyclotomic test inside the null (effects −0.49% … +0.65%, min p = 0.363, critical 0.00333; positive control p = 0.001 on all cells) — A2 yield clause survives, yield-neutral; cost (S, operations only, lower bounds): cyclotomic / compact 1.022 [1.021, 1.023] (K1, 30 cols), 1.122 [1.120, 1.125] (K0, 17 cols), 0.884 [0.544, 1.413] (K1, 1 col), 0.977 [0.818, 1.161] (K0, 3 cols); IC arms 2.7–30× rho-frob; 480/480 records verified, 320/320 replays identical | 4 vCPU shared container, L0, 1 thread | [`research/cyclotomic_falsifier_20261015`](../research/cyclotomic_falsifier_20261015/) ([PDF](../research/cyclotomic_falsifier_20261015/REPORT.pdf), [run report](../research/cyclotomic_falsifier_20261015/reports/run-20261015T0728Z/report.pdf)) |
| 2026-10-15 | [`20261015-ic-improve2-04-d4-2lp-fix`](20261015-ic-improve2-04-d4-2lp-fix/) | D₄ + 2LP regression fix, k = 4 IC on E(F_{p⁴}): first-dependency stop (`d4-ed`, ecbench base `yline-d4-ed`: square-core filter after every relation, Wiedemann once square) against the D₄ incumbent, paired over 27 held-out curves, p = 101–1601 | ADVANCES (constant): whole 0.979× [0.973, 0.986], relation 0.979×, LA 0.969×; exponent Δ −0.0008 [−0.0024, +0.0015] MATCHES; relations 0.977 × (cols + 1), the exact first-dependency bound; never worse on any curve (0.946–1.000); adaptive α arm 1.000 at every size; item-01 2LP re-measured 1.026× REGRESSES; ecbench ECBS1h08cd110d706f 0.990× [0.977, 0.998]; 189/189 logs verified | 4 vCPU shared (load 8–13), L0, operation counts only | [`research/ic_improve_20261015/04-d4-2lp-fix`](../research/ic_improve_20261015/04-d4-2lp-fix/README.md) |
| 2026-10-15 | [`20261015-pkm-isogeny-tower`](20261015-pkm-isogeny-tower/) | PKM's isogeny-tower factor base `prime-isogeny:t=T` in ecbench with its auxiliary-curve search charged to the factor-base phase (BSGS filter + Mestre order, all group operations on `E'` in GAE), against a plain base of equal size, the Kummer tower and rho with the negation map; five 20–28-bit curves with `v₂(p−1) = 12` and three 20–24-bit curves with `v₂(p−1) = 1` (P-192 shape); 8 targets × 2 rounds; search-cost sweep `t = 4…14`, 16 seeds | counted S, paired: isogeny ÷ plain 1.002 [0.979, 1.028] … 1.331 [1.321, 1.343], the excess = the search's share of S (0.8–25 %, set by the seed's 3–744 curves tried); isogeny ÷ Kummer 0.976–1.196; every IC arm 17–137× rho; curves tried ≈ 1.05·2^t (224 builds); derived P-192 search ≈ 2^74 GAE at t = 48 vs rho 2^95.8; 1,080/1,080 verified, 720/720 replays identical; lower bounds (prime natives unpriced) — accounting | 4 vCPU Xeon 2.10 GHz, shared, L0 (counts only) | [`research/pkm_isogeny_tower_ecbench_20261015`](../research/pkm_isogeny_tower_ecbench_20261015/) ([PDF](../research/pkm_isogeny_tower_ecbench_20261015/REPORT.pdf), [run report](../research/pkm_isogeny_tower_ecbench_20261015/reports/run-20261015T0758Z/report.pdf)) |
| 2026-10-14 | [`20261014-ic-improve-02-equivariant-oracle`](20261014-ic-improve-02-equivariant-oracle/) | G2 Frobenius-equivariant Macaulay pass as Koblitz decomposition oracle (barrel, m=2, ℓ=3) against incumbent `solve_boolean_system` (InheritedF4 deg 3) on the gauge-fixed system, 12 targets per n | TRADES (constant): whole-oracle CPU I/C 0.25× (n=5), 0.17× (n=7), 5.1× [4.85, 5.34] (n=11), 15.5× [15.1, 15.9] (n=13), 0/48 gate failures; plain non-equivariant fall-row augmentation already gives 11.6× at n=13, equivariance adds 1.34× [1.30, 1.37]; step-level gate fails (one linear consequence short, 37/37); not applicable to the production pipeline systems, where fall-row augmentation regresses 0.29–0.59× | 4-core shared, single thread, 4 GB cap, thread CPU time, L0 | [`research/ic_improve_20261014/02-equivariant-oracle`](../research/ic_improve_20261014/02-equivariant-oracle/README.md) |
| 2026-10-14 | [`20261014-ic-next10-09-equal-advice`](20261014-ic-next10-09-equal-advice/) | free-relation harvest from existing compact-orbit pair tables (E-3 census), Koblitz a=0 n=61; equal-advice audit of the online IC rows against Bernstein–Lange preprocessing rho, n=41/53/61, 64 unseen targets each | improvement over collecting every relation: 49 independent free relations at K=600, 8.2 % of the 599 needed (×1.09); full rank would need K≈2,050; audit: BL with equal or smaller advice is 53–317× faster online than IC, so the online rows are not IC improvements | 4 vCPU shared by 10 jobs, L0 | [`research/ic_next10_20261014/09-equal-advice`](../research/ic_next10_20261014/09-equal-advice/README.md) |
| 2026-10-14 | [`20261014-ic-next10-07-cubic-ghs-genus3`](20261014-ic-next10-07-cubic-ghs-genus3/) | genus-3 hyperelliptic IC after cubic GHS (m=3, r=5): double large primes against the full-factor-base incumbent, complete solves, q=2^8–2^15, 3 curves per size | exponent improvement: q^1.650 [1.639, 1.660] → q^1.300 [1.292, 1.308] (q^1.377 over 2^11–2^15), 24/24 + 18/18 solves verified; transfer built over F_{q^3} reaches q=2^15 (previous build q≤13); for reference the rho model is q^1.53 | 4 vCPU shared by 10 jobs, single-threaded Python, counted F_q-mult equivalents | [`research/ic_next10_20261014/07-cubic-ghs-genus3`](../research/ic_next10_20261014/07-cubic-ghs-genus3/README.md) |
| 2026-10-14 | [`20261014-ic-next10-06-equivariant-f4-m4`](20261014-ic-next10-06-equivariant-f4-m4/) | G2 equivariant Macaulay pass against full F₂ reduction (barrel system, l=3, degree 3); msolve F4 against the committed XL degree on m=4 / m=3 Weil-descent cells | equivariant pass completed, bit-identical at n=7–17, 44× / 58× / 73× CPU at n=11/13/17 (25–45× with assembly), n=31 in 31 s where the full matrix needs about 21 GB; solving degree 4 with F4 where XL reads 5 to ≥7 (1 to ≥3 degrees lower), modelled n=131 m=4 price +21/+112 → +7.6 bits before K; (4,5)/(4,6) blocked at 3 GB | 4 vCPU shared, single thread, 3 GB cap, L0 | [`research/ic_next10_20261014/06-equivariant-f4-m4`](../research/ic_next10_20261014/06-equivariant-f4-m4/README.md) |
| 2026-10-14 | [`20261014-ic-next10-03-pkm-degree`](20261014-ic-next10-03-pkm-degree/) | PKM Kummer-tower solving degree with msolve 0.6.5 (1 thread, 5 GB, 45 min) against committed f4_fp_tower, p₁ = 2013265921, m=2–4, N up to 24; XL degree and δ census | instrument: msolve runs m=4 N=20 to three productive degree-8 rounds within 5 GB, where f4_fp_tower needs >14 GB; matched f4_fp_tower on all 16 finished systems; degree result is a regression for the lead: m=4 plateau at 7 breaks (D ≥ 8), m=3 D ≥ 7 undecided; XL degree = N + 4 exactly for m=2 | 4 vCPU shared, single thread, 5 GB cap, L0 | [`research/ic_next10_20261014/03-pkm-degree`](../research/ic_next10_20261014/03-pkm-degree/README.md) |
| 2026-10-14 | [`20261014-ic-next10-01-fp4-ladder`](20261014-ic-next10-01-fp4-ladder/) | E(F_{p⁴}) k=4 IC ladder: D₄-symmetrised and double-large-prime arms against the plain S₄ incumbent; p=101–1033 (log₂ #E 26.6–40.1), 21 curves, h=4; ecbench session ECBS1hf49e5346dc2b | D₄/plain 0.0548 [0.048, 0.061] = 18.2× constant improvement, same exponent; double large primes: linear-algebra exponent 0.495 → 0.420 [0.405, 0.440], relation phase 0.238 → 0.333, whole solve 2.31× [2.10, 2.62] costlier at measured sizes; 84/84 IC and 672/672 rho logs verified, 12/12 replays identical; IC costs are lower bounds (oracle, C₄ charged) | 4 vCPU shared by 10 jobs, L0, operation counts only | [`research/ic_next10_20261014/01-fp4-ladder`](../research/ic_next10_20261014/01-fp4-ladder/README.md) |
| 2026-10-15 | [`20261015-ecdlp-speedups`](20261015-ecdlp-speedups/) | matched baseline/candidate whole-process A/B of the Koblitz compact-orbit shared-log DLP fast path at n=41 (timer hoist in `lift128`, sparse-canonical selector in the wide probe path, root-table Bloom on by default), 16 public synthetic targets × 3 interleaved reps; and the prime j=0 staged IC relation stage at 16 bits (orbit-index map hoisted out of the relation loop), 3 reps | engineering: orbit fast path whole-process median 60.9 s → 37.5 s (1.63×; targets stage 1.95×), bit-identical recovered scalars/relations on all reps; j=0 relation stage 13.99 s → 11.90 s (1.17× median, ~8% per trial), same planted scalar recovered and rho agreement; wall on a shared host without `isolated_bench`, stage diagnostics, not a frozen-suite end-to-end claim | Apple M4 Pro, 14 cores, shared, no isolation receipt | [`research/ecdlp_speedups_20261015`](../research/ecdlp_speedups_20261015/) ([run report PDF](20261015-ecdlp-speedups/run-report.pdf)) |
| 2026-10-15 | [`20261015-joux-vitse-k5-n1`](20261015-joux-vitse-k5-n1/) | Joux–Vitse `(n − 1)`-decomposition at `n = 5` on `E(F_{p⁵})`: cost of one trial (F4 with trace replay, every trial checked against meet in the middle) on a 12-rung ladder `p = 11…241` (2 curves × 32 trials + `500p` rate trials each), and complete DLPs at `p = 11` (2 seeds; a third stopped, one-point factor base) and `p = 31`, paired with rho on the same target; the committed `jv_quintic` plain test re-run on today's engine | trial `5.9–9.2·10⁹` `F_p` mult., flat (`p^{−0.12±0.05}`); trials per relation `≈ 25p` (rate·24p `0.96` at `p = 241`); complete DLPs IC / rho `4.5·10⁷`, `1.8·10⁸` (`p = 11`) and `6.8·10⁷` (`p = 31`), all answers verified; extrapolated crossover `q ≈ 2^{58.2}` (group `≈ 2^{291}`); `jv_quintic` `C″ = 1.104·10¹⁰` (was `3.0·10¹⁰`) | Claude Code cloud container, 4 vCPU Xeon @ 2.10 GHz, isolation none (counts are the metric) | [study](../research/joux_vitse_n1_20261015/README.md) · [run report](../research/joux_vitse_n1_20261015/reports/run-20261015T0518Z/) |
| 2026-10-14 | [`20261014-frobenius-orbit-ic-vs-rho`](20261014-frobenius-orbit-ic-vs-rho/) | Frobenius-orbit factor base (`compact-orbit-scan` + `mitm-frobenius-counted:m=2`) with `stride-renew` targets on eight public Koblitz curves (log2 r 11–39), every native priced by the new `*_full` methods (`src/cryptanalysis/ecbench/full_prices.json`), against rho-frob, rho-strong (both fully priced) and the subspace `rootfind-negfold` arm; 16 targets × 3 rounds per curve | counted S, paired: orbit ÷ rho-frob 2.96 [2.55, 3.24] (n = 13) … 18.2 [15.7, 21.6] (n = 41), never below 1 (n = 17 and n = 29 intervals reach 1); orbit ÷ rho-strong 0.41 at n = 13, 15.3 at n = 41; orbit ÷ negfold 0.51 → 0.065 (n = 13 → 23); `ecbench trend` slope of ln(IC ÷ rho-frob) 0.165 [0.117, 0.213] per ln r with ln n fitted (model 1/6); 2,816/2,816 records verified, 2,112/2,112 replays identical, no lower bounds; wall L0 descriptive — engineering, constant-only | 4 vCPU Xeon 2.80 GHz, shared, L0 | [`research/ecbench_frobenius_orbit_vs_rho_20261014`](../research/ecbench_frobenius_orbit_vs_rho_20261014/) ([PDF](../research/ecbench_frobenius_orbit_vs_rho_20261014/REPORT.pdf), [run report](../research/ecbench_frobenius_orbit_vs_rho_20261014/reports/run-20261014T1925Z/report.pdf)) |
| 2026-10-14 | [`20261014-ecc2k130-signed-sigma`](20261014-ecc2k130-signed-sigma/) | ECC2K-130 σ walk against signed steps `R ± σʲ(R)` (`SIGMA_SIGN`): RTX PRO 6000 A/A + A/B at the campaign knobs and 385,024 workers, 300-report replay and 64 planted `GF(2^41)` logs per walk; iteration constants on the device reference walk (n = 23, 41) and the emulator (n = 23–59, 108 cells) | `SIGMA_SIGN=2` (sign = parity of popcount(x ∧ σʲx)): rate A/B 0.9965 (A/A drift 0.10%), 14.731 → 14.678 B it/s; iterations 0.958–0.967 on the device walk at n = 41, 0.951–0.959 emulated at n = 37–59; derived GPU time per solve 0.961–0.970; 300/300 replays, 64/64 planted. `SIGMA_SIGN=1` (weight bit 4) rate-neutral, ≤ 1.6% iterations by the model. Best-of-two selection 13–16% fewer iterations but about +38% carry-less work (derived, not built). New walk, new corpus: not rolled out | 1× RTX PRO 6000 Blackwell (CUDA 13.3, Modal), no isolation receipt; Modal CPU containers for iteration counts | [`ecc2k130/BEST-OF-TWO.md`](../ecc2k130/BEST-OF-TWO.md), [`ecc2k130/benchmarks/best-of-two`](../ecc2k130/benchmarks/best-of-two/) ([report PDF](20261014-ecc2k130-signed-sigma/REPORT.pdf)) |
| 2026-10-14 | [`20261014-rho-walk-leads`](20261014-rho-walk-leads/) | four Pollard rho walk proposals on prime-field curves (N ≈ 2^32–2^40): best of x(P+R)/x(P−R) and best of four, lazy reduction before the DP check, walks sharing an index or a pair table, negation-map representative rule per point or per epoch; steps to a verified collision (paired trials, 1,000–2,000 per arm) and batched-affine step cost on a 1-limb field and P-256 at 8–1024 walks per inversion | best of P±R steps speedup 1.129 (1.081–1.184) under distinguished points, predicted 1.155; cost 1.215× a plain step on P-256 at 1024 walks per inversion (net about 0.95), 1.029–1.119× at 8–64 walks (net 1.03–1.12 predicted); best of four 1.463 steps, 2.43× cost; every ±R walk needs fruitless-cycle escape; lazy DP test 0.998, lazy table index 0.733; shared index 0.073 (lower bound), pair table 1.027; negation rule per point 1.330 vs fixed 1.368, per epoch 0.828 (worse than no negation map) | Modal CPU containers, 16 vCPU, shared, no isolation receipt (ns descriptive) | [`research/rho_walk_leads_20261014`](../research/rho_walk_leads_20261014/) ([report PDF](20261014-rho-walk-leads/REPORT.pdf)) |
| 2026-10-14 | [`20261014-fb-hyperparam-sweep`](20261014-fb-hyperparam-sweep/) | factor-base hyperparameter sweep, `m = 2` over `F_{2ⁿ}`, `n = 8–16`, `n' = 2–6`: coordinate / random / subfield bases × generic / Koblitz `b` (208 cells) — measured yield, `d_ff`, `D*`, per-attempt root-finding / brute-force / Macaulay time, derived cost model; prime `a = −3` 20/24/28-bit small-x IC (`m = 2, 3`) vs rho whole solves | all 208 cells pass every control (13,312/13,312 planted found, 53,248/53,248 oracle agreements, 0/832 calibration refutations, 0 censored `D*`); yield ≈ 0.5× the `|V|²/2ⁿ` heuristic (median); `d_ff` moves ≤ 1 across `n'` while mean `D*` moves up to 3; random bases raise `D*` vs coordinate in 31/90 matched pairs, Koblitz vs generic `D*` differs in 0/104; Koblitz × subfield yield capped at `2^{gcd(2n',n)}/2ⁿ`; root finding 3–3,900× cheaper per attempt than Macaulay to `D*`; derived IC totals 46–6,800× the rho reference; prime IC slower than rho at 24/28 bits, not at 20 bits for `m = 3`, FB ≤ 256 (wall, descriptive); 9/90 prime IC runs returned no solve | 4 vCPU Xeon 2.10 GHz, shared, L0, 1 thread | [`research/fb_hyperparam_sweep_20261014`](../research/fb_hyperparam_sweep_20261014/) ([results PDF](20261014-fb-hyperparam-sweep/REPORT.pdf), [run report](20261014-fb-hyperparam-sweep/run-report.pdf)) |
| 2026-10-14 | [`20261014-rootfind-stride-targets`](20261014-rootfind-stride-targets/) | target generation of the ecbench IC relation loop for complete `rootfind-negfold` m = 2 on public Koblitz E_0: r-adding walk against `stride` and `stride-renew` (new), n = 13 (r = 2003, 32 targets × 3 rounds) and n = 19 (r = 130873, 16 × 2–3); rho-strong, rho-frob and A/A on the same targets | counted S, paired: stride-renew ÷ walk 0.531 [0.506, 0.557] (n = 13, d = 5) and 0.835 [0.741, 0.943] (n = 19, d = 6, both lower bounds); d = 4 stride-renew ÷ rho-strong 0.770 [0.720, 0.824] at n = 13, but rho-frob S ≈ 1.9 is 6× below every IC arm there and IC stays 4.7× rho-strong at n = 19; 2,064/2,064 records verified and replayed; wall L0 descriptive — engineering, a constant | 4 vCPU Xeon 2.10 GHz, shared, L0 | [`research/ecbench_rootfind_speedup_20261014`](../research/ecbench_rootfind_speedup_20261014/) ([PDF](../research/ecbench_rootfind_speedup_20261014/REPORT.pdf)) |
| 2026-10-15 | [`20261015-ic-m4-wide-chain-vs-mitm`](20261015-ic-m4-wide-chain-vs-mitm/) | amendment 1 of the m ≥ 3 study: decomposition cost per relation (wall ns, one core) of the wide `u128` chained-S₃ solver (`wide_groebner_decompose`, ≤ 128 unknowns) against the pair-table MITM floor, binary Koblitz `K_a/F_{2^n}`, `m = 4`, `d = ⌈n/4⌉`, all seven cells n = 11…31 (34–94 unknowns); exactness against the floor | grows faster than the floor: slope 0.805 [0.717, 0.872] log₂ ns/relation per unit n on n = 11–23 vs floor 0.333 on the same cells (Δ [0.433, 0.504]); ÷ floor 5.5·10² (n = 11) → 3.1·10⁴ (n = 23), ≥ 1.2·10⁵ / ≥ 1.3·10⁵ at n = 29 / 31 (censored lower bounds); 70/70 finished verdicts exact | cloud container, 4 vCPU Xeon @ 2.1 GHz, L0 (shared, one grid) | [study](../research/ic_m3_algebraic_vs_mitm_20261014/README.md#amendment-1-m--4-with-the-wide-u128-solver), [run report](../research/ic_m3_algebraic_vs_mitm_20261014/reports/run-20261015T0024Z/README.md) |
| 2026-10-14 | [`20261014-secg-small-x-s3-cost`](20261014-secg-small-x-s3-cost/) | cost of deciding a target by a Semaev S₃ solve over a small-x factor base (one quadratic per base abscissa) against the pair-sum table lookup and against Pollard rho, on all 33 SECG curves (`secp112r1` to `secp521r1`, `sect113r1` to `sect571r1`); B = 1024 and 4096, 20 random subgroup targets per run, one thread; with the exact two-point yield `2B²/(n − 1)` of the base | S₃ per target at B = 4096: 5.4 ms `sect113r1`, 9.6 ms `sect163r2`, 42 ms `secp160r1`; table lookup 2 to 5 µs (S₃ is 2600 to 313 000 times dearer, no table); B + 1 relations by S₃ solves are 52 (`sect113r1`), 77 (`sect163r2`), 79 (`secp160r1`) bits slower than rho on the same machine, 52 to 280 bits over the 33 curves; the S₃ decision equals the table on every element of toy fields and in 66 runs; not a speedup | 4 vCPU shared container, single runs per curve and size, no isolation receipt | [`research/secg_small_x_20261014`](../research/secg_small_x_20261014/) ([report PDF](20261014-secg-small-x-s3-cost/REPORT.pdf)) |
| 2026-10-14 | [`20261014-greedy-factor-base-yield`](20261014-greedy-factor-base-yield/) | greedy coverage-driven factor base against uniformly random orbits of the same count, Koblitz `K₀/2¹³`, `K₀/2¹⁵`, `K₁/2¹⁷` (partial coverage) and `K₀/2⁹`, `K₁/2⁹`, `K₁/2¹⁵` (saturated); exhaustive subgroup targets, pair sums (`m = 2`), 20 seeds, production census; equal columns and equal points | expected trials at the best column count 4.46 vs 5.29 (1.18×) on `K₀/2¹³`, 3.00 vs 3.25 (1.08×) on `K₀/2¹⁵`, 16.35 vs 18.18 (1.11×) on `K₁/2¹⁷`; coverage ratio up to 1.181 [1.138, 1.230]; full-scan construction on `K₁/2¹⁷` 0.23 s at 4 columns, 1.5 s at 12 (about 85 ms of it subgroup enumeration, shared with the random control; the shipped sampler's 0.2 ms does not enumerate, so not comparable); the dense selector enumerates the subgroup and stops at `r ≤ 2²²`; a sampled selector runs past it and its gain shrinks with `r` (best ratio 1.090 at `r = 2¹⁶`, 1.046 at `2²¹`, 1.012 at `2²⁷·⁸`, 1.0000 at `2³⁹`), so this is not a cryptographic-size result | 4 vCPU Xeon 2.10 GHz, shared container, one run, no isolation receipt | [`research/greedy_factor_base_yield_20261014`](../research/greedy_factor_base_yield_20261014/) ([report PDF](20261014-greedy-factor-base-yield/REPORT.pdf)) |
| 2026-10-14 | [`20261014-ic-m3-algebraic-vs-mitm`](20261014-ic-m3-algebraic-vs-mitm/) | decomposition cost per relation (wall ns, one core) of inherited F4 (S₃ chain), F6-IC, CDCL+XOR SAT and unsplit/split S₄ hybrids against the pair-table MITM floor, binary Koblitz `K_a/F_{2^n}`, `d = ⌈n/m⌉`, `m = 3` (n = 13…31) and `m = 4` (n = 11…19 algebraic; ≥ 23 unsupported, 64-variable cap); exactness against the floor and exhaustive enumeration | no arm grows more slowly than the floor: slopes log₂ ns/relation per unit n, `m = 3` floor 0.207 [0.204, 0.211], f4-chain 0.534 (Δ [0.315, 0.338]), f6-ic 0.583 (Δ [0.366, 0.384]); `m = 4` floor 0.363, f4-chain 0.560 (Δ [0.342, 0.453]); cheapest arm ÷ floor 3.0·10² (n = 13) → 3.8·10⁴ (n = 31); SAT and split hybrid censored (undetermined), lower bounds 10⁶–10⁷× floor | cloud container, 4 vCPU Xeon @ 2.1 GHz, L0 (shared, two grids concurrent) | [study](../research/ic_m3_algebraic_vs_mitm_20261014/README.md), [run report](../research/ic_m3_algebraic_vs_mitm_20261014/reports/run-20261014T1854Z/README.md) |
| 2026-10-14 | [`20261014-ecbench-rho-optimized`](20261014-ecbench-rho-optimized/) | standing `rho.signed_frobenius_strong` canonicalization against its trajectory-identical legacy path; 48 public workloads on six registered Koblitz curves, 240 measured pairs, plus a frozen n=61 complete-solve Callgrind census | optimized/same-binary legacy 0.802155 `callgrind.Ir` (1,600,543,701 / 1,995,304,985; 19.785% fewer), clearing the 0.85 gate; optimized/pre-change 0.804582; GAE 1.0000 [1.0000, 1.0000], 720/720 measured replays identical; native 0.9586 wall median is L0 descriptive only, not a result | virtual AMD EPYC 9V74, Linux x86_64, `ECBENV2h217559836c7c`; PSI unavailable, zero L2 pairs; Valgrind 3.19.0 deterministic instruction result | [`research/ecbench_rho_optimized_20261014`](../research/ecbench_rho_optimized_20261014/) ([result PDF](20261014-ecbench-rho-optimized/result-report.pdf), [run PDF](20261014-ecbench-rho-optimized/run-report.pdf)) |
| 2026-10-13 | [`20261013-ecc-arithmetic-modal`](20261013-ecc-arithmetic-modal/) | Two source-bound x86-64 public binary-field multiply panels, each with 24 AB/BA pairs per field and 500,000 products per arm; 34 tests per run and all 384 arm rows checked | GF(2^131) median baseline/candidate milliseconds: 36.079/33.580 in run 1 and 28.825/27.043 in run 2; absolute times shifted substantially between workers and the unchanged four-limb control was biased; descriptive only, no qualified speedup | Modal Linux/gVisor x86-64, 2 vCPUs requested, CPU model unknown, no isolation receipt | [`research/ecc_arithmetic_20261013`](../research/ecc_arithmetic_20261013/) ([Modal report PDF](20261013-ecc-arithmetic-modal/REPORT.pdf), [raw rows](../research/ecc_arithmetic_20261013/modal_paired.csv)) |
| 2026-10-13 | [`20261013-ecc-arithmetic`](20261013-ecc-arithmetic/) | Paired public `F2mElement::mul` for GF(2^113/131/163/233), 24 AB/BA rounds and 500,000 products per arm/round; 17 focused tests passed | GF(2^131) baseline 27,826,500–932,235,083 ns, candidate 16,801,958–694,301,375 ns per 500,000; wall comparison rejected for host contention; no speedup claimed | Apple M4 Pro, macOS 26.6, shared L0, load over 100 | [`research/ecc_arithmetic_20261013`](../research/ecc_arithmetic_20261013/) and [run report](../research/ecc_arithmetic_20261013/reports/run-20261013T1837Z/report.md) |
| 2026-10-14 | [`20261014-rootfinding-buffers`](20261014-rootfinding-buffers/) | Prime synchronized lane collector reuses request, native left/right, and output vectors; baseline-candidate-baseline on eight public targets with serial-8, batch-8, rho and rho A/A arms | 384/384 verified sealed executions, 288/288 identical measured replays, zero deterministic differences across 128 candidate/baseline pairs; batch-8 relation-phase wall ratio 0.937 (0.786–1.122) and whole-solve 0.993 (0.803–1.251), L0 descriptive; no resolved wall gain and native costs remain unpriced | macOS arm64, shared, L0 | [`research/ecbench_rootfinding_alloc_20261014`](../research/ecbench_rootfinding_alloc_20261014/) ([PDF](20261014-rootfinding-buffers/REPORT.pdf)) |
| 2026-10-15 | [`20261015-gaudry-k4-d4-char2`](20261015-gaudry-k4-d4-char2/) | one `k = 4` D₄ decomposition over `F_{(2^m)^4}` (`C₄`, `F_q` multiplications; plain, weighted and Frobenius-reduced forms) and end-to-end ecbench `S` against rho at `m = 6–14` (sessions `ECBS1h03a1d62aba88`, `ECBS1h4d63e1551dc1`, `ECBS1hb9229e3a0f30`) | Frobenius form `C₄` **1.98·10⁵**, **481×** below plain (479–483) at `m = 8`; `S` Frobenius ÷ plain 0.0057 at `m = 6`; IC ÷ rho theory 5,080 (`m = 6`) → **6.06** (`m = 14`); fitted slope −0.248, crossover extrapolated `2^{68.1}` — engineering, no crossover measured | 4 vCPU Xeon 2.10 GHz, one core reserved; deterministic counts, wall L1 | [`research/gaudry_quartic_d4_char2_20261015`](../research/gaudry_quartic_d4_char2_20261015/) ([report](../research/gaudry_quartic_d4_char2_20261015/REPORT.pdf)) |
| 2026-10-14 | [`20261014-gaudry-k4-d4-cost`](20261014-gaudry-k4-d4-cost/) | `C₄`, one `k = 4` decomposition over `F_{p⁴}` with FGHR's `D₄` oracle: new options (weighted grading `σ₄ = π²` at weighted Macaulay degree 26, eigen step along the chains of `π`, sparsest pivots, shape replay with top-up) against the committed oracle, `p = 29…4049`, exact against meet in the middle; then end to end in ecbench on `E(F_{29⁴})`, two targets, paired with the committed oracle and rho | `C₄` `2.55·10¹⁰` → **`6.89·10⁷`** `F_p` multiplications at `p = 269` (369.8×, 367.9–371.6; 311–430× across `p`), of which 26.4× is pivot choice and 10.95× the weighted form at equal linear algebra; 648/648 solves exact; ecbench `S` 6.57·10⁸ → 1.65·10⁶ and 7.23·10⁸ → 1.78·10⁶ (398×, 406×), identical trials; IC still 1.39·10⁶× rho; §11.16 model crossover `2^{135}` → `2^{103}` (`h = 2`, extrapolated) — engineering, a constant | 4 vCPU Xeon 2.10 GHz; ecbench one reserved core, IC runs L1, rho L2; ladder 3 threads, shared | [`research/gaudry_quartic_d4_cost_20261014`](../research/gaudry_quartic_d4_cost_20261014/) ([report](../research/gaudry_quartic_d4_cost_20261014/REPORT.pdf), [ladder run](../research/gaudry_quartic_d4_cost_20261014/reports/run-20261014T2008Z/report.pdf), [session run](../research/gaudry_quartic_d4_cost_20261014/reports/run-20261014T2007Z/report.pdf)) |
| 2026-10-13 | [`20261013-gaudry-k4-ecbench`](20261013-gaudry-k4-ecbench/) | Gaudry's `k = 4` index calculus end to end in ecbench on `E(F_{29⁴})` (`#E = 16 · 44,263`, rational 2-torsion): `ic.pipeline` with FGHR's Y-line base and the `D₄` oracle, every phase charged in counted `F_p` multiplications, against rho with the negation map; one target, audited | IC `S = 7.17·10⁸` against rho's 1.065: **6.7·10⁸× rho**, within 2× of §11.16's model; 633 trials, 8 relations, relations ≈ 100 % of `S`; all runs verified, 3/3 replays identical — engineering, the method priced end to end at a size where it loses | 4 vCPU Xeon 2.10 GHz, one reserved core (`--cpus auto`), IC run L1, rho L2 | [`research/gaudry_quartic_d4_ecbench_20261013`](../research/gaudry_quartic_d4_ecbench_20261013/) |
| 2026-10-14 | [`20261014-rootfinding-lanes-coverage`](20261014-rootfinding-lanes-coverage/) | 4/8/16 synchronized serial/batch prime relation collection; B40–64 train/holdout; B48 fixed-stride coverage against exact uniform subgroup occupancy, matched rho and A/A; fresh-target equal-prefix component control | 1,088/1,088 verified sealed ecbench executions and 816/816 identical measured replays; 72/72 exact lane pairs at equal counted GAE; train B48 selection did not resolve a holdout winner (B56/B48 0.979, interval 0.919–1.038); fresh equal-prefix stride-23/stride-1 rank difference at 4,096 probes 2.750 rows per target (1.000–4.625), rank-per-lower-bound-GAE ratio 1.095 (1.032–1.176), attenuating by 8,192; field operations missing from sealed records, costs lower-bound, wall L0 | macOS arm64, shared, L0 | [`research/ecbench_rootfinding_lanes_20261013`](../research/ecbench_rootfinding_lanes_20261013/) ([combined PDF](../research/ecbench_rootfinding_lanes_20261013/REPORT.pdf), [fresh-prefix PDF](../research/ecbench_rootfinding_lanes_20261013/FIXED_PREFIX_FRESH.pdf)) |
| 2026-10-14 | [`20261014-paper-figures`](20261014-paper-figures/) | figures of the ECC2K-130 Blackwell paper, Draft 8 (no new measurement): history, ledger, speedup breakdown, kernel diagrams, roofline, cycle rules, per-GPU, CPU per-ISA, instruction timeline, upper bounds, time to a solve against fleet size | RTX PRO 6000 sigma-walk 14.64 (audited) / 15.88 billion iterations/s, about 229x the 2010 GTX 295 card; ledger 17.2x split representation 6.3x, geometry 1.5x, layout 1.3x, `clmad` 1.2x, unattributed 1.16x; derived ceiling about 24-26 for any one-addition walk on one card; expected solve 4.3 RTX PRO 6000-years (5 cards about a year, 1,000 cards about 3.2 days with the cutoff-32 delay); P-256 about 6e21 card-years | values as recorded in the paper's evidence records | [`paper/ecc2k130`](../paper/ecc2k130/) ([figures PDF](20261014-paper-figures/figures.pdf)) |
| 2026-10-13 | [`20261013-prime-rootfinding-batchtable`](20261013-prime-rootfinding-batchtable/) | ecbench cold one-target prime two-summand table built with scalar versus batched inversions at 64 abscissae, eight fresh public targets, matched rho and A/A | 24/24 verified measured per arm; 32/32 exact paired outputs and counted phases including warmups; both 18,633.042 mean cold GAE (batch/scalar 1.000); source-derived table inversions 4,096 versus 64, mean setup wall 243.226 versus 128.380 µs (L0 descriptive); 96/96 identical measured replays; batch/rho counted ratio 16.229, native work unpriced | macOS arm64, shared, L0 | [`research/ecbench_rootfinding_batchtable_20261013`](../research/ecbench_rootfinding_batchtable_20261013/) ([run report](../research/ecbench_rootfinding_batchtable_20261013/reports/run-20261013T1738Z/report.pdf), [results report](../research/ecbench_rootfinding_batchtable_20261013/report.pdf)) |
| 2026-10-13 | [`20261013-prime-rootfinding-arity`](20261013-prime-rootfinding-arity/) | ecbench cold one-target prime pair-table arity two versus three summands at 64 abscissae, eight fresh public targets, matched rho and A/A | 24/24 verified measured per pair-table arm; m3/m2 counted-GAE ratio 1.431345 (95% target-cluster interval 1.224624–1.716117), 96/96 identical measured replays; auxiliary rootfind arm had 32 setup errors from a stale binary; m2/rho counted ratio 20.029, native work unpriced, wall not admitted | macOS arm64, shared, L0 | [`research/ecbench_rootfinding_arity_20261013`](../research/ecbench_rootfinding_arity_20261013/) ([run report](../research/ecbench_rootfinding_arity_20261013/reports/run-20261013T1706Z/report.pdf), [results report](../research/ecbench_rootfinding_arity_20261013/report.pdf)) |
| 2026-10-13 | [`20261013-rootfinding-pair-size`](20261013-rootfinding-pair-size/) | ecbench cold one-target two-summand prime pair-table IC with 32 versus 64 abscissae, paired on eight fresh public targets, matched rho and A/A | 24/24 verified measured per arm; B64/B32 counted-GAE ratio 0.830225 (95% target-cluster interval 0.697026–0.961546), 96/96 identical measured replays; prime native work unpriced, wall not admitted; B64/rho counted ratio 18.873 | macOS arm64, 14 logical CPUs, shared, L0 | [`research/ecbench_rootfinding_tuning_20261013`](../research/ecbench_rootfinding_tuning_20261013/) ([run report](../research/ecbench_rootfinding_tuning_20261013/reports/run-20261013T1630Z/report.pdf), [results report](../research/ecbench_rootfinding_tuning_20261013/report.pdf)) |
| 2026-10-13 | [`20261013-gaudry-quartic-solve-speed`](20261013-gaudry-quartic-solve-speed/) | the `k = 4` Macaulay solve of Gaudry's index calculus over `F_{p⁴}` (`gaudry_quartic`), before/after commit `029309579`: generic planted systems `d = 4, 5, 6` at `p = 269`, interleaved, 12 solves per arm and degree; the `S₅` solve (`d = 8`) after | median whole solve 1.9× / 4.1× / 6.4× faster at `d = 4 / 5 / 6` (37.4 s → 5.9 s at `d = 6`); `S₅` 164–203 s a solve (about 30 min before); every count and solution identical, `C₄ = 1.2269·10¹²` unchanged — engineering, no exponent or counted cost moved | 4 vCPU Xeon 2.10 GHz (AVX-512), shared, otherwise idle, 4 threads | [`research/gaudry_quartic_speed_20261013`](../research/gaudry_quartic_speed_20261013/), [`research/gaudry_quartic_replay_20261013`](../research/gaudry_quartic_replay_20261013/) |
| 2026-10-13 | [`20261013-ic-rootfind-ecbench`](20261013-ic-rootfind-ecbench/) | index calculus end to end in ecbench with the root-finding oracle (`rootfind-mitm`) against the inherited-F4 Gröbner oracle, the `mitm` table oracle and rho: binary `E_0` over `F_{2^n}`, `n = 13…37`; prime curves of 20–28 bits with PKM's Kummer tower base | whole IC solve with the root-finder 350× faster in wall than with F4 at `n = 13` (admitted), about 10,000× at `n = 23` (descriptive); IC still 2.9–25,116× the strong rho in `S` (binary) and 29–141× rho (prime), gap widening; all runs verified, every replay audit OK | 4 vCPU Xeon 2.10 GHz, reserved core (`ecbench --cpus auto`), L2 for most runs | [`research/pdp_root_finder_ecbench_20261013`](../research/pdp_root_finder_ecbench_20261013/), [`research/pkm_tower_ecbench_20261013`](../research/pkm_tower_ecbench_20261013/) |
| 2026-10-12 | [`20261012-rootfinding-decomposition`](20261012-rootfinding-decomposition/) | ecbench cold one-target direct-subtraction versus pair-table IC pipelines and matched rho on a 20-bit prime and 17-bit Koblitz subgroup; source audit of the supplied manuscript | 24 verified measured runs per arm; pair-table/subtraction counted-$S$ quotient 0.018861 (95% cluster interval 0.018547–0.019242) prime, bounded by unpriced native work; 0.057047 (0.041159–0.092069) Koblitz, fully priced in ecbench.gae; matched rho has smaller counted $S$ on both curves | macOS arm64, shared, L0 wall | [`research/ecbench_rootfinding_assessment_20261012`](../research/ecbench_rootfinding_assessment_20261012/) ([run report](../research/ecbench_rootfinding_assessment_20261012/run_report.pdf), [results report](../research/ecbench_rootfinding_assessment_20261012/report.pdf)) |
| 2026-10-12 | [`20261012-pdp-root-finder`](20261012-pdp-root-finder/) | root-finding PDP oracles (2-sum table `rf-mitm`/`mitm3`/`mitm4`, pairs-and-solve by the group law `rf-pairs`/`pairs3`, `subtract2`) against PS-0's `decompose`, PS-2's row kernel and the F4 references: binary PS-0 rungs `ℓ = 8…14` and the (23, 8) cell, prime Kummer towers at `p₁` (`m = 2, 3, 4`); counted field operations and reserved-core wall | binary, per refuted target: `rf-mitm` 3.1 µs → 482 µs at `ℓ = 8 → 14` against PS-0's 9.3 ms → 55.5 s (3,007× → 115,160×) and PS-2's 276 µs → 757 ms (89× → 1,572×); `5|F| − 3` multiplications and `2|F|` lookups a target, 1.000 ± 0.027 bits per rung (the pair-table floor, 2^{2ℓ}-key table); prime `m = 3, N = 18`: 197 multiplications against F4's `8.99·10¹³` multiply-adds (`4.6·10¹¹`), `mitm3` 306.5 µs per full scan at `t = 13`; exactness: all digests equal, 707/707 brute-force agreements; every slope at its generic floor — engineering, no exponent moved | 4 vCPU Xeon 2.10 GHz, CPU 3 reserved (`tools/isolated_bench.py`), 5 rounds A/A + ABAB, 7 of 177 runs contended and excluded | [`research/pdp_root_finder_20261012`](../research/pdp_root_finder_20261012/) (README, REPORT.pdf), [run-20261012T2135Z](../research/pdp_root_finder_20261012/reports/run-20261012T2135Z/) |
| 2026-10-12 | [`20261012-conductor-gap-counts`](20261012-conductor-gap-counts/) | native MITM-based IC and negation rho on two fixed CM pairs; operation counts only | IC floor/crater counted-S ratios: 0.975242 at ell = 8209 (99% 0.603463–1.450934), 1.127134 at ell = 131101 (99% 0.922471–1.341694); 192 verified records, 96 exact measured replays; no full-cost or wall advantage | Xeon Platinum 8573C, shared, L0 | [`study and reports`](../research/ecbench_conductor_gap_20261012/) |
| 2026-10-11 | [`20261011-lit2026-w11-generic-engineering`](20261011-lit2026-w11-generic-engineering/) | lit2026 W11: `bsgs_fast` step kernels (chain, paired, co-Z) in counted field operations per visited point and full-group wall time; binary x-only isogeny evaluators in the torsion walk; k = 2 cubical-ladder Tate pairing; challenge-ladder rho diagnostics (row added 2026-10-17: the entry's copies landed in the 2026-10-12 integration without a row) | BSGS chain→paired: 16.75→3.71 M-equivalents per visited point; original/paired wall ratios 1.145–1.670 on the measured ladder; end-to-end binary class walk: no-change; external comparison: not run (the study predates AGENTS.md §15 and names no external tool) | Shared Apple M4 Pro, 14 cores; L0; load 72–155 | [research/lit2026_w11_generic_engineering_20261011](../research/lit2026_w11_generic_engineering_20261011/README.md) ([PDF](../research/lit2026_w11_generic_engineering_20261011/reports/run-20261011T2049Z/report.pdf)) |
| 2026-10-15 | [`20261015-ic-improve3-01-genus3-relations`](20261015-ic-improve3-01-genus3-relations/) | genus-3 IC after cubic GHS, relation phase: R1 = one-inversion Cantor addition + Stickelberger split pre-filter + root finding reusing x^((q−1)/2) mod u (identical walk and relations, shadow-verified every trial); R2 = R1 + κ re-tuned on training (κ = 1.306·0.9102^(log2 q − 20)); each against round-2 item 06's `sched:lpsgebw2`, paired on instance/target/walk, held-out curves 0–4, q = 2^12–2^22 (group order widened to u128); F_q-mult equivalents | R1 TRADES: relation phase 0.471×, whole 0.635× at 2^22, fitted exponent Δ +0.015 (gain largest at small q), local exponent 21–22 1.376 vs 1.409. R2 ADVANCES (constant): 0.617× at 2^22, exponent Δ +0.0008 [−0.0002, +0.0020] (MATCHES). Diagnosis: trials ∝ q^1.258 at fixed κ (below 4/3), cost per trial ≈ 229 + 22·log2 q; the old 1.43 relation exponent came from the κ schedule, which falls because linear algebra grows faster than q^{4/3}. A/A Δ +0.0008; gate 0 38/38; 192/192 logs verified | 4-core host, ≤ 2 single-threaded jobs | [`research/ic_improve3_20261015/01-genus3-relations`](../research/ic_improve3_20261015/01-genus3-relations/README.md) |
| 2026-10-15 | [`20261015-ic-improve3-02-harvest-gate`](20261015-ic-improve3-02-harvest-gate/) | root-rank gate for the Koblitz Gröbner linear-row harvest: new default `root,gpv=0.9607,rank=331` against round-2 item 05's gpv gate, trained t=0..11 on 12 cells, held-out t=2000.. (248 rows); `KIC_LINEAR_HARVEST=gpv` and `=0` restore the old behaviour, counter-identical | ADVANCES (constant), no cell regresses: old/new gate CPU (29,15) m2 1.41× [1.32, 1.52], (37,19) m2 1.89×, (31,16) m2 1.18×, (23,8) m3 1.05×, (31,10) m3 1.04×; production call 1.06–1.30× where it adds firing; end to end (verified logs) 1.20× at (29,15), 1.14× at (31,16); 0/248 root-set failures; lib unit tests 248/248 | 4-core shared, single thread, thread CPU, 6 GB cap | [`research/ic_improve3_20261015/02-harvest-gate`](../research/ic_improve3_20261015/02-harvest-gate/README.md) |
| 2026-10-15 | [`20261015-ic-improve2-06-genus3-kappa-bw`](20261015-ic-improve2-06-genus3-kappa-bw/) | genus-3 IC after cubic GHS: frozen κ schedule κ(q) = 1.739·0.9225^(log2 q − 20) (with cx(q)), block Wiedemann (2,1) and both, each against round-2 item 01's `lpsgewd` κ = 2 cx 8, paired on instance/target/walk; trained on curves 5–7, held-out curves 0–4, q = 2^12–2^21; F_q-mult equivalents | Block Wiedemann ADVANCES: Δ exponent −0.008, 0.945× at 2^21, LA 0.889× (mat-vecs 1.50N vs 2.00N). Schedule TRADES: 0.968× at 2^21, ≤ 1 at every size, fitted exponent Δ +0.028 (gain largest at small q), local-exponent trend −0.002/bit vs +0.008/bit, local exponent 20–21 1.395 vs 1.423. Combination TRADES: 0.929× at 2^21, 0.605× round-1 IC-2LP; A/A Δ −0.0004 [−0.0028, +0.0021]; 280/280 logs verified | 4-core host, ≤ 3 single-threaded jobs | [`research/ic_improve_20261015/06-genus3-kappa-bw`](../research/ic_improve_20261015/06-genus3-kappa-bw/README.md) |
| 2026-10-15 | [`20261015-ic-improve2-05-linear-harvest`](20261015-ic-improve2-05-linear-harvest/) | Koblitz IC Gröbner oracle (InheritedF4): harvest the root basis's multi-variable linear rows (discarded by `decisive_rows`) into linear elimination, gated on gens/var < 0.9607 (trained, frozen); paired against the incumbent on 9 pipeline cells, 96 held-out targets, A/A; end-to-end m=2 at (19,10), (23,12); now default on (`KIC_LINEAR_HARVEST=0` opts out) | ADVANCES where it fires: I/G 1.075 [1.023, 1.125] (19,7) m3, 1.073 [1.028, 1.119] (17,9) m2, 1.166 [1.092, 1.246] (23,12) m2; MATCHES elsewhere (identical counters); no cell regresses; every-node harvest 0.30–0.83× (regresses); 0/96 root-set failures; opt-out matches committed incumbent counters 60/60; e2e 12/12 logs verified, reductions −15%/−25%, CPU 1.065×/0.992×; unit tests 248/248 pass | 4 vCPU shared, single thread, thread CPU, load 5–12 | [`research/ic_improve_20261015/05-linear-harvest`](../research/ic_improve_20261015/05-linear-harvest/README.md) |
| 2026-10-15 | [`20261015-ic-improve2-03-fallrow-gate`](20261015-ic-improve2-03-fallrow-gate/) | gated fall-row augmentation in the Koblitz Gröbner decomposition oracle against incumbent `InheritedF4` d3, paired thread CPU; 9 pipeline cells, barrel n=5–13, end-to-end (17,6) and (19,7) | gate (generators per variable ≥ 2.158) fires only on overdetermined barrel systems: I/G 1.83× [1.74, 1.94] n=9, 4.42× [4.25, 4.60] n=11, 11.9× [11.5, 12.4] n=13; all 9 pipeline cells MATCH (no firing), always-augment regresses there 0.23–0.91×; end-to-end identical relations and logs; ADVANCES (constant), production no-op; opt-in `KIC_FALLROW_GATE=1`; 0/202 root-set failures | 4-core shared, single thread, nice, load 5–7 | [`research/ic_improve_20261015/03-fallrow-gate`](../research/ic_improve_20261015/03-fallrow-gate/README.md) |
| 2026-10-15 | [`20261015-ic-improve2-02-freerel-production`](20261015-ic-improve2-02-freerel-production/) | free relations (root-table self-collisions as homogeneous rows) in the production compact-orbit Koblitz IC (`koblitz_orbit_dlp_fast_online`), K tuned per arm on training seeds, held-out test n=41/53/61; now on by default (`KIC_FREE_RELATIONS=0` opts out) | ADVANCES (constant): tuned vs tuned counted 0.960× [0.946, 0.976] pooled (n=41 0.949, n=53 0.954, n=61 0.962), wall 0.941× [0.922, 0.961]; same-K pooled 0.963–0.970×; incumbent K retune alone at n=41 0.46× (K 255→100); opt-out A/A 24/24 byte-identical; 360/360 runs verified; 2-torsion census adds 0 relations | 4-core shared, nice, 1 thread, 3 GiB cap, load 3–10 | [`research/ic_improve_20261015/02-freerel-production`](../research/ic_improve_20261015/02-freerel-production/README.md) |
| 2026-10-14 | [`20261014-ic-improve-03-tracezero-freerel`](20261014-ic-improve-03-tracezero-freerel/) | trace-zero pre-filter and free relations on the compact-orbit Koblitz IC incumbent (`koblitz_orbit_dlp_fast_online`), n41 K255, n53 K220, n61 K500; 44 paired replicates, 8 verified targets each, A/A exact | free relations ADVANCES (constant): complete solve 0.957× [0.944, 0.970] counted (S3 root solves), wall 0.948× [0.908, 0.989]; rank stage 0.36× / 0.94× / 0.94× (free rank 161 / 4 / 25); trace filter vacuous on odd-order targets (0 of 29,624 rejections), 1.00003× counted (regresses by 3.4e-5) | 4-core shared, nice, 1 thread, 3 GB cap, L0 | [`research/ic_improve_20261014/03-tracezero-freerel`](../research/ic_improve_20261014/03-tracezero-freerel/README.md) |
| 2026-10-14 | [`20261014-ic-improve-01-d4-2lp`](20261014-ic-improve-01-d4-2lp/) | k = 4 IC on E(F_{p⁴}): D₄ Y-line + double large primes (tuned on 14 training curves, frozen α = 0.95) against the D₄ incumbent, paired on 24 held-out curves p = 101–1301; GAE counts, each trial charged C₄(D₄) = 2.54·10¹⁰ F_p mults | whole cost 1.025× [1.016, 1.037] (REGRESSES; exponent +0.0055 [+0.0036, +0.0078]); relation phase 1.025×; LA 0.827× [0.802, 0.853] (ADVANCES, constant); untuned Gaudry-α 2LP 2.36× [2.04, 2.70]; fitted handover ≈ 2^128.9 (extrapolated); ecbench ECBS1hb2883a84d770 1.0108 [1.001, 1.026], 36/36 verified, 12 replays | 4 vCPU shared, L0, operation counts | [`research/ic_improve_20261014/01-d4-2lp`](../research/ic_improve_20261014/01-d4-2lp/) |
| 2026-10-14 | [`20261014-ic-improve-04-genus3-2lp`](20261014-ic-improve-04-genus3-2lp/) | genus-3 hyperelliptic IC after the cubic GHS transfer (split arm): double large primes against the full-factor-base incumbent, Rust port, paired on instance/target/seed, q = 2^10–2^20, 3 curves per size; F_q-mult-equivalent counted cost | ADVANCES (exponent and constant): IC-2LP q^1.385 [1.379, 1.391] vs incumbent q^1.910 [1.904, 1.913] over 2^10–2^18 (Δ −0.525 [−0.529, −0.521]); paired ratio 0.620 at 2^10 → 0.036 [0.035, 0.036] at 2^18; tuned 1LP q^1.446; IC-2LP local exponent rises to 1.46 at 2^20 (linear algebra q^1.52), not 4/3; port reproduces item 7 Python on 42/42 solves | 4-core shared, single thread, 3 GB cap, counted unit | [`research/ic_improve_20261014/04-genus3-2lp`](../research/ic_improve_20261014/04-genus3-2lp/README.md) |
| 2026-10-11 | [`20261011-groebner-vs-msolve-singular-polybori`](20261011-groebner-vs-msolve-singular-polybori/) | `f4_fp` and the inherited-F4 / F6-IC decomposition oracle against msolve 0.6.5, Singular 4.3.2 and PolyBoRi on identical exported systems (Magma scripts included, not run) | F_p: same reduced basis as Singular on 13/13 systems; msolve 1-thread 12–24× faster than ours on square generic systems (quad_n9: 246 ms vs 5 693 ms), level on overdetermined ones. Boolean n = 17, 8 targets: ours decides in 7–24 ms per target, msolve 42.7–46.5 s and PolyBoRi 40.4–52.3 s for the full basis, Singular > 120 s; verdicts agree | 4 vCPU Xeon 2.10 GHz, shared, L0 | [`research/gb_cas_comparison_20261011`](../research/gb_cas_comparison_20261011/) (PR #1675), run-20261011T1806Z |
| 2026-10-11 | [`20261011-inherited-f4-eager-rewrite`](20261011-inherited-f4-eager-rewrite/) | inherited F4 eager rewrite of kept rows against lazy rows (`KIC_F4_EAGER=0`), same binary, `f6_ic_probe` | lazy/eager median ratio: K₀/2²³ dim 8 inherited F4 1.40, F6-IC 1.62; K₀/2³¹ dim 9 1.48 and 1.53; counters and verdicts identical | 4 vCPU Xeon 2.10 GHz, shared, L0 | [`research/inherited_f4_eager_rewrite_20261011`](../research/inherited_f4_eager_rewrite_20261011/) (PR #1671), run-20261011T1657Z |
| 2026-10-22 | [`20261022-ecbench-harness-overhead`](20261022-ecbench-harness-overhead/) | ecbench harness overhead: `docs/curves/registry.json` (4.7 MB) parsed once per process instead of on every registry lookup, and `GenericOutcome::count` allocating a counter key only on first use; old binary (main 412b60289) vs this change, `smoke-prime-20` (every method, 20-bit prime-order curve) and `generic-32` (rho, BSGS, kangaroo, 32-bit), 3 alternated sessions per binary; one binary per change for attribution | timed solve window 0.03–0.07× at 20 bits (≈4 ms of old-binary overhead inside a 0.3 ms solve) and 0.64–0.81× at 32 bits for every rho, BSGS and kangaroo arm; measured child 0.75–0.85×; `ic.pipeline` solve 0.96×; 2,376 records identical outside timing, 1,044 cross-binary replays reproduced, §5a band identical — engineering, no counted result changes; old solve wall times on small curves carry the offset | Intel Xeon @ 2.10 GHz (family 6 model 207), 4 vCPU cloud container, `--cpus auto --allow-busy` (below L2) | [`research/ecbench_overhead_review_20261022`](../research/ecbench_overhead_review_20261022/README.md) ([PDF](20261022-ecbench-harness-overhead/REPORT.pdf)) |

## Studies awaiting benchmark admission

The [audit row 8 Cantor field-work breakdown and faster-law ceiling](20261231-rho-audit-row8/README.md) ([report](20261231-rho-audit-row8/report.pdf), [graph](20261231-rho-audit-row8/figure.svg)) is not admitted to the results table: it has no `VALIDATION.json`, it is one producer and not independently verified, and it is a per-group-operation price study, not an end-to-end solve. It measures, with the instrument's own counters at the genera and primes of `research/ic_genus2_16_speedup_20261117`, where a Cantor group operation spends its field work: the reduction loop carries 52% of the multiplications at g = 3 and 70% at g = 10, the extended gcd falls from 21% to 10%, and the inversion term falls from 19% of `FPM_1` to 3.8%. An operation costs 1079-1123 `FPM_1` at g = 6, 1541-1631 at g = 7, 2000-2158 at g = 8 and 3502-3540 at g = 10, agreeing with row 8's own recorded rho runs within -0.72% to +0.19% at all 11 cells. The derived accounting ceiling on any faster group law in that family is 4.40-5.10 at g = 6-10, against 3.95 at g = 3 where the measured factor is 2.512 and an out-of-sample 4.17 at g = 4 against a measured 2.313. Row 8's at-risk cells need 4.4x to 16x, so every one of them except g = 6, p = 31 returns "cannot flip"; g = 6, p = 31 clears by 1% and g = 8, p = 17 fails by 2%, so the row's **frozen phase-1 word is "still open"** and the frozen rule's prescription is to write and measure the law (phase 2 did). AUDIT.md's `g10 p11 0.725` entry rests on a figure its own erratum E3b withdrew. **Repaired 2026-12-31 after an independent verifier rejected the study on nine defects**: `sha256sum -c FROZEN.sha256` fails on 5 of 9 entries by the design of the disclosed ADDENDUM-§1 repair (the as-run versions are pinned in `MANIFEST_PHASE1_AS_RUN.sha256` and `analysis.json` reproduces byte-identically from them; `FROZEN.sha256` is not made to pass), and Floor A is **withdrawn as a floor** - a measured factor exceeds it by 17% under the other calibration prime the protocol admits, so the frozen soundness gate fails for it and the two-floor method as frozen is reported unsound; the ceiling above is Floor B alone, which it already equalled at every cell, so no number changed. [pcc:unverified] Study: [`research/rho_audit_row8_20261231`](../research/rho_audit_row8_20261231/RESULTS.md).

Phase 2 of the same study ([graph](20261231-rho-audit-row8/figure_phase2.svg), record `benchmarks/records/20261231T0226Z-rho-audit-row8-phase2-nagao.json`) writes the faster law the bound was about and measures it, and is likewise not admitted to the results table: no `VALIDATION.json`, one producer, a per-group-operation price study. `NagaoJ` (`src/cryptanalysis/genus_ladder_nagao.rs`, additive; the default path stays Cantor) is the genus-generic form of the scheme `FastJ` implements at genus 3 and 4. It returns exactly Cantor's divisor on 960000 random generic pairs across 48 (cell, curve) combinations and on 1344 degenerate cases, with 0 mismatches, on the identical walk. Measured over Cantor it recovers 1.54x at g = 6 p = 31, 1.28x at g = 8 p = 17, 1.06-1.87x across g = 6-10, and 2.30x / 2.10x at the genus 3 and 4 anchors where `FastJ` gives 2.51x / 2.31x: the factor falls with genus while the phase-1 bound rises. Repriced at the measured factor every at-risk cell of row 8 stays below its matched rho by 1.9x to 28x, so the row's verdict is SURVIVES at every cell but g = 6, p = 31, which stays UNRESOLVED through the accounting ceiling and not through the law (the law leaves it at 0.515 where it needs 1.0); that verdict is unchanged by the repair round, since the ceiling was Floor B at every cell already. Under the "LA at g^2" convention two further cells, g = 7 p = 31 and g = 8 p = 17, become UNRESOLVED by the bound while the measured law leaves them at 0.52 and 0.59. [pcc:unverified] Study: [`research/rho_audit_row8_20261231`](../research/rho_audit_row8_20261231/RESULTS.md).

The [Jacobian-cover cost breakdown and proposed leads](20261018-jv-cover-cost-breakdown-leads/README.md) retain component-count evidence and a corrected report. This study is not admitted to the results table: its component census has no matched end-to-end rho reference or complete validation-gate record.

The [n = 2 real-model addition study](20261024-n2-real-model-addition/) (engineering on the validated H2 baseline VAL-20261024-wd4) keeps its report and graphs in that directory. New reduced real-model formulas, 30 M + I per addition against 41 M + I, are checked against the generic law on 175,000 pairs. They bring IC/rho at 40 bits, h = 1, from 1.78 / 1.80 / 1.88 to 1.39 / 1.48 / 1.75 at native 0 / 0.1 / 1 GAE, with all 1,200 answers verified. The 12-cell band remains unresolved, so the distance to rho is still 1.39x at measured cost. It is not admitted to the results table until it has its own `VALIDATION.json`. Source: [`research/n2_real_model_addition_20261024`](../research/n2_real_model_addition_20261024/REPORT.md).

The [prime-field k-sum table study](20261028-prime-ksum-table/README.md) ([report](20261028-prime-ksum-table/report.pdf), [graph](20261028-prime-ksum-table/s_vs_bits.svg)) is not admitted to the results table until it has an independent-host replay and its own `VALIDATION.json`. On the frontier campaign's six `a = −3` prime curves (20–40 bits, 16 targets × 2 rounds, 2,016 verified runs, replay-all audited) a negation-folded table of every signed 4-sum of a smaller base lowers the prime index-calculus `S` from 83.7 to 11.6 at 40 bits (pair table → `ksum:m=4`), exponent 0.620 → 0.521; engineering, still 13.1× rho and above BSGS.

The [prime-field 5-sum table study](20261029-prime-ksum-k5/README.md) ([report](20261029-prime-ksum-k5/report.pdf), [graph](20261029-prime-ksum-k5/s_vs_bits.svg)) is not admitted to the results table until it has an independent-host replay and its own `VALIDATION.json`. On the same six curves plus 44- and 48-bit rungs (16 targets × 2 rounds, 1,920 verified runs, replay-all audited; `ic-ksum4` reproduces #2808 run for run), a table of every signed 5-sum lowers the prime index-calculus `S` from 11.56 to 8.51 at 40 bits (0.71× at w = 1) and is below the k = 4 table across the band at 24–48 bits; medium-tier exponent 0.565 → 0.547. Track: generic decomposition (bounded by √r; cannot beat rho), engineering within it; on the frontier curves, so not ranked against the Table B incumbent. Still 9.7× rho and 7.6× BSGS at 40 bits.

The [prime-field precomputation regime study](20261029-prime-precompute-regime/README.md) ([report](20261029-prime-precompute-regime/report.pdf), [graph](20261029-prime-precompute-regime/amortised.svg)) is a control and accounting study, not an improvement, and has no results row. At equal memory on the 40-bit curve, preprocessing rho's online cost is 142–229× below the known-log k = 4 table's and its precomputation 333–339× dearer (crossover 9.5–14.3 k targets). The equal-precomputation arm overshot its precomputation by 3.85×, and its ranking is unresolved.

The [prime-field k-sum vs incumbent study](20261029-prime-ksum-vs-incumbent/README.md) ([report](20261029-prime-ksum-vs-incumbent/report.pdf), [graph](20261029-prime-ksum-vs-incumbent/ratio.svg)) is not admitted to the results table until it has an independent-host replay and its own `VALIDATION.json`. On the four holdout curves, targets and seeds of `prime_base_oracle_tuning_20261029` (48 targets × 2 rounds, 3,456 verified runs, replay-all audited; the incumbent arm and rho-neg reproduce its recorded means exactly), the k = 5 sum table costs 0.70×, 0.45×, 0.33× and 0.22× the mitm incumbent at 20, 24, 28 and 32 bits, below 1 at every band weight. Track: generic decomposition (bounded by √r; cannot beat rho): a same-instance ranking of two generic recipes. Still 5.4–7.3× rho and 6.6–7.4× BSGS on these curves.


The [n = 3 Tian route study](20261024-tian-n3-quartic-ic/) is not admitted to the results table until it has its own `VALIDATION.json`. It measures double-large-prime index calculus on generic plane-quartic Jacobians against Pollard rho, in the same process, at `q` = 127–8191, with 52/52 answers verified. With native work at 0 the index calculus needs 180–340 group additions against rho's 5,000–300,000. At 0.1 and 1 GAE its dense linear algebra, growing like `q^1.4`, makes it 0.7–32× rho, so the ranking is unresolved at every `q`. The study also finds plane-quartic Jacobians in the isogeny class of every Theorem-4-flagged prime-order `E/F_{q³}` at `q` ≤ 17 (26/26). This is not an end-to-end attack: no isogeny was computed. Source: [`research/tian_n3_quartic_route_20261024`](../research/tian_n3_quartic_route_20261024/REPORT.md).

The [E3b study](20261021-generator-effect-e3b/E3b.pdf) (generator-effect study, extending E3: the `V³` grid reference on `prime-kummer:t` against `known-log:scalars=random` + `mitm:m=3` at equal B, t = 4..9, B = 6..276, three 24-bit prime-order curves; F4 run to full solves at t = 2) keeps its report PDF, run-report PDF and graphs in that directory. It is not admitted to the results table: it has no `VALIDATION.json` (no independent replay certificate or validator report), and its comparison is unresolved under AGENTS.md §5a (the order against known-log MITM and against rho flips inside the 0 / 0.1 / 1 band). Reported values: known-log MITM cheapest at t = 7 (B = 61–69), 3.2–4.4× rho-neg at w = 0; grid / known-log S ratio 0.056–0.75 at w = 0 and 239× to 7.3·10⁵× at w = 0.1–1; F4 at t = 2 equals E3's substitution within 3.3·10⁻⁶; F4 at t = 3 was not completed. No security claim, not an improvement. Study: [`research/generator_effect_ic_20261019/E3b.md`](../research/generator_effect_ic_20261019/E3b.md).

## Security timing (outside the results table)

Timing studies of constant-time fixes keep their visual record here, but they
measure side-channel leakage, not solver performance: they compare no ECDLP
method, have no matched rho reference, and are never rows of the admitted table
above.

- 2026-10-22, [`20261022-scalar-mul-ct-timing`](20261022-scalar-mul-ct-timing/README.md):
  the affine ladder behind `scalar_mul_secret` (every curve but secp256k1 and
  P-256) leaked the scalar's bit length. Before the fix, a scalar with 224
  leading zero bits took 0.33–0.47 of a full-length one's time (SM2 and the
  GOST-256 test curve). After it, every class is within 0.165 of full length,
  inside the A/A band 0.296, at a full-length cost of 0.86–1.09×. Study:
  [`research/scalar_mul_ct_timing_20261022`](../research/scalar_mul_ct_timing_20261022/README.md).

The [Certicom 131-bit symmetry-breaking + double-large-prime study](20261025-certicom131-symlp/) is not admitted to the results table until it has its own `VALIDATION.json`. On this host (single thread, seed 20261025), the symmetric-coordinate `m=2` decomposition oracle for ECC2-131 runs at 5.24 Msteps/s, about 28.7× the per-point baseline and 1.20× the same-field rho adding-walk step (4.35 Msteps/s); for ECCp-131 the interval factor base gives no saving (0.09 Msteps/s, 0.6× its baseline, 0.02× rho). Direct (zero-large-prime) relations are ~5e-7 of decompositions, so the double-large-prime graph carries the yield; the planted full-size pipeline recovers a logarithm through it on both real groups (known logs, synthetic target, no published-point claim). Derived distance to rho at n=131 is ~2^22 steps (m=2 floor 2^{2n/3} vs rho 2^{n/2}), a constant-factor the two accelerators do not change; the 2n/3 exponent matches PR #2493's measured 0.647 slope. Source: [`research/certicom131_symlp_20261025`](../research/certicom131_symlp_20261025/REPORT.pdf).

The [R12 rho ns/step reconciliation](20261026-r12-rho-ns-per-step/) (ecbench tuned versus strong rho 5.5 to 9.6x per step at n = 41 to 61; wide versus fold backend 1.07 to 1.08x at m = 83, both on one arm64 L0 host) is a diagnostic and is not admitted to the results table; it has no `VALIDATION.json`.


Infrastructure losses (killed, preempted, unlaunched runs) are counted by cause in [`losses/`](losses/); see [`docs/infra-loss-ledger.md`](../docs/infra-loss-ledger.md).





The [10 November tm1514 recheck at k = 24](20261110-tm1514-recheck/)
([PDF](20261110-tm1514-recheck/REPORT.pdf)) keeps documentary PDF/SVG/PNG copies of a
frozen re-measurement of the ledger incumbent (`wwalkGg-x09-sr-n2`) against matched
`rho-neg` on the five k = 24 Curve25519-rule curves, 1,152 paired solves per arm per curve
(sessions `ECBS1h250938713613`, `ECBS1hdd033a38d490`). On `icv1-fp24-tm1514-dce9313c` the
inc/rho-neg ratio of mean S is 1.8058 [1.7543, 1.8598], 1.6890 [1.6402, 1.7404] and
1.1359 [1.1001, 1.1739] at w = 0, 0.1 and 1 (95 %): rho-neg ahead at every weight, tm1514
within its siblings' ratio, and the earlier 24-solve 1.52 a draw. **Unvalidated**: counted
operations only on a local L0 development host, no wall time, self-audit replays only
(14,400 per session reproduced), and no `VALIDATION.json`, independent replay certificate or
validator report, so it remains outside the admitted table (statement claim
`PCC-20261110-97c3b6`, standing unverified; source of truth:
[`research/tm1514_recheck_20261106/`](../research/tm1514_recheck_20261106/REPORT.md)).

The [5 November ecbench statistics v2 before/after study](20261105-ecbench-statistics-v2/)
(PR #2442's interval, censoring, wall-statistic and flag changes recomputed on five committed sessions with the pre- and
post-merge binaries) keeps its report PDF and SVG/PNG figures here as documentary evidence. It is a statistics-method
comparison with no speed result, replay certificate or matched-rho row, so it is not an admitted table row
(source of truth: [`research/ecbench_statistics_v2_20261105/`](../research/ecbench_statistics_v2_20261105/)).

The [31 October n=83 genus-three image study](20261031-n83-genus3-image/)
retains its exact transfer certificate, replayed toy panels, reports, and
figures as documentary evidence. It remains outside the admitted table because
the destination operations have no source-GAE conversion and all wall records
earned only L0; no weak-destination or net-speedup claim is validated.

The [31 October gap80 native-helper and partial-tile diagnostics](20261031-gap80-native-diagnostic/)
retain documentary run/results PDFs and SVG/PNG copies. Historical medians
were 0.469961 → 0.395023 s and 2.453493 → 2.087622 s for native helper
degrees 4,096/16,384 (seven unpinned pairs), and 3.735434 → 3.431381 s for
one repeated partial tile (three CPU-0 pairs). These remain outside the
admitted table: no independent timing replay, matched rho reference or
completed 80-bit isogeny is supplied. The linked study preserves the native
code and historical Sage provenance without promoting a benchmark row.

The [1 November EcGFp5 quotient-solve study](20261101-ecgfp5-quotient-solve/)
keeps documentary PDF/SVG/PNG copies of a per-system Gröbner-basis cost measurement:
whole-solve c_cyc 2^46.30–2^46.63 for D = 2^16 at three toy primes (msolve, one run per
cell, shared host, tier L). Under the frozen G1 rule this is a CLOSE verdict. Weighted F4
and Singular sba probes gave no improvement. It remains outside the admitted table: it is
a stage cost, not an end-to-end solve, with no replay certificate or matched rho reference.

The [2 November EcGFp5 block-Wiedemann finish](20261102-ecgfp5-bw-finish/) keeps
documentary PDF/SVG/PNG copies of a frozen-protocol follow-up to that study. It replaces
msolve's change of order with a block-Wiedemann finish on the BNS22 chain matrix. The
eliminant is identical and the planted point is recovered at every prime. Whole-solve CPU
is 1.72–1.97× lower at the three toy primes: c_cyc 2^45.43–2^45.84, with a G1 band that
straddles CLOSE, so the verdict is unchanged. It remains outside the admitted table: it
is a stage cost, with no replay certificate or matched rho reference.

The [2 November exact ECCp-131 representation-filter sweep](20261102-eccp131-representation-filter/)
keeps documentary PDF/SVG/PNG copies of the six-cell held-out search. All six
recorded lower enrichment ratios were below 1; the planted four-sum, modular
solver, and 6/6 A/A controls passed. Local clocks earned only L0 and are invalid,
so this is counted scientific evidence rather than a performance result and
remains outside the admitted table.








| 2026-11-15 | [`20261115-ic-gw-nrm-lz`](20261115-ic-gw-nrm-lz/) ([PDF](20261115-ic-gw-nrm-lz/REPORT.pdf); [validation](20261115-ic-gw-nrm-lz/VALIDATION.json)) | GHS-weak plane-quartic double-large-prime IC (E0/F_{q^3}, c_D = 1.7, previous best configuration incl. block Lanczos reuse): (1) relation stage without the products by the normalised coordinate 1 (and b0^2; 4·g1 by additions), waste removed from the baseline; (2) scalar Lanczos (arms D, DL1) reusing v^T v_prev = s and w^T y by the recurrence; 2×2 factorial with an A/A arm, k = 18..22 × seeds 1–6, counted cold M-eq, frozen protocol 851b8da629; independent validation VAL-20261115-5c7af8 (nonce replays, oracle build, small-q sweep, mutants) [pcc:unverified] | with both: DL **0.957–0.961** (additions free), 0.979 (0.5 M-eq), 0.987 (1 M-eq) at every (k, seed), from (1) only; DL1 0.835–0.850 / 0.915–0.921 / 0.939–0.944; D 0.971–0.974; relations, graph, matrix, iterates and logarithms unchanged; DL gap to the matched negation-map rho at k = 22 from 0.00222 / 0.00207 / 0.00170 to **0.00213 / 0.00199 / 0.00168** (w = 0 / 0.1 / 1) | session container, 4 vCPU, L0; counted operations only | [`research/ic_gw_nrm_lz_20261115/`](../research/ic_gw_nrm_lz_20261115/) |
| 2026-11-15 | [`20261115-ic-gw-bl-reuse`](20261115-ic-gw-bl-reuse/) ([PDF](20261115-ic-gw-bl-reuse/REPORT.pdf); [validation](20261115-ic-gw-bl-reuse/VALIDATION.json)) | GHS-weak plane-quartic double-large-prime IC (E0/F_{q^3}, c_D = 1.7, square-root chain, fast relation stage), DL arm's block Lanczos (width 4) without two redundant n·k products per iteration (MV_prev^T MV from this iteration's V^T MV; V_i^T V_0 by the three-term recurrence until any narrowing, amendment 1); k = 18..22 × seeds 1–6 against the previous configuration, counted cold M-eq, frozen protocol 5c9dc91c48; independent validation VAL-20261115-b1e7a3 incl. amendment 1 (nonce replays, other block widths, oracle build, stress harness) [pcc:unverified] | DL cold M-eq **0.81–0.82** of the previous configuration (additions free), 0.86–0.87 (0.5 M-eq), 0.88–0.89 (1 M-eq) at every (k, seed); linear-algebra mod-ell multiplications 0.73; every other counted field and every logarithm unchanged; gap to the matched negation-map rho at k = 22 from 0.0027 / 0.0025 / 0.0018 to **0.0022 / 0.0021 / 0.0017** (w = 0 / 0.1 / 1) | session container, 4 vCPU, L0; counted operations only | [`research/ic_gw_bl_reuse_20261115/`](../research/ic_gw_bl_reuse_20261115/) |
| 2026-11-14 | [`20261114-ic-gw-fasthash`](20261114-ic-gw-fasthash/) ([PDF](20261114-ic-gw-fasthash/REPORT.pdf); [validation](20261114-ic-gw-fasthash/VALIDATION.json)) | GHS-weak plane-quartic double-large-prime IC (E0/F_{q^3}, c_D = 1.7, square-root chain), relation stage only: COMBO (open-addressing hash tables, no per-candidate allocation, prefetch, compiled square-root chain) against v3 (sha256 `de500bc1…`) and HASH alone, k = 18..22 × seeds 1–3, two passes in reversed order, A/A arm, every counted field identical (94 units); frozen protocol 9d4e6aebc5; independent replay VAL-20261115-f58909 (7 nonce-sampled units, 0 mismatches, ABBA timing replay) [pcc:unverified] | relations-stage CPU COMBO/v3 **0.43–0.56** at every (k, seed) (geomean 0.49 / 0.54 / 0.50 / 0.47 / 0.46 at k = 18..22; validator replay 0.43–0.50); HASH alone 0.59–0.92, not separated from the A/A floor 0.207; DL phase-sum CPU 0.80 at k = 22 but whole-process CPU only 0.90–0.96 (validator); counted M-eq unchanged, so the gap to matched negation-map rho stays 0.0027 / 0.0025 / 0.0018 at w = 0 / 0.1 / 1 (k = 22) | session container, 4 vCPU Xeon 2.10 GHz, shared, L0 (EKS budget hold) | [`research/ic_gw_fasthash_20261114/`](../research/ic_gw_fasthash_20261114/) |
| 2026-11-15 | [`20261115-fes-k13-runpod`](20261115-fes-k13-runpod/) ([PDF](20261115-fes-k13-runpod/REPORT.pdf); [validation](20261115-fes-k13-runpod/VALIDATION.json)) | degree-13 Koblitz descent `binary-subspace[d=7] + descent-algebraic[m=2] + <solver> + walk` with `fes-f2` against `inherited-f4` on `icv1-f2m13-t181-515ee569` (r = 2003), 8 workloads x 6 rounds = 48 paired runs per arm, with matched `rho-sfstrong-v2`, `rho-negation`, a pair-table positive control and an A/A arm; counted S at 0, 0.1 and 1 GAE per native operation; session `ECBS1h695ef8e76c34`; frozen protocol, independent replay of 288 runs | paired S ratio fes-f2/inherited-f4 **0.7081 [0.6683, 0.7503]**, but the band order flips: S at w = 0 / 0.1 / 1 is 15.177 / 3081.8 / 30681 (fes-f2) against 15.174 / 4621.7 / 46080 (inherited-f4), so H1 is **not supported, unresolved inside the band** (6 group operations of 32,598 at w = 0); H2 supported; distance remaining fes-f2 / rho-sfstrong-v2 = 33.30 (rho 2.584 / 2.677 / 3.513); validated for counts only, no wall figure (A/A wall control failed, no L2 gate), binary-to-source link (F5) closed by an independent rebuild, 288/288 identical replay [pcc:unverified] | Runpod cpu5m pod (AMD EPYC 9575F container, shared host, no L2 admission), counted operations only; run moved from Iso Lab because the AWS budget was exhausted | [`research/fes_k13_validated_20261112/`](../research/fes_k13_validated_20261112/RESULTS.md) |
| 2026-11-11 | [`20261111-ic-rule-v9`](20261111-ic-rule-v9/) ([PDF](20261111-ic-rule-v9/report.pdf); [validation](20261111-ic-rule-v9/VALIDATION.json)) | Rule v9: the Koblitz one-target rule (ledger §23, six sizes 2^36.6–2^47.2, 64 targets and 4 A/A repeats a size) at main `f465f2fb` against rule v8's binary (`370e1919`) in the same session as control (v9c), each timed against its own in-process matched rho (batched canonicalisation); cold time IC/rho, rows paired by target | v9 cold IC/rho `4.08×`, `4.73×`, `6.14×`, **`7.46×` [6.67, 8.39] at 2^44.3**, `6.83×`, `11.13×` [9.92, 12.60] at 2^47.2; paired v9/v9c `1.013`, `0.980`, `0.963`, `0.968`, `0.973`, `0.936` (gap narrows 2–6% from 2^38 up: in wall-clock time main's IC set-up is 4.7% faster at 2^44.3 and 7.8% at 2^47.2, rho 1.5–2% faster a step); declared prediction (IC cold v9/v9c at n=53 in [0.85, 1.00], unit not fixed) `0.953` in wall-clock time (64/64 targets in band), `1.025` in each binary's own unit, which differs by binary (~7%), so only the wall-clock reading is a time ratio; independent review: admit with caveats (12 cold ratios recomputed from raw rows, 1,678 certificates re-verified with separate code, replay draw redone); 408/408 rows pass in both runs, same walks and logarithms on 64/64 paired targets; rho faster across the §5a band; validated (838 + 840 certificates verified, 8/8 native replays identical, 60 figures recomputed) | Iso Lab EKS command Job, `c8a.2xlarge` Spot (AMD EPYC 9R45), 4 CPUs, no L2 admission; one Spot interruption (2^36.6 of v9 split across two nodes of the same type) | [study](../research/ic_tool_program/rule/v9/), [launch](../research/ic_tool_program/rule/v9/launch/) |
| 2026-11-11 | [`20261111-rho-chained-vs-v5v6`](20261111-rho-chained-vs-v5v6/) ([PDF](20261111-rho-chained-vs-v5v6/REPORT.pdf); [validation](20261111-rho-chained-vs-v5v6/VALIDATION.json)) | two cheap negation-map rho jump tables paired on six prime curves `2^17.7`–`2^28` (32 targets × 6 rounds, A/A control): `rho.negation_chained` (`M_j = M_{j−1} + M_{j−2}`) against the ladder tables `rho.negation_v5` / `rho.negation_v6`, `rho.negation` as anchor; counted GAE, native work at 0, 0.1 and 1 GAE | v5 / chained `0.256` [`0.236`, `0.277`], v6 / chained `0.261` [`0.240`, `0.284`], chained / rho.negation `3.25` [`2.98`, `3.54`]; every order holds across the band, also with every arm's table probes charged; same set-up saving (≈ `0.05`√r) but chained's walk is `3.71`√r against v5's `0.88`√r (cycle escapes `0.045` against `0.0004`√r); validated (6,720 scalars re-checked, ratios and means recomputed, gate valid) | one shared 4-vCPU container, L0; operation counts only | [study](../research/ecbench_rho_chained_vs_v5v6_20261111/) |
| 2026-11-12 | [`20261112-mt-fieldops-v5`](20261112-mt-fieldops-v5/) ([PDF](20261112-mt-fieldops-v5/REPORT.pdf); [validation](20261112-mt-fieldops-v5/VALIDATION.json)) | Multi-target index calculus (cheapest of ic5, ic5 with retention, ic5 with random-walk offsets, with and without retention) against the cheapest of ten runs of this harness's multi-target rho (Kuhn-Struik retention rho, distinguished-point rho with distinct steps) and a paired BSGS, one counted F_p layer (`examples/mt_fieldops.rs`), hash-table and native operations (rho step-index hashes, canonicalisations, IC offset-step indices) priced at h = 0/0.1/1 GAE (section 5a); 33 fresh prime-order curves 2^24-2^32, T = 1024-16384, 3366 runs; independent replay of all rows and recompute; claim PCC-20261112-22e5d2 | IC / rho unranked in all 27 (cell, I/M): the order flips with h, at I = 10M 1.06-1.16 (h = 0), 1.00-1.05 (h = 0.1), **0.71-0.80 (h = 1)**; the h = 1 advantage rests on charging distinguished-point rho 2 native ops per point (at 1 per point 0.83-1.06); distance remaining to paired BSGS 1.11-1.47 [pcc:unverified] | 4 vCPU Xeon 2.10 GHz, local, L0 (counted operations) | [`research/mt_fieldops_v5_20261112/`](../research/mt_fieldops_v5_20261112/) |
| 2026-11-12 | [`20261112-mt-timed-ic-vs-rho`](20261112-mt-timed-ic-vs-rho/) ([PDF](20261112-mt-timed-ic-vs-rho/REPORT.pdf); [validation](20261112-mt-timed-ic-vs-rho/VALIDATION.json)) | Wall-time head-to-head of the multi-target IC (fastest of ic5, ic5ks, ic5w, ic5rw) against the fastest of ten multi-target rho runs (retention rho, distinguished-point rho) and a paired BSGS, `examples/mt_fieldops.rs` solve phase, plus `opcost` microbenchmarks of operation prices; 12 v5 curves 2^24-2^32 with a new seed, T = 1024-16384, 36 configurations x 17 keys x 3 interleaved repeats, pinned to one CPU; independent counter replay, recompute and pinned timing rerun; claim PCC-20261112-ec2f3f | IC / rho wall time **0.78-0.83 at 2^24** (12/12 configurations below 1), fragile 0.93 at 2^28 T = 1024, unranked at 2^28 T = 4096-16384, **1.11-1.29 at 2^32** (12/12 above 1); distinguished-point rho fastest rho; distance remaining to paired BSGS 1.33-1.59; prices: native op about 0 GAE, lookup 0.04-0.85 GAE, I/M 23-31 [pcc:unverified] | 4 vCPU Xeon 2.10 GHz session VM, one pinned CPU, diagnostic seconds (EKS unavailable) | [`research/mt_timed_20261112/`](../research/mt_timed_20261112/) |
| 2026-11-12 | [`20261112-mt-timed-runpod`](20261112-mt-timed-runpod/) ([PDF](20261112-mt-timed-runpod/REPORT.pdf); [validation](20261112-mt-timed-runpod/VALIDATION.json)) | RunPod rerun of the wall-time head-to-head, two builds of `examples/mt_fieldops.rs` (std HashMap with SipHash; fast multiplicative hasher, identical counted operations): fastest of four multi-target IC variants vs fastest of ten multi-target rho runs and a paired BSGS; 12 v5 curves 2^24-2^32, seed 43, T = 1024-16384, 36 configurations x 17 keys x 3 interleaved repeats per build; sha256-pinned payload on one cpu5c pod; independent bit-identical rebuild, counter replay of all rows and recompute; claim PCC-20261112-dc58b3 | IC / rho solve time (cell medians) std / fast: **0.70-0.88 / 0.71-0.89 at 2^24**, 0.79-0.95 / 0.74-0.94 at 2^28 (faster in 12/12 configurations per size and build), **1.05-1.18 / 1.01-1.15 at 2^32** (slower; one fast cell unranked); the fast hasher helps both sides, crossover between 2^28 and 2^32; distance remaining to paired BSGS 1.41-1.62; A/A drift disclosed [pcc:unverified] | RunPod Secure Cloud cpu5c pod (AMD EPYC 9575F), one pinned CPU, shared host, diagnostic seconds | [`research/mt_timed_runpod_20261112/`](../research/mt_timed_runpod_20261112/) |
| 2026-11-07 | [`20261107-rho-v5`](20261107-rho-v5/) ([PDF](20261107-rho-v5/REPORT.pdf); [validation](20261107-rho-v5/VALIDATION.json)) | two-rung jumps (one addition a jump, k ≈ √F): `rho.negation_v5` / `rho.plain_v5` against v3 on six prime curves `2^17.7`–`2^28` (64 targets × 6 rounds), `rho.signed_frobenius_v4` against v3 on six Koblitz curves (48 × 6); counted GAE, native work at 0, 0.1 and 1 GAE | negation `0.972` [`0.945`, `0.999`] (band `0.972` / `0.976` / `0.995`); plain `0.963` [`0.938`, `0.988`]; Frobenius `0.969` [`0.943`, `0.994`] on equal per-curve weight, toy tier only — summed GAE `1.055×` v3, the medium curves `1.012` / `1.074` unresolved, so no Frobenius gain is claimed at size; validated (19,488 scalars re-verified, ratios recomputed to `5·10⁻⁵`, gate valid on the prime row) | one shared 4-vCPU container, L0; operation counts only | [study](../research/ecbench_rho_v5_20261107/) |
| 2026-11-07 | [`20261107-rho-v3-frobenius`](20261107-rho-v3-frobenius/) ([PDF](20261107-rho-v3-frobenius/REPORT.pdf); [validation](20261107-rho-v3-frobenius/VALIDATION.json)) | `rho.signed_frobenius_v3` against `rho.signed_frobenius_v2` on six Koblitz curves `2^15.4`–`2^32.1` (1:29, 1:17, 0:19, 0:23, 0:37, 1:43), 24 planted targets × 6 rounds, interleaved with an A/A control: a ladder-built jump table, distinguished points sized from the floor, the check read from the ladder; counted GAE, native work at 0, 0.1 and 1 GAE | ops `0.459` [`0.418`, `0.504`] over 864 pairs, `0.459` / `0.475` / `0.571` at w = 0 / 0.1 / 1; medium tier `1.076×` the floor √(π/2A) [`0.998`, `1.147`] (v2 `1.249×`); search phase `1.03`–`1.04×` the floor from `2^21`; toy tier `1.876×` (v2 `4.574×`); validated (3,024/3,024 scalars re-verified with independent GF(2^n) arithmetic, headlines recomputed, gate valid) | one shared 4-vCPU container, L0; operation counts only | [study](../research/ecbench_rho_v3_frobenius_20261107/) |
| 2026-11-07 | [`20261107-ic-auto-base`](20261107-ic-auto-base/) ([PDF](20261107-ic-auto-base/REPORT.pdf); [validation](20261107-ic-auto-base/VALIDATION.json)) | `ic.pipeline` with `prime-abscissa:size=auto` (B = 0.5·r^(1/3)) against the frontier's fixed B = 32 cell, MITM pair-table oracle, six prime curves `2^17.7`–`2^28`, 16 targets × 3 rounds, with matched `rho.negation_v3` | ops `0.247` [`0.207`, `0.295`] against B = 32 (band `0.247` / `0.234` / `0.192`); fitted α `0.908` → `0.598` [`0.564`, `0.631`] (family theory 2/3); `12.8×` matched rho.negation_v3 [`11.7`, `14.0`]; **not** compared with the hand-tuned per-size N of `prime_base_oracle_tuning_20261029`, so no claim over the IC baseline; validated (1,440 scalars re-verified, headlines recomputed incl. the per-run α fit, gate valid) | one shared 4-vCPU container, L0; operation counts only | [study](../research/ecbench_ic_auto_base_20261107/) |
| 2026-11-07 | [`20261107-rho-v3-ladder`](20261107-rho-v3-ladder/) ([PDF](20261107-rho-v3-ladder/REPORT.pdf); [validation](20261107-rho-v3-ladder/VALIDATION.json)) | `rho.negation_v3` and `rho.plain_v3` (a ladder-built jump table, two additions a jump, k ≈ √(F/2)) against `rho.negation_v2` and `rho.plain`, six prime curves `2^17.7`–`2^28`, 32 targets × 6 rounds, A/A control; counted GAE, native work at 0, 0.1 and 1 GAE | negation ops `0.864` [`0.832`, `0.898`] over 1152 pairs (band `0.864` / `0.868` / `0.888`); plain `0.939` [`0.901`, `0.979`]; v3 total S `1.30×` √(π/4) at `2^17.7`, `1.04×` at `2^24` and `2^28`, search phase `1.00`–`1.03×` from `2^24`; validated (5,760 scalars re-verified with independent arithmetic, headlines recomputed, gate valid) | one shared 4-vCPU container, L0; operation counts only | [study](../research/ecbench_rho_v3_ladder_20261107/) |
| 2026-11-02 | [`20261102-e39-pivot-rules`](20261102-e39-pivot-rules/) ([PDF](20261102-e39-pivot-rules/REPORT.pdf); [validation](20261102-e39-pivot-rules/VALIDATION.json)) | E39: pivot rules in the k = 4 GLS/V₄ chain solve's echelon — F (first arrival, no selection work), S (static per-call order), H (F, else S) against E31's solver A, E25 and B″ (E33); third pre-registered confirmation (E36–E38 voided on controls), fresh target streams (salt `E39E0001`), 32 end-to-end rows (E25's 20 GLS rows, E24's 12) and Stage A 10 curves × 1,000 calls; counted `F_p` multiplications plus priced selection work at 0, 0.1 and 1 GAE against E27's matched walk (iii) | F, S and H each ahead of A and E25 at every weight on 32/32 rows: `S_A/S_F` `1.457`–`1.537` / `1.094`–`1.106` / `1.0115`–`1.0130` (S `1.402`–`1.449` … `1.0077`–`1.0086`; H `1.497`–`1.542` … `1.0076`–`1.0083`); against B″ unresolved; negative-control rule L behind A everywhere; every gating control 320/320 positive, non-empty detection ≥ `0.9897`; rho ahead everywhere, closest row F `5.18·10³×` (0 GAE) and `1.11·10⁵×` (1 GAE) rho, A `7.91·10³×` / `1.12·10⁵×`; about `1.2 %` at 1 GAE, where the Macaulay build dominates; validated (8/8 binaries rebuilt byte-identical, 31/31 replayed runs identical, 7,286 summary values recomputed, gate valid), errata in note §9.49 | one shared 4-vCPU container, L0; operation counts only; `p ≤ 521`, degree 11; fresh targets on the same 32 curves | [study](../research/e39_pivot_rules_confirm3_20261102/), [records](../experiments/46_pivot_rules_confirm3/), note §9.48 and §9.49 |
| 2026-11-02 | [`20261102-e40-macaulay-entries`](20261102-e40-macaulay-entries/) ([PDF](20261102-e40-macaulay-entries/REPORT.pdf); [validation](20261102-e40-macaulay-entries/VALIDATION.json)) | E40: the k = 4 GLS/V₄ chain solve's Macaulay build — variant V stores each row from its lead column instead of over all 448 columns, with exactly solver A's arithmetic; 32 end-to-end rows (E25's 20 GLS rows, E24's 12) paired with E37's A and E25 records, Stage A 10 curves × 1,000 calls; counted `F_p` multiplications plus native cell and offset operations priced at 0, 0.1 and 1 GAE against E27's matched walk (iii) | V stores `102,826`–`102,827` cells per call against A's `176,064` (`1.712×`), paying `22,340`–`22,489` counted offset operations; `S_A/S_V` `1.0000` at 0 GAE (identical multiplications), `1.2518`–`1.2618` at 0.1 and `1.3629`–`1.3807` at 1 GAE on 32/32 rows, ahead of E25 at every weight — the registered weak rank, a native-work constant, not a 0-GAE gain; size depends on the per-cell price (about `1.06×` at 0.01 GAE per cell); rho ahead everywhere, closest row `6.00·10³×` / `1.58·10⁴×` / `6.17·10⁴×` (A `6.00·10³×` / `1.99·10⁴×` / `8.51·10⁴×`); validated (clean rebuild byte-identical, 235,414 replayed fields identical, 466 recomputed figures, gate valid), errata in the validator report | one shared 4-vCPU container, L0; operation counts only; `p ≤ 521`, degree 11 | [study](../research/e40_macaulay_entries_20261102/), [records](../experiments/47_macaulay_entries/), note §9.50 and §9.51 |
| 2026-10-31 | [`20261031-e32-handover-ladder`](20261031-e32-handover-ladder/) ([PDF](20261031-e32-handover-ladder/REPORT.pdf); [validation](20261031-e32-handover-ladder/VALIDATION.json)) | E32: the handover ladder on E25's GLS curves, eleven sizes `p = 101`–`3089` (`log₂ n` `22.6`–`42.4`), three curves each, 33 paired curves; E31 solver A with Karatsuba products (arm B, ψ-folded base) against E27's matched `⟨±ψ⟩` walk (iii), 16 walks per curve; every phase in counted `F_p` multiplications, distances at 0, 0.1 and 1 GAE | no crossover in the measured range: rho ahead on all 33 curves at every weight (`n* > 2^42.4`); median distance falls from `2.07·10⁴×` (`p = 101`) to `1.54·10³×` (`p = 3089`) at 0 GAE, `2.01·10⁴×` at 1 GAE, best curve `1,143×`; slope of log D on log n `−0.243` [`−0.279`, `−0.205`] (theory `−1/4`); fitted crossover `log₂ n*` `85.5` [`79.2`, `94.3`] (0 GAE), `91.2` (0.1), `97.6` (1), an extrapolation, not a measured crossing; a measurement, not an improvement; validated (independent replay 66/66 runs from a fresh build, 14,619 fields identical), errata in note §9.36 | one shared 4-vCPU container, L0; operation counts only; `p = 4337` unpaired (rho pool exceeded memory) and excluded | [study](../research/e32_handover_ladder_20261031/), [records](../experiments/36_handover_ladder/), note §9.34 and §9.36 |
| 2026-10-30 | [`20261030-e27-walk-karatsuba`](20261030-e27-walk-karatsuba/) ([PDF](20261030-e27-walk-karatsuba/REPORT.pdf); [validation](20261030-e27-walk-karatsuba/VALIDATION.json)) | E27: the matched `⟨±ψ⟩` and negation walks on E25's ten GLS curves (`p = 101`–`397`, 16 walks each) under three arithmetics, E25's schoolbook `F_{p⁴}` products, Karatsuba products, and Karatsuba with the norm inversions of a 16-walk lockstep pool batched by Montgomery's trick; the E31 solver-A index calculus end to end with Karatsuba products on both arms; every phase in counted `F_p` multiplications | affine addition `97` → `79` → `66.3`–`66.7` `F_p` multiplications; all 320 walks bit-identical across the arithmetics; matched walk `1.453`–`1.463×` cheaper, IC side only `1.0048`–`1.0057×` (non-solve `F_{p⁴}` work ≈ 2 % of `S`); every row moves further from rho, by `1.448`–`1.456×` (0 GAE), `1.415`–`1.443×` (0.1), `1.236`–`1.325×` (1); distance remaining `6.39·10³`–`4.06·10⁵×` at 0 GAE, rho ahead across the §5a band; a correction to the rho reference, not an improvement; validated (independent replay 11/11 runs, 23,144 fields identical), errata E1–E3 in the validator report | one shared 4-vCPU container, L0; operation counts only | [study](../research/e27_walk_20261030/), [records](../experiments/32_walk_karatsuba/), note §9.25 and §9.29 |
| 2026-10-30 | [`20261030-prime-ksum-pooled`](20261030-prime-ksum-pooled/) ([PDF](20261030-prime-ksum-pooled/report.pdf); [graph](20261030-prime-ksum-pooled/ratio.svg); [validation](20261030-prime-ksum-pooled/VALIDATION.json)) | Prime-field index calculus, generic decomposition track (bounded by √r; cannot beat rho): k = 4 and k = 5 sum tables (`ksum4-sel`, `ksum5-sel`) against a tuned `mitm` pair-table incumbent (`inc-sel`) re-tuned on separate train curves by the same rule; 16 fresh prime-order curves (4 a size, 20, 24, 28 and 32 bits), 24 targets × 2 rounds, 13,824 verified runs, A/A arm, same-session `rho-neg` and `bsgs-neg` on the same targets and seeds (registered in `PROTOCOL.md` before any timed run); counted cost S = GAE/√r with native work priced at w = 0, 0.1, 1 in the study's pre-2026-11-08 pricing reading (counted table work not charged) | `ksum5-sel / inc-sel` 0.700 / 0.446 / 0.324 / 0.217 at 20 / 24 / 28 / 32 bits at w = 0 (192 pairs a size, paired ratio of totals; below the tuned incumbent at every size and band weight and on all 16 curves; an improvement over that index-calculus baseline); toy-tier exponent 0.496 against 0.635 for the incumbent (rho-neg 0.457, bsgs-neg 0.501). Distance remaining `ksum5-sel / rho-neg` 5.99 / 5.82 / 7.33 / 7.34 at w = 0 (5.8–7.3×), `rho-neg` < `ksum5-sel` < `inc-sel` on 16 of 16 curves at w = 0, 0.1 and 1, so the §5a band permits that ranking; still 6.5–7.6× `bsgs-neg`. Validated with caveats: count-identical replay of all 8 sessions on an independent x86 Linux host and build (9,216 of 9,216 replays identical) and an independent recompute (validator report; one non-blocking README discrepancy: §4(c) `inc-w0 / inc-rec` at 32 bits reads 0.88, the records give 0.87); counted unit only, one recording host, isolation L0, wall time not admitted. Under the 2026-11-08 default pricing no rank changes but w > 0 figures move (w = 1 distance to rho 6.30–8.52×). External comparison: not run (no external ECDLP tool was timed; outstanding: PARI/GP `elllog` on the same targets and published rho timings, labelled "published, not reproduced"; the reference tool is an owner decision) | macOS arm64 (recording, L0) and x86 Linux (replay); deterministic counts | [`research/prime_ksum_pooled_20261029`](../research/prime_ksum_pooled_20261029/README.md) ([report](../research/prime_ksum_pooled_20261029/report.pdf), [validator report](../research/prime_ksum_pooled_20261029/VALIDATOR.md)) |
| 2026-10-24 | [`20261024-e31-chain-solve`](20261024-e31-chain-solve/) | E31: the `k = 4` `V₄`-line decomposition solve by its `P₂`-chains (solver A) and with sparsest pivots (B), beside E25's solver, selected by a flag; Stage A on the same 1,000 calls per curve and end to end on E25's ten GLS curves (`p = 101`–`397`), both arms, every phase charged in `F_p` multiplications, matched `⟨±ψ⟩` walks; identical decompositions on all 10,000 calls per solver | per call A `2.62`–`2.69×`, B `4.99`–`5.32×` fewer `F_p` multiplications; end to end `S_E25/S_A` `2.50`–`2.56` (0 GAE), `1.39`–`1.43` (0.1), `1.034`–`1.053` (1): A ahead of E25 across the band under the registered model; B ahead only at 0 GAE (`4.53`–`4.76×`) once its pivot-selection pass is priced, rank unresolved across the band; best `S`/rho `4.42·10³` (A) at 0 GAE, rho ahead at every weight; engineering (phase speed-up), errata in note §9.24 | one shared 4-vCPU container, L0; operation counts only | [study](../research/e31_chain_solve_20261024/), [report](20261024-e31-chain-solve/REPORT.pdf), [validation](20261024-e31-chain-solve/VALIDATION.json), note §9.21–§9.24 |
| 2026-10-22 | [`20261022-cheon-ecbench`](20261022-cheon-ecbench/) | Cheon DLPwAI as registered ecbench methods (`cheon.pminus1_comb`, `cheon.pminus1_naive`, `cheon.pplus1_comb`) charged in `ecbench.gae` against `rho.negation`, with the static-DH oracle counted as a separate resource (queries and server work outside `total_gae`); 14 P-224-shaped curves of 32 to 56 bits, 8 planted targets each, 3 sessions, 320 runs; unpriced work at 0, 0.1 and 1 GAE and oracle queries at 0, 0.1, 1 GAE or server work | pooled paired charged-ops ratio to rho over 36 to 56 bits at w=0: 0.552 [0.455, 0.651] (n-1 comb), 0.279 [0.216, 0.419] (n+1 comb), 7.66 (naive); order unchanged across the 12-cell w x q band; sealed exponents Cheon comb 0.450 and 0.428 vs rho 0.496 and 0.513, intervals overlap (no exponent separation); oracle queries per run 29 to 4,031; DLPwAI only, not a plain-ECDLP or IC improvement | 4-core Xeon 2.1 GHz, shared host, L0 (operation counts only); 320/320 exact replays | [`research/cheon_ecbench_20261022/`](../research/cheon_ecbench_20261022/), [run report](../research/cheon_ecbench_20261022/reports/run-20261022T1915Z/RUN_REPORT.md) |
| 2026-11-07 | [`20261107-cheon-wide`](20261107-cheon-wide/) | Cheon comb (`cheon.pminus1_comb`, `cheon.pplus1_comb`) against matched `rho.negation` in `ecbench.gae`, static-DH oracle counted apart; 11 P-224-shaped sizes 36 to 56 bits (2-bit steps), 24 planted targets each, one session per size (22 sessions, 1,056 runs); unpriced work at 0, 0.1 and 1 GAE | fitted exponent of S: comb 0.455 [0.428, 0.479] vs rho 0.508 [0.481, 0.538] (n-1), comb 0.432 [0.416, 0.447] vs rho 0.510 [0.473, 0.542] (n+1); intervals disjoint at every weight (n-1 by 0.002 at w = 0); pooled charged-ops ratio to rho at w = 0: 0.525 (n-1), 0.367 (n+1); DLPwAI only, not a plain-ECDLP or IC result | 4-core shared cloud host, L0 (operation counts only), two hosts after a replacement; 1,056/1,056 exact replays; 58-62 bits frozen but not run (amendment 3) | [`research/cheon_ecbench_wide_20261106/`](../research/cheon_ecbench_wide_20261106/) |
| 2026-10-22 | [`20261022-ic-generator-orbit`](20261022-ic-generator-orbit/) | ecbench `ic.pipeline_full` on 7 Koblitz curves (n13–n37, per-curve columns of the 2026-10-14 protocol): the lazy orbit IC baseline (#2158) against the orbit-layout pair table (`mitm-frobenius-layout-counted`) and the generator-orbit base with the generator stride (`generator_orbit=1`, `stride-generator`), with `rho-frob`, `rho-strong` and an A/A; 5,760 records, all verified, 4,320 replays identical; validated (VALIDATION.json: independent replay certificate, validator report with 87/87 headlines, rho-frob reference with the §5a band) | layout table 1.02–1.09× cheaper on all 7 curves with identical relations (960/960 run pairs); net 1.26–3.20× over the baseline on all 7, band order holding at w = 0, 0.1, 1; n29 (log₂ r 15.4, c = 1): IC below rho-frob at every band weight (S 0.546/0.611/1.196 vs 1.569; paired 0.366 [0.241, 0.523]), also under a like-for-like band, unresolved when every native unit operation is charged at w; at one column a Frobenius-folded BSGS beating rho-frob's set-up, not a scaling result (gap 1.15× n31, 1.93× n23, 3.89× n37); n19 band not re-priced (no pinned calibration); engineering | 4 vCPU Xeon VM, `ecbench run --cpus none` (L0); counts only | [`research/ecbench_generator_orbit_20261022`](../research/ecbench_generator_orbit_20261022/README.md) ([PDF](20261022-ic-generator-orbit/REPORT.pdf)) |
| 2026-10-18 | [`20261018-k4-gls-v4`](20261018-k4-gls-v4/) | E25: the GLS endomorphism `ψ` (`ψ² = −1`) on the `k = 4` `V₄` line over `F_{p⁴}`: two arms on one GLS curve, one base, one target stream — A, the `V₄` fold (4 points a column), B, the `⟨V₄, ψ⟩` fold (8) — every phase charged in `F_p` multiplications, 16 `⟨±ψ⟩`, negation and unfolded walks per curve; 10 curves, `p = 101`–`397`, `h = 16`; every logarithm and walk verified | `S_A / S_B` `1.35`–`2.67` (median `1.86`); against the matched `⟨±ψ⟩` walk B gains `1.26`–`1.97×` over A at `p ≥ 197`; `S_B / rho` `1.1·10⁴`–`2.7·10⁵`; modelled handover `2^{93.2}` → `2^{88.0}` (engineering, a constant, this family only) | one shared 4-vCPU container, L0; operation counts only | [study](../research/glv_gls_v4_20261018/), [report](../research/glv_gls_v4_20261018/REPORT.pdf), note §9.15–§9.16 |
| 2026-10-18 | [`20261018-k4-v4-line`](20261018-k4-v4-line/) | the `k = 4` index calculus over `F_{p⁴}` end to end, every phase charged in `F_p` multiplications against 16 matched negation walks per curve: E19, the `τ_T` line with the weighted `D₄` solve (10 curves, `p = 53`–`269`), against E24, the full-2-torsion `V₄` line with `S₅` in the invariants of `V₄⁴_0 ⋊ S₄` (weights 2,2,1,1, quotient 64, Macaulay degree 11; 12 curves, `p = 101`–`521`); every logarithm verified | per call `C`: `1.41·10⁹` → `1.66·10⁶` `F_p` multiplications; end to end `S / rho`: E19 `2.6`–`8.8·10⁶×`, E24 `1.3·10⁴`–`1.7·10⁵×` — `35`–`240×` lower at every matched `p`; slope `n^{−0.25}`; modelled handover `2^{116.7}` → `2^{90.1}` (extrapolated) — engineering, a constant; still `≥ 1.3·10⁴×` slower than rho | 4 vCPU cloud container, shared, L0 (operation counts only) | [`research/glv_k4_pipeline_d4_20261017`](../research/glv_k4_pipeline_d4_20261017/) ([PDF](../research/glv_k4_pipeline_d4_20261017/REPORT.pdf)) |





































The [prime-field k-sum tables against a tuned mitm incumbent](20261030-prime-ksum-pooled/README.md) ([report](20261030-prime-ksum-pooled/report.pdf), [graph](20261030-prime-ksum-pooled/ratio.svg)) is not admitted to the results table until it has an independent-host replay and its own `VALIDATION.json`. On 16 fresh prime-order curves (4 a size, 20 to 32 bits, 13,824 verified runs, replay-all audited), with the incumbent re-tuned on separate train curves by the same rule, the k = 5 sum table costs 0.70×, 0.45×, 0.32× and 0.22× the tuned incumbent at w = 0, below it on every curve and at every band weight; toy-tier exponent 0.496 against 0.635. Track: generic decomposition (bounded by √r; cannot beat rho): a ranking of generic recipes on the same instances. Still 5.8–7.3× rho and 6.5–7.6× BSGS. External comparison: not run (no external ECDLP tool was timed; outstanding: PARI/GP `elllog` on the same targets and published rho timings, labelled "published, not reproduced"; the reference tool is an owner decision).

















| 2026-10-22 | [`20261022-algorithm-perf-round2`](20261022-algorithm-perf-round2/) | Identical-output algorithm speedups: Koblitz IC set-up (reused scan buffers, collector index map and field structure built once, Fx-hashed orbit/projection maps, pre-gathered aimed scans, padded SIMD tail) and the prime-field rho walk (negation flip by subtraction, 32-bit Euclid inverse, one key/hash per step); `ic price --single-target` on rule-v3 T01 k0n41/k0n53/k0n61 (15 vs 15 repetitions) and ecbench `rho-32`, `generic-32`, `prime-ic-28` sessions, old and new binary alternated | Koblitz IC set-up 0.80× / 0.92× / 0.90× (collect 0.76–0.90×, collect set-up 0.33–0.37×); `rho.negation` 0.90–0.95× and `rho.plain` 0.94× solve wall (paired); BSGS, kangaroo and prime `ic.pipeline` flat; 1,776 records identical outside timing, 1,428 cross-binary replays reproduced, 30 `ic price` outputs identical, §5a band identical — engineering, no counted result changes | Intel Xeon @ 2.10 GHz (family 6 model 207), 4 vCPU cloud container; `ic` one thread `taskset` pinned; ecbench `--cpus auto --allow-busy` (below L2) | [`research/ecbench_perf_round2_20261022`](../research/ecbench_perf_round2_20261022/README.md) ([PDF](20261022-algorithm-perf-round2/REPORT.pdf)) |
| 2026-10-23 | [`20261023-rho-negation-lanes`](20261023-rho-negation-lanes/) | New method `rho.negation_lanes`: `rho.negation`'s step rule run as `lanes` walks in lockstep on a prime curve, each round's additions sharing one field inversion (Montgomery's trick); every lane's work charged, `field_ops` recording the batched work. Against `rho.negation` (and an A/A copy) in the same binary and sessions, 24/28/32-bit prime-order curves, lanes 8/16/32, 4 sessions per curve | solve wall 0.68× (24-bit, 8 lanes), 0.54× (28-bit), 0.47× (32-bit, 16 lanes) — 1.5–2.1× faster; S 1.04–1.30× rho.negation's (unfinished lanes charged), so not a stronger matched rho in the counted unit; 2,200/2,200 runs verified, 2,200 replays reproduced, A/A 0.99–1.02; also a prefetch for prime IC lane walks (relation phase 0.81× with a 2048-point base, 0.93× with 512; 108/108 records identical, cross-binary replays) | Intel Xeon @ 2.10 GHz (family 6 model 207), 4 vCPU cloud container, `--cpus auto --allow-busy` (below L2) | [`research/ecbench_rho_lanes_20261023`](../research/ecbench_rho_lanes_20261023/README.md) ([PDF](20261023-rho-negation-lanes/REPORT.pdf)) |















































**Unadmitted diagnostic, 2026-10-27:** [Twist-derived progression bases](20261027-twist-progression/README.md).
The fixed 880-cell run has 751 accepted outputs, 105 cooperative caps and 24
underfilled bases. Helper/direct median is 0.8937482746077081 Ir on 124 admitted
pairs, but helper/group median is 2.3585326491871; companion/direct median is
1.352375384073076 on 38 pairs. Intel Xeon Platinum 8573C, KVM, L0; no admitted
time, GAE or full IC. [Study and inspected reports](../research/twist_routes_1_3_20261021/reports/progression-20261027/RESULTS.md).
This indexes diagnostic artifacts only; full generic protocol binding remains
rejected and no validated table row or leaderboard promotion is added.

**Unadmitted diagnostic, 2026-10-26:** [Twist controls and full finite-worker probes](20261026-twist-controls/README.md). Ordinary group MITM is cheaper in every completed polynomial comparison; the B8 twenty-configuration control records median group/direct ratio 0.11239 in simulated guest instructions Ir. Given-map transfer BSGS loses all 24 targets. All 560 box-cost cells are retained, including 146 cooperative-budget failures. Intel Xeon Platinum 8573C, managed Linux x86_64, L0; no admitted time, GAE or full IC. [Study and inspected reports](../research/twist_routes_1_3_20261021/reports/continue-20261026/RESULTS.md). This paragraph indexes diagnostic artifacts only; it adds no validated row or leaderboard promotion.







**Unadmitted diagnostic, 2026-10-25:** [Twist E26 encoding pilot](20261025-twist-block-encoding/README.md) records 631 bounded solver cells and one fixed p=59 instruction comparison. Native one-process totals are direct 2,431,742, eight-branch helper 2,458,250 and pair invariants 1,847,549 simulated guest instructions Ir. These exclude construction and complete IC; stock-msolve results are separate and the invariant encoding exceeds direct there. Intel Xeon Platinum 8573C, managed Linux, L0. [Study report and inspected PDF](../research/twist_routes_1_3_20261021/reports/block-20261025/RESULTS.md). This paragraph indexes diagnostic artifacts only; it adds no validated benchmark row, matched-rho result or leaderboard promotion.






| 2026-10-23 | [`20261023-volcano-gap-speedups`](20261023-volcano-gap-speedups/) | Speed-ups to the deep-volcano prime-gap study, outputs identical before and after: ecbench `rho.negation` against the new `rho.negation_lanes` (32 lockstep walks, one batch inversion a round) paired in one session on 48 curve models × 4 targets × 3 rounds (r ≈ 2^40.8); external `ca solve --alg rho` (cryptanalysis 1aa48b5) on the same targets; `ecbench plan` registry cache; Jacobian/Montgomery cross-gap N-isogeny; sharded sessions | rho median solve **362 → 155 ms** (wall ratio 0.419 [0.417, 0.421]), 294 → 119 ns per counted op; counted cost **+2.5%** [2.1, 2.9]% (no GAE improvement); external `ca` 58 ms / 45 ns per op, so the lanes walk is still **≈ 2.6× slower** than the fastest rho at hand; plan 96.6 → 0.31 s (plan byte-identical); N-isogeny set-up 0.154 → 0.047 s on 1 CPU (map: no gain on 1 CPU, 2.95× on 4 threads); 6840-run measurement span 2120 → 734 s (records identical; total CPU time rose) | Intel Xeon @ 2.10 GHz, 4 vCPU shared VM, L1/L2 (rho), pinned `taskset` (timings) | [study](../research/deep_volcano_prime_gap_20261022/speedups-20261023/README.md) ([PDF](20261023-volcano-gap-speedups/report.pdf), [run report: rho](20261023-volcano-gap-speedups/run-report-rho-lanes.pdf), [run report: sharded](20261023-volcano-gap-speedups/run-report-sharded.pdf)) |











































































The [tuned GAE record awaiting admission](TUNED_GAE_UNADMITTED_20261021.md)
preserves its original benchmark row and links to the retained study artifacts.


The [retained Weil weighted decomposition entry](WEIL_UNADMITTED_20261021.md) is outside the admitted table pending validation artifacts.








| 2026-10-19 | [`20261019-n83-padd-rank-stage`](20261019-n83-padd-rank-stage/) | N83 K1120/root11 one-target cold pipeline, current producer (A/A twice) vs `KIC_RANK_SOLVE=padd` (rank-stage partner roots by point addition, ported from cryptanalysis #970), 20 points (5 sealed + 15 new), fresh process per arm, 60 same-point strong-rho draws | cold 119.899 → 107.412 s, paired saving 12.487 s [12.248, 12.723] (ratio 1.1163); rank stage 69.621 → 57.096 s, 1.2194x [1.2155, 1.2233] (kill threshold 1.2 not triggered); A/A 0.9983 / 0.9968; relations, rank, scalars, factor base identical on all 20 points; cold IC/rho 58.9 [50.3, 70.3] → 52.8 [45.0, 63.2] (IC 4 threads, rho 1); a = 1 curve only, no ECC2K-130 extrapolation | GitHub ubuntu-24.04, 4 vCPU AMD EPYC, 16 GiB, Actions run 39296352594 (one runner allocation) | [`research/n83_padd_rank_20261019`](../research/n83_padd_rank_20261019/), [report](../research/n83_padd_rank_20261019/RESULT.md) |



















































































The [retained N83 holdout and follow-up reports](N83_FINAL_HOLDOUT_UNADMITTED_20261021.md)
remain outside this table pending validation admission.
The [retained root11 integration wording](N83_ROOT11_UNADMITTED_20261021.md)
remains outside this table; the parent’s pre-gate row groups are preserved exactly.
The [retained late N83 stack wording](N83_LATE_STACK_UNADMITTED_20261022.md)













































The [legacy N83 evidence awaiting validation](N83_LEGACY_UNADMITTED_20261021.md) preserves rows excluded from this admitted index.


| 2026-10-15 | [20261015-ecbench-leads](20261015-ecbench-leads/) | Versioned chained-system shape; ordinary IC at both widths; direct/Frobenius tables; fresh prime-target base balance | 373 attempts: 336 verified, 36 exhausted, 1 legacy-width error; all 336 verified and 37 unsuccessful outcomes replayed; degree37 four/eight-column counted quotient 3.271426, eight-column/rho 9.012705; native work unpriced, no full-cost or wall claim | AMD EPYC9V45 VM, L0 | [findings](../research/ecbench_leads_20261015/FINDINGS.md), [report](../research/ecbench_leads_20261015/REPORT.md), [PDF](../research/ecbench_leads_20261015/REPORT.pdf) |
| 2026-10-14 | [20261014-ecbench-ten-questions](20261014-ecbench-ten-questions/) | all ten EC index-calculus research tracks; public prime/binary/Koblitz points, matched rho/A/A, exact construction and cover controls | 937 attempts:867 verified,69 exhausted,1 N83 width error; all867 verified counts and70 failure outcomes/counts replay; partial counted GAE/S, no full-cost or wall claim | AMD EPYC9V45 VM, L0 | [study and source-linked report](../research/ecbench_open_questions_20261014/REPORT.md), [PDF](../research/ecbench_open_questions_20261014/REPORT.pdf) |










The [controlled compiled-map comparison](20261115-hec-tensor631/) verifies all twenty cells but fails its frozen stability qualification: baseline-A max/min 1.426 exceeds 1.25. A/A medians pass; the observed 1.146 ratio is unqualified and the 10x gate fails. Phase data show section work is minor and repeated generation/reconstruction remain material. No cold end-to-end claim. [Record](records/20261116T0351Z-hec-tensor631.json) [pcc:unverified].

The [production section-shortcut comparison](20261115-hec-jetfree631/) verifies all ten cells but demonstrates no stable speedup: median previous-direct/production ratio 0.930, with strong run-order drift in both arms. The registered 10x gate fails. Component accounting only; separate from the prior 1.621x cohort and outside admitted results. [Record](records/20261116T0331Z-hec-jetfree631.json) [pcc:unverified].

The [F631 inverse component comparison](20261115-hec-inversecost631/) verifies all ten cells. Direct symmetric inversion has median 1.503780 s versus ordered 2.437092 s, a derived 1.621x component gain; the 10x gate fails. Quotient setup and public-coordinate preparation are reused outside the timer. Shared ARM host, unvalidated producer evidence; no cold end-to-end gain or admitted leaderboard change. [Record](records/20261116T0314Z-hec-inversecost631.json) [pcc:unverified].

The [15 November complete-cold genus-3 quotient comparison](20261115-hec-coldcost13/)
([PDF](20261115-hec-coldcost13/REPORT.pdf)) remains outside the admitted table.
All 20 cells recover and verify scalar 183049. Cold median 1.780975 s versus
best existing Compact median 0.797166 ms gives best/cold 0.000447601; the
registered 10x criterion fails. Local ARM L0, unisolated producer observations
pending independent validation. [Record](records/20261115T1859Z-hec-coldcost13.json)
[pcc:unverified].

The [15 November zero-core genus-2 cold pilot](20261115-hec-zero-core-cold/)
([PDF](20261115-hec-zero-core-cold/REPORT.pdf)) remains outside the admitted table.
Six targets recover; six gates and 102 cold timed children pass. Z1 passes and
the Z2 10x criterion fails. Fastest-existing/zero-core fixture medians are
0.245 and 0.362, favoring existing controls. Local ARM L0, A/A maximum 1.091;
producer observations pending independent validation [pcc:unverified].

The [15 November complete point-sieve cold pilot](20261115-hec-point-cold/)
([PDF](20261115-hec-point-cold/REPORT.pdf)) remains outside the admitted table.
All18targets recover and18gates/306cold cells pass checks; E8passes and E9fails.
Fastest-existing/point-lazy fixture medians0.066–0.430favor existing controls.
Local ARM L0, A/Amax2.923; producer observations pending independent validation

The [15 November linear-denominator hyperelliptic cold screen](20261115-hec-linear-cold/)
([PDF](20261115-hec-linear-cold/REPORT.pdf)) is retained outside the admitted table.
All18target gates and288cold cells pass; exact-work specialization/generic median
runtime ratios are1.46–3.02x, while ratios against the fastest existing arm are
0.70–1.43x. The10xpilot criterion fails. Local ARM L0, A/Amax2.55x; producer
observations pending independent validation [pcc:unverified].







The [14 November hyperelliptic IC follow-ups](20261114-hec-followups/)
([PDF](20261114-hec-followups/REPORT.pdf)) record the hybrid residual solver, direct squarefree
oracle and bounded genus-4 0/1/2-large-prime baseline. All 660 paired answers and 36 LP arms pass
their checks. Median Hybrid/Fast solve ratio is 0.50–0.78 at genus2 p>=503; the direct oracle
misses its threshold at genus4 p31, so the reference stays default. Unvalidated local L0 timing;
external comparison not run. Record: `20261114T2210Z-hec-followups`.

The [13 November native hyperelliptic IC engine and solver](20261113-hec-native-ic/)
([PDF](20261113-hec-native-ic/REPORT.pdf)) keeps documentary PDF/SVG/PNG copies of an engineering
before/after on round eight's genus 2–4 rows, eleven rows at five seeds each. The rows are named by
equation, since ICV1 covers elliptic curves only. Record: `20261114T0356Z-hec-native-ic`.

- **Solver.** The S2a sparse solver makes the same pivots and the same multiplications mod ℓ as the
  S1 solver on all 55 (row, seed) pairs. At genus 2, p ≥ 503, its solve is 3.19–3.44× faster.
- **End to end.** The native engine with S2a is 7.6–13× faster than the BigUint engine at genus 2,
  12.6–18.6× at genus 3 and 16.7–18.9× at genus 4. These are wall-time ratios of means, post hoc.
- **External comparison: not run.** No open hyperelliptic-IC implementation is known.
- **Unvalidated.** The run used one L0 development host and measured wall clock only. There is no
  `VALIDATION.json` and no matched rho, so it remains outside the admitted table. [pcc:unverified]

Source of truth:
[`research/hec_ic_speedup_20261113/`](../research/hec_ic_speedup_20261113/reports/run-20261114T0356Z/).

The [14 November S2b dense step-column block](20261114-hec-s2b-dense-solve/)
([PDF](20261114-hec-s2b-dense-solve/REPORT.pdf)) keeps documentary PDF/SVG/PNG copies of a second
solver change on the same eleven rows, five repeats of five seeds each. Record:
`20261114T2233Z-hec-s2b-dense-solve`.

- **Exactness.** `Solver::Dense` gives the same `k`, trials, relations and solve rounds as S2a on all
  275 runs; all 550 solves check `k·D₁ = D₂`.
- **Solve.** At genus 2, p ≥ 503, the median paired S2a/Dense solve ratio is 4.04–5.75×, and the solve
  falls to 18–26% of native wall time. Dense does 2.5–52% more multiplications mod ℓ there; the gain
  is memory layout.
- **External comparison: not run.**
- **Unvalidated.** The host was shared (load average 81–95), not L0, and only wall clock was measured.
  There is no `VALIDATION.json` and no matched rho, so it remains outside the admitted table.
  [pcc:unverified]

[`research/hec_ic_speedup_20261113/`](../research/hec_ic_speedup_20261113/reports/run-20261114T2233Z/).

The [14 November S3 inversion hygiene](20261114-hec-s3-inversion-hygiene/)
([PDF](20261114-hec-s3-inversion-hygiene/REPORT.pdf)) keeps documentary copies of the first T2
slice. Record: `20261115T0426Z-hec-s3-inversion-hygiene`.

- **Exactness.** The old and new builds give identical stream hashes and identical runs.
- **Counts.** Field inversions per walk step fall from 6.5–9.0 to 3.0–4.5. Per genus-3/4 oracle call
  they fall from 9.4–16.2 to 3.6–5.2. The ≤ 5 bar fails on two genus-4 rows.
- **Timing: not determined.** The A/A floor failed in both sets, at load average 50–401.
- **Unvalidated.** This was a shared host. There is no `VALIDATION.json`, so the slice stays outside
  the admitted table. [pcc:unverified]

[`research/hec_ic_speedup_20261113/`](../research/hec_ic_speedup_20261113/reports/run-20261115T0426Z/).






































| Date | Documentary run outside admitted table | Headline measurement | Host and isolation | Study record |
| --- | --- | --- | --- | --- |
| 2026-11-16 | [N83 K600 zero-trial preflight](20261116-n83-k600-zero-trial-preflight/) ([run PDF](20261116-n83-k600-zero-trial-preflight/run-report.pdf), [results PDF](20261116-n83-k600-zero-trial-preflight/results-report.pdf), [SVG](20261116-n83-k600-zero-trial-preflight/diagram.svg), [150 dpi PNG](20261116-n83-k600-zero-trial-preflight/diagram.png)) | One native outer wall 4,040.215208 ms; external second-resolution endpoints span 5 s; cgroup peak 105,897,984 B of a 4,294,967,296 B limit; 0 trials, relations and SAT calls; no comparative ratio | Shared macOS ARM64 host, native supervisor plus Linux ARM64 container, one CPU, 4 GiB, no swap, no network; resource-capped preflight, not isolation-tier IC comparison | [Source-linked report and raw run receipts](../research/koblitz_n83_factor_base_sweep_20261008/reports/run-20261116-k600-preflight/attempt-6-zero-trial-pass/REPORT.md) |

This row records a passed source/input/resource preflight. It does not report a
factor-base search result, cold one-target IC runtime or matched rho. It is
outside the admitted results table because it has no cryptographic outcome or
paired reference. The earlier stopped attempts and setup builds remain in the
study records.

The [16 November N83 K600 host-native supervisor build](20261116-n83-k600-mac-supervisor-build/)
([run PDF](20261116-n83-k600-mac-supervisor-build/run-report.pdf),
[results PDF](20261116-n83-k600-mac-supervisor-build/results-report.pdf),
[SVG](20261116-n83-k600-mac-supervisor-build/build-intervals.svg),
[150 dpi PNG](20261116-n83-k600-mac-supervisor-build/build-intervals.png))
records one shared macOS ARM64 setup build with Rust 1.99.1 and one Cargo
job. The complete wrapper interval was 1,531 s by UTC endpoints; Cargo
reported 1,530 s. The executable digest, 51 disk samples and terminal exit
are in the [source-linked study report and raw receipts](../research/koblitz_n83_factor_base_sweep_20261008/reports/run-20261116-k600-preflight/attempt-3-mac-supervisor-build/REPORT.md).
There is one sample per interval and no comparative ratio. This is a
documentary setup measurement outside the admitted results table; it does
not report relation yield, rank, descent, matched rho or cold one-target IC
cost.

The [16 November N83 K600 source-matched charged build](20261116-n83-k600-charged-build/)
([PDF](20261116-n83-k600-charged-build/run-report.pdf),
[SVG](20261116-n83-k600-charged-build/build-cost.svg),
[150 dpi PNG](20261116-n83-k600-charged-build/build-cost.png))
records one Linux ARM64 setup build on a shared local macOS host with a hard
12 GiB container cgroup. The outer interval was 2,978 s; Rust, solver and
runtime-image stage intervals to receipt start were 1,540.905, 523.518 and
199.725 s. All stages, image/source hashes and cleanup passed. There is one
sample per interval and no comparative ratio. The [study report and raw
receipts](../research/koblitz_n83_factor_base_sweep_20261008/reports/run-20261116-charged-retry/attempt-6-build-success/REPORT.md)
are authoritative. This documentary setup timing has no relation, rank,
descent, matched rho or cold one-target IC result, and therefore remains
outside the admitted results table under the validation gate.

The [15 November N83 K600 v3 local-store construction control](20261115-n83-k600-v3-local-custody/)
([PDF](20261115-n83-k600-v3-local-custody/REPORT.pdf),
[SVG](20261115-n83-k600-v3-local-custody/custody-flow.svg),
[150 dpi PNG](20261115-n83-k600-v3-local-custody/custody-flow.png))
records one primary GF(2^83) base construction and independent local-store
import: 600 signed-Frobenius columns, 99,600 points, and an exact match to
the historical 3,025,798-byte compressed object. Construction took
1,102.783 ms; generic replay took 753.807 ms; local publish and fresh pull
took 36.091 and 22.700 ms; the producer's in-process wall was 1,963.477 ms.
These are single-sample L0 diagnostics on a shared macOS arm64 Darwin 27.2.0
host, with no comparative ratio. The [study result and raw receipts](../research/koblitz_n83_factor_base_sweep_20261008/verification/k600-v3-local-custody-20261115/RESULT.md)
are the source of truth. No relation search, matched rho or cold IC total
runtime was measured, so this documentary record remains outside the admitted
table; the temporary file store was not an S3 publication.
The repository bot subsequently archived the object and PNG to its configured
S3 artifact store; the [fresh GET and hash addendum](../research/koblitz_n83_factor_base_sweep_20261008/verification/k600-v3-local-custody-20261115/S3_CUSTODY_ADDENDUM_20261115.md)
records that later custody event without changing the run's scope.

The [15 November K600 native read-only S3 adoption](20261115-k600-s3-adoption/)
([PDF](20261115-k600-s3-adoption/RUN_REPORT.pdf),
[SVG](20261115-k600-s3-adoption/timings.svg),
[150 dpi PNG](20261115-k600-s3-adoption/timings.png)) preserves the separate
custody control against the exact 3,025,798-byte archived object. Two fresh
GETs from distinct empty caches and native v3 imports passed, each replaying
99,600 points and 600 representatives. Shared Darwin arm64 L0 diagnostics:
S3 pulls 2099.774 and 2166.021 ms; generic replays 767.248 and 765.460 ms;
in-process walls 2907.904 and 2973.111 ms. The [study report and raw receipts](../research/koblitz_n83_factor_base_sweep_20261008/verification/k600-v3-s3-adoption-20261115/RUN_REPORT.md)
are authoritative. This custody measurement has no relation, rank, descent,
cold IC total or matched rho, so it remains outside the admitted results table.






































































































































































































































































































































































































































































































































































































































































































































































































































































































































































































































































































































































































































































































































































































































































































































































































































































































































































































































































































































































































































































































































































































































































































































































































































































































































































































































































































































































---


































































































































































































































































































































































































































































































































































































































































































































































































































































| 2026-11-17 | Vieta half-GCD: full factor-base construction + query | word62/m16384 conditioned n=6: half8.072s vs Euclid/Newton4.944s vs schoolbook12.448s query; diagnostic clocks only; seed-registration360/60 failures retained | AMD EPYC9V74 KVM, CPU4, belowL2 | [study](../research/vieta_coset_rust_20261115/speed-20261117/RESULTS.md) · [PDF](20261117-vieta-half-gcd-cold-speed/report.pdf) |

### 20261130-conductor44-probe-l0 — diagnostic, outside admitted table

[pcc:unverified] Independently checked44-bit auxiliary quotient/nonkernel image/exact prime-order dual kernel and3-point dual input. One1-image native map,1359.769s wall,n1,L0 unadmitted; no timing ratio or priced bit-work. Source/field/curve scopes remain distinct from pending full44dual/endpoints and original80 goal. [Evidence and inspected PDF/graphs](20261130-conductor44-probe-l0/README.md).

- 2026-11-30 — [Fixed80-prime/239-bit-field endpoint segment](20261130-conductor80-field239-endpoints-l0/): CENSORED by1800s cap,4080complete raw JSON rows retained including a partial round. Both new239/244-bit fields and32target panels independently point-qualified. Full six measured rounds/GP timed-output replay pending; L0 clocks unadmitted, q32/ell80, global End proof review/conventional80 model open.

Requalified retained endpoint counts (outside the admitted speed table):
[degree-311 / Round72, record 1716Z](20261130-p192-degree311-round72-requalified/README.md).
Supplementary native checks bind 1,213 files and reject all four mutations;
72 replayed solver outputs and 36 identical endpoint ledgers retain six planted
recoveries with added transport work. The first invalid record remains intact.
Exact counters only; no timing ratio, S-score or external performance comparison.

- 2026-11-30 — [Fixed80-prime/field239 complete matched endpoint panel](20261130-conductor80-field239-endpoints-resume-b-l0/): 6762rows,1372recovered logs,301056scalar calls,2240paired cores and both independent GP replays PASS; L0 timing INVALID/unadmitted. All32targets/six measured rounds/7scalars retained; q32bits, ell80bits. Censored predecessor preserved; global End proof review/conventional80 model open.

Signed base-x dispatcher and CM carrier counts (outside the admitted speed table):
[record1749Z](20261130-p192-degree311-basex-carrier/README.md). Complete48-point
F49 signed census,45P192 calls and five transported carrier points match their
references; fresh O2 replay and eight corruption controls pass. ActualR6 core
938M/934A/1I, with scaling and both guards separate. No equivalent-cost ratio,
external performance comparison or full-order scalar extraction is claimed.

Guarded polynomial-jet counts (outside the admitted speed table):
[record1815Z](20261130-p192-degree311-guarded-jet/README.md). Actual P192 core
938M/934A/1I to645M/632A/1I, retaining scaling and both guards; toy finite cost
increases14M/10A to29M/16A. Complete signed scopes, fresh replay, eight corrupted
copies and an on-curve wrong-derivative control qualify. No timing ratio,
external performance comparison or full-order scalar extraction is claimed.

- 2026-11-30 — [Field244 full endpoint panel and161/239/244-bit-field comparison](20261130-conductor80-field244-endpoints-v2-a-l0/):6762rows/1372recoveries/301056scalar calls/2240paired cores per field; both GP replays PASS. Six measured rounds,32targets and seven64-call scalar batches retained. Field244 one fresh process; L0 timing INVALID/unadmitted, fixed ell80/q32, global End proof review/conventional80 coefficients open.
