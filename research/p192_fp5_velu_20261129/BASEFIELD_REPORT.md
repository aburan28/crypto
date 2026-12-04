---
title: "P-192 degree-311: base-field polynomial evaluation"
date: "2026-11-29"
geometry: margin=20mm
fontsize: 10pt
papersize: a4
---

The implemented kernel-polynomial evaluator took median **162.265 microseconds
of thread CPU per full-point call**, versus 2,193.284 microseconds for the
unchanged trace evaluator in the same run. Over nine interleaved rounds,
median paired trace/polynomial ratios were **13.022 in CPU** and **12.999 in
wall time**. All six identical-arm controls passed. All 28 signed P-192
fixtures and the exact target-curve polynomial identity passed.
[pcc:unverified]

## Representation and exact checks

The source, destination and degree-311 isogeny are the same as the qualified
map in PR #5686; source identity is `EC1P192Cp192h20829656e5e9`.
The source coefficient, field polynomial $Z^5-Z-8$, order-311 kernel
and Frobenius eigenvalue 6 are unchanged. Construction uses extension-field
arithmetic. The new **per-point evaluation uses only Fp arithmetic**.

For the 155 sign-paired kernel abscissae $u_i$, construct
$D(X)=\prod_i(X-u_i)$ and check all 156 coefficients descend to Fp. With
$f=X^3+aX+b$, $s=\sum_i u_i$, $L=D'/D$, $S_2=L^2-D''/D$ and
$S_3=L^3-\frac32 L D''/D+\frac12D'''/D$, the normalized map is

$$R=311x-2s-2f'L+4fS_2,\qquad
R'=311-2f''L+6f'S_2-8fS_3,$$

$$(x,y)\longmapsto(R(x),yR'(x)).$$

Four Taylor coefficients of $D(x+h)$ are evaluated together by Horner's
rule. One inversion of $D(x)$ supplies the quotients. Infinity and valid
source points with $D(x)=0$ map to infinity; noncanonical, extension-field
and off-curve inputs are rejected. This is standard odd-kernel Vélu–Kohel
arithmetic. The exact Sage source/formula citation is pinned in
`BASEFIELD_PROTOCOL.md`; no novelty or fastest-implementation claim is made.

![Construction, certificate and measured evaluation. Source: native result and operation counters.](basefield-flow.png){width=100%}

The runner constructs $N=RD^2$ and $M=N'D-2ND'$, of degrees 311 and 465,
and checks the coefficient identity

$$fM^2-N^3-a'ND^4-b'D^6=0.$$

It retains all coefficients of $D,N,M$ and rejects a mutation of the constant
coefficient of $M$. This is an exact finite-field polynomial check in the
native implementation. It checks the target equation; it is not an independent
implementation replay or a formal proof of all map properties.
[pcc:unverified]

Full-point checks compare original, paired, trace and polynomial outputs at
scalars 1,2,3,5,8,13,17,19,23,31,47,89,127,257 and both signs. Eight additive
pairs, infinity and four rejection controls pass. The prior six positive
fixtures also reproduce their pinned images. Five release tests pass, with
expanded exhaustive F7 polynomial-map and rational-kernel controls. Existing
subgroup-preservation arguments apply to this same normalized map; no
Round-72 extractor is added.

\newpage

## Per-query measurements and accounting

All 28 nonzero qualification inputs record **632 base additions/subtractions,
648 base multiplications including constant scales, one base inversion**, and
zero extension-counter increments. Inversion is one opaque modular exponentiation;
its internal multiplications, allocation, integer reductions and comparisons
are not expanded by this counter. Timings include actual per-call guards,
counters and allocation. These counts are not a complete physical cost model.
[pcc:unverified]

| Arm | CPU minimum | CPU median | CPU maximum | Wall median |
|---|---:|---:|---:|---:|
| Trace A | 2,062.807 | 2,193.284 | 2,446.488 | 2,194.468 |
| Trace B | 2,040.882 | 2,257.210 | 2,587.111 | 2,267.506 |
| Polynomial A | 156.242 | 162.265 | 192.995 | 162.288 |
| Polynomial B | 156.624 | 161.585 | 180.721 | 162.090 |
| Rust Fp affine addition | 15.854 | 16.763 | 17.506 | 16.786 |
| OpenSSL projective A | 0.472 | 0.514 | 0.538 | 0.514 |
| OpenSSL projective B | 0.476 | 0.502 | 0.641 | 0.502 |
| OpenSSL addition + encoding | 7.981 | 8.227 | 8.733 | 8.226 |

Values are microseconds per call, nine batches per arm. Ranges are observed
min–max, not confidence intervals. Median paired trace/polynomial CPU ratio
is 13.021889, range 11.419549–15.077091; wall ratio is 12.998551, range
11.393915–16.196936. These are per-round ratios, not ratios of marginal medians.
[pcc:unverified]

![Recorded thread CPU costs, logarithmic axis; median with observed min–max. Source: basefield/local-20261129-a/result.json.](basefield-cpu.png){width=86%}

Each trace batch makes 24 calls; polynomial batches 768; Rust affine and
OpenSSL affine batches 6,144; OpenSSL projective batches 24,576. One warm-up
per arm precedes nine rotated/reversed rounds. Every fixture's last output is
checked after every batch. The six-input timing workload is unchanged.
OpenSSL 3.5.7 is a different optimized arithmetic backend: projective excludes
normalization; the affine arm includes uncompressed encoding. No external
implementation of the same degree-311 map was run. OpenSSL is an addition
reference only; no cross-run multiplication of speed ratios is used.

\newpage

## Controls, setup and scope

![All three duplicate-arm controls pass for both clocks. Shading is the frozen individual interval; median bounds were checked separately.](basefield-aa.png){width=100%}

The frozen gate requires median A/B in [0.90,1.10] and every paired ratio in
[0.75,1.25]. All six controls pass. Native execution completed once, exit 0,
with no correction or retry. This comparison tests a new evaluator; the
failed trace wall A/A from PR #5719 remains unchanged in its original record.

The CPU0 wrapper observed zero other-process CPU seconds and
`contended:false` across 7.430 seconds. Host: Xeon Platinum 8573C KVM,
Linux 6.18.57, five visible CPUs with quota four. It moved 1,149 threads;
44 could not be moved and PSI was unavailable. This supports the stated
local comparison, with partial host observability; no L2 admission is claimed.
Native end VmHWM was 5,884 KiB; wrapper maximum RSS was 14,208 KiB over a
different lifecycle interval. Neither is per-map allocation or E4 memory cost.

| Setup/validation stage | Thread CPU ms, one observation |
|---|---:|
| Reference JSON | 0.881 |
| All field candidates / Frobenius matrix | 17.789 |
| Source guards / extension order | 3.039 |
| Kernel construction | 66.482 |
| Kernel enumeration / map preparation | 25.757 |
| Polynomial construction / descent | 48.382 |
| Exact identity and mutation check | 536.582 |
| Extended full-point qualification | 955.624 |
| Timing fixtures / addition reference | 242.015 |
| OpenSSL context / inputs | 0.598 |
| Entire harness setup, including snapshots/assertions | 1,898.534 |

All these stages are excluded from per-call intervals and explicitly retained.
The total is a harness observation, including validation, not a repeated cold
setup distribution. Polynomial setup is additional reusable work; it is not free.

The native conditional CPU model gives polynomial/addition costs of 9.963
(Rust affine), 322.418 (OpenSSL projective), and 20.092 (OpenSSL affine).
For one such addition per ordinary step, a call every m steps has extra
CPU fraction K/m: the respective median-based ceilings for 1% are
997, 32,242 and 2,010. These are conditional calculations, excluding setup
amortization, carrier updates, return maps, routing and mixing. They do not
optimize cadence or distinguished-point frequency. [pcc:unverified]

Correctness controls, exact coefficient identity, base-field query counts and
local CPU/wall comparison are complete at this scope. The subsequent separate
GMP replay is documented in replay/REPORT.md. External review, same-map external
timings, return/carrier/walk costs and Round-72 remain open. Raw evidence is `basefield/local-20261129-a/`; source commit
`06eb2b83741b` and all input hashes are retained. The record suffix is
`20261129T2219Z-p192-degree311-basefield-local`. The benchmark entry and daily
exporter reproduce these measurements. Git custody is retained; no S3 upload
or official PCC promotion is asserted. A labeled diagnostic panel copies the
measurements into the scoreboard and leaderboard; ranked IC results are unchanged.
