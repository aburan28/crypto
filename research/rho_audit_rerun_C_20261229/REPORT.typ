#set page(paper: "a4", margin: 2cm, numbering: "1")
#set text(size: 10pt, font: "DejaVu Sans")
#set par(justify: true)
#show heading: it => block(above: 1.1em, below: 0.6em)[#text(weight: "bold")[#it.body]]

#align(center)[
  #text(size: 15pt, weight: "bold")[Plan C rerun: GHS-weak B0/B2 against a batched negation rho]
  #v(0.2em)
  #text(size: 10pt)[research/rho_audit_rerun_C_20261229 #sym.dot.c 2026-12-29 #sym.dot.c source commit `1fa2f029432161aa2c90de1a80b0a70673c71df2`]
  #v(0.1em)
  #text(size: 9pt, style: "italic")[Every sentence with a number is an unverified assertion. No pcc claim id was signed.]
]

= Verdict

*NOT DECIDED BY BATCHING* for row 16, and the batching lever itself is dead. [pcc:unverified]

Advancing the `rho_neg` walk in L lockstep lanes with one Montgomery simultaneous inversion per
round does not make the matched rho reference measurably cheaper. The strong-rho factor
$phi$ = M-eq(`rho_neg`) / M-eq(best batched arm) is 1.040 [0.974, 1.115] at q = 991, 0.894
[0.808, 0.983] at q = 2011, 1.087 [0.969, 1.238] at q = 4051, 0.977 [0.884, 1.078] at q = 8191,
1.084 [0.963, 1.231] at q = 16363 and 1.038 [0.916, 1.186] at q = 32719. Every point lies inside
the A/A spread of #sym.plus.minus 0.211 measured on this host, and at q = 2011 the batched arm is
slower, its interval entirely below 1. [pcc:unverified]

The cells the audit put at risk through the negation map (row 28, whose published reference is
plain rho) do move, by the negation map alone and by less than the audit's assumed factor
F = 1.7 to 2.3: M-eq(`plain`) / M-eq(best batched) is 1.17 to 1.57 across the panel. No cell is
reversed; two move from SURVIVES to UNRESOLVED. [pcc:unverified]

#figure(image("figure.svg", width: 100%), caption: [
  (a) what batching buys against `rho_neg`, with the A/A band and the audit's assumed 1.2 to 1.6;
  (b) the calibration control, mean steps over $sqrt(ell)$ against $sqrt(pi\/4)$ = 0.886;
  (c) the published cells repriced against the batched rho. [pcc:unverified]
])

= Repriced cells

#table(
  columns: (auto, auto, auto, auto, auto, auto, auto),
  align: (center, center, center, right, right, right, left),
  stroke: 0.4pt + luma(180),
  table.header([*row*], [*arm*], [*ref*], [*q*], [*published w=0*], [*repriced w=0*], [*verdict*]),
  [16], [B0], [neg], [991], [2.237], [2.328 [1.960, 2.756]], [UNRESOLVED (same)],
  [16], [B0], [neg], [2011], [1.822], [1.629 [1.346, 1.964]], [UNRESOLVED (same)],
  [16], [B0], [neg], [4051], [1.188], [1.292 [1.054, 1.614]], [UNRESOLVED (same)],
  [16], [B0], [neg], [8191], [0.909], [0.888 [0.736, 1.083]], [UNRESOLVED (same)],
  [16], [B0], [neg], [16363], [0.706], [0.765 [0.619, 0.960]], [SURVIVES (same)],
  [16], [B0], [neg], [32719], [0.482], [0.501 [0.397, 0.642]], [SURVIVES (same)],
  [16], [B0], [plain], [991], [1.688], [1.976 [1.582, 2.461]], [REVERSED (same)],
  [16], [B0], [plain], [2011], [1.081], [1.344 [1.082, 1.675]], [UNRESOLVED (same)],
  [16], [B0], [plain], [4051], [0.735], [1.107 [0.862, 1.415]], [*SURVIVES #sym.arrow UNRESOLVED*],
  [16], [B0], [plain], [8191], [0.477], [0.694 [0.570, 0.844]], [SURVIVES (same)],
  [16], [B0], [plain], [16363], [0.384], [0.603 [0.470, 0.781]], [SURVIVES (same)],
  [16], [B0], [plain], [32719], [0.334], [0.406 [0.322, 0.516]], [SURVIVES (same)],
  [28], [B2], [plain], [991], [0.791], [0.925 [0.754, 1.136]], [*SURVIVES #sym.arrow UNRESOLVED*],
  [28], [B2], [plain], [2011], [0.434], [0.540 [0.435, 0.670]], [SURVIVES (same)],
  [28], [B2], [plain], [4051], [0.257], [0.388 [0.300, 0.499]], [SURVIVES (same)],
  [28], [B2], [plain], [8191], [0.153], [0.222 [0.181, 0.271]], [SURVIVES (same)],
  [28], [B2], [plain], [16363], [0.103], [0.162 [0.127, 0.209]], [SURVIVES (same)],
  [28], [B2], [plain], [32719], [0.082], [0.099 [0.079, 0.126]], [SURVIVES (same)],
)

A verdict uses the #sym.section 5a band rule: ranked only where the order holds at w = 0 and w = 1.
Distance remaining to the strongest rho measured here, point IC/rho at w = 0 against the
`lanesQ`-batched `rho_neg`: row 16 B0 is 1.29 times above rho at q = 4051, 0.89 at q = 8191, 0.77
at q = 16363 and 0.50 at q = 32719; row 28 B2 is 0.93 at q = 991, 0.54 at q = 2011 and 0.10 at
q = 32719. [pcc:unverified]

= Predictions scored

- *P1, identity control: confirmed exactly.* 240 paired (q, seed, i) comparisons over
  q #sym.in {991, 2011, 4051, 8191}, seeds 1 to 3; both `lanesK1` and `lanesQ1` agree with
  `rho_neg` in all 15 counted and structural fields, 0 mismatches. [pcc:unverified]
- *P2, calibration: confirmed.* `rho_neg` steps over $sqrt(ell)$ is 0.960, 0.866, 0.913,
  0.894, 0.887, 1.013 at q = 991 to 32719, against $sqrt(pi\/4)$ = 0.886. No arm was
  excluded by the frozen calibration rule. [pcc:unverified]
- *P3, the audit's "near 1 at q = 8191, 0.6 to 0.8 at q = 32719": failed.* Against `neg` the
  repriced B0 is 0.888 at 8191 and 0.501 at 32719; against `plain`, 0.694 and 0.406.
  [pcc:unverified]
- *P4, B0 below 1 at both ends of the band for q #sym.gt.eq 16363: confirmed.* [pcc:unverified]
- *P5, the audit's "1.1 to 1.4 at q = 991, 0.74 to 1.0 at q = 2011" for row 28: failed at both.*
  0.925 [0.754, 1.136] and 0.540 [0.435, 0.670]. [pcc:unverified]
- *P6, this session's own prior, registered before data: confirmed closely.* M-eq per walk step
  relative to `rho_neg` is 1.061 to 1.070 for `lanesK16` and 1.165 to 1.187 for `lanesQ16` at
  q #sym.gt.eq 2011, against the predicted 1.08 and 1.20; realised whole-run $phi$ is 0.894 to
  1.087, against the predicted 1.00 to 1.15. [pcc:unverified]

= Why batching cannot win on this family

#table(
  columns: 7, align: (left, right, right, right, right, right, right),
  stroke: 0.4pt + luma(180),
  table.header([*arm*], [*q*], [*M-eq/step*], [*#sym.div neg*], [*steps/$sqrt(ell)$*], [*#sym.div neg*], [*$phi$*]),
  [neg], [8191], [74.8], [1.000], [0.894], [1.000], [1.000],
  [lanesK16], [8191], [70.1], [1.067], [1.082], [1.210], [0.882],
  [lanesQ16], [8191], [63.3], [1.182], [1.082], [1.210], [0.977],
  [neg], [16363], [74.0], [1.000], [0.887], [1.000], [1.000],
  [lanesQ8], [16363], [63.2], [1.171], [0.959], [1.081], [1.084],
  [lanesQ16], [16363], [62.4], [1.187], [1.112], [1.254], [0.946],
  [lanesQ32], [16363], [62.1], [1.192], [1.172], [1.321], [0.902],
  [lanesQ64], [16363], [62.2], [1.190], [1.211], [1.366], [0.872],
)

*The arithmetic gain is capped near 1.19.* AUDIT.md prices a K-inversion at r_inv = 15 to 26 F_q
multiplications; that is the price of an F_q inversion. The K-inversion this code performs
(`Kf::inv`, `research/quartic_n4_20261019/common.rs` L312 to L327) is already a Frobenius and norm
inversion: 4 + 11 + 5 + 3 = 23 F_q multiplications plus one F_q inversion, so 38 M-eq at
r_inv = 15, inside an addition of 56 multiplications and 1 inversion, 71 M-eq. Montgomery batching
in K, the literal Plan C arm, replaces 23 mul + 1 inv by 3 K-multiplications = 33 multiplications
and saves 5 of 71, a factor 1.076 per addition; batching the F_q norm inside `Kf::inv` saves 12 of
71, a factor 1.203. Measured per step: 1.061 to 1.070 and 1.165 to 1.187. [pcc:unverified]

*L lanes cost L distinguished-point tails.* The mask is fixed at
`dbits = floor(log2(sqrt(ell)/64))`, so the mean distinguished-point interval is about
$sqrt(ell)\/64$ whatever L is, and L lanes leave L unfinished tails of about half of that:
about 14% extra steps at L = 16 and about 56% at L = 64. The measurement reproduces that shape:
steps over `neg` is 1.08 at L = 8, 1.21 to 1.25 at L = 16, 1.32 at L = 32 and 1.37 at L = 64. The
product of the two effects peaks just above 1 at L = 8 to 16. [pcc:unverified]

Even if the distinguished-point rate were retuned jointly with L and the whole 1.19 arithmetic
gain were recovered, no verdict in the table moves: q = 4051 against `neg` would read 1.41 and
q = 16363 would read 0.91. [pcc:unverified]

= Method, controls and limits

The panel is 5,180 runs on the frozen N4 GHS-weak instances
`Inst::search(q, seed, 200000)`, q #sym.in {991, 2011, 4051, 8191, 16363, 32719}, seeds 1 to 5,
arms `plain`, `neg`, `lanesK{1,8,16}`, `lanesQ{1,8,16,32,64}`, plus a 900-run A/A grid and a
360-run identity grid. All 5,180 succeeded; nothing was discarded. Measurement wall time was 13
minutes on two pinned vCPUs. The primary metric is the counted
M-eq = mul + r_inv #sym.dot.c inv + r_lmul #sym.dot.c lmul at the frozen `N4V2_FIXED` = 15, 1.1;
wall and CPU times are secondary and unverified on this shared host. [pcc:unverified]

A/A: two independent 150-run samples of `neg` give 0.989 [0.902, 1.086] at q = 991, 1.078
[0.969, 1.211] at q = 4051 and 1.008 [0.900, 1.129] at q = 16363, a worst-case spread of
#sym.plus.minus 0.211. Reproduction of the published rho side, at each size's published r_inv, is
within +5.5% and #sym.minus 1.6% of
`research/quartic_n4v2_20261020/results/summary.json`. [pcc:unverified]

The IC side is not re-measured: it is carried from the frozen summaries of
`research/quartic_n4v2_20261020` and `research/quartic_n4_la_20261021`, because a rho-side law
change leaves it untouched. The repriced intervals are the outer product of the published interval
and this session's $phi$ interval, so they over-cover. Threads and SIMD do not enter M-eq, so this
study says nothing about a wall-time batched rho. `research-kb` was unavailable in this session
(ToolSearch found no `search_knowledge` tool); prior art is cited by repository path.
