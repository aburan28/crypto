#set page(paper: "a4", margin: 2cm, numbering: "1")
#set text(size: 10pt, font: "DejaVu Sans")
#set par(justify: true)
#show heading: it => block(above: 1.1em, below: 0.6em)[#text(weight: "bold")[#it.body]]

#align(center)[
  #text(size: 15pt, weight: "bold")[Plan C rerun: GHS-weak B0/B2 against a batched negation rho]
  #v(0.2em)
  #text(size: 10pt)[research/rho_audit_rerun_C_20261229 #sym.dot.c analysis revision 2, 2026-12-30 #sym.dot.c source commit `1fa2f029432161aa2c90de1a80b0a70673c71df2`]
  #v(0.1em)
  #text(size: 9pt, style: "italic")[Every sentence with a number is an unverified assertion. No pcc claim id was signed.]
]

This is revision 2 of the analysis, after an independent verifier rejected revision 1; its
reporting was corrected again after an independent re-verification rejected it on three reporting
items. No measurement was added, removed or re-run in either round: the raw data is the same 5,180
records, and the second round changed no number computed from it. Every repair, its cause and the
number it moved are listed in `ADDENDUM-20261229.md`, items 5 to 13 and 14 to 16.
[pcc:unverified]

= Verdict

*NOT DECIDED BY BATCHING* for row 16 and row 28, and the batching lever itself is dead.
[pcc:unverified]

Advancing the `rho_neg` walk in L lockstep lanes with one Montgomery simultaneous inversion per
round does not make the matched rho reference measurably cheaper. The strong-rho factor
$phi$ = M-eq(`rho_neg`) / M-eq(best batched arm) is 1.044 [0.966, 1.122] at q = 991, 0.902
[0.813, 0.996] at q = 2011, 1.076 [0.952, 1.222] at q = 4051, 0.992 [0.899, 1.098] at q = 8191,
1.094 [0.969, 1.241] at q = 16363 and 1.038 [0.911, 1.189] at q = 32719. Every point lies inside
the A/A spread of #sym.plus.minus 0.206 measured on this host, every interval contains 1 except at
q = 2011, where the batched arm is the slower of the two. [pcc:unverified]

The cells the audit put at risk through the negation map (row 28, whose published reference is
plain rho) do move, by the negation map alone and by less than the audit's assumed factor
F = 1.7 to 2.3: M-eq(`plain`) / M-eq(best batched) is 1.17, 1.24, 1.51, 1.45, 1.57 and 1.21 at
q = 991, 2011, 4051, 8191, 16363 and 32719. No cell is reversed; two move from SURVIVES to
UNRESOLVED. [pcc:unverified]

#figure(image("figure.svg", width: 100%), caption: [
  (a) what batching buys against `rho_neg`, with the A/A band and the audit's assumed 1.2 to 1.6;
  (b) the calibration control, mean steps over $sqrt(ell)$ against $sqrt(pi\/4)$ = 0.886;
  (c) the published cells repriced against the batched rho, the open marker being the q = 65479
  row, whose $phi$ is extrapolated from q = 16363 because no arm was run at that size.
  [pcc:unverified]
])

= Repriced cells

#table(
  columns: (auto, auto, auto, auto, auto, auto, auto),
  align: (center, center, center, right, right, right, left),
  stroke: 0.4pt + luma(180),
  table.header([*row*], [*arm*], [*ref*], [*q*], [*published w=0*], [*repriced w=0*], [*verdict*]),
  [16], [B0], [neg], [991], [2.237], [2.336 [1.945, 2.776]], [UNRESOLVED (same)],
  [16], [B0], [neg], [2011], [1.822], [1.643 [1.354, 1.991]], [UNRESOLVED (same)],
  [16], [B0], [neg], [4051], [1.188], [1.278 [1.036, 1.593]], [UNRESOLVED (same)],
  [16], [B0], [neg], [8191], [0.909], [0.902 [0.748, 1.103]], [UNRESOLVED (same)],
  [16], [B0], [neg], [16363], [0.706], [0.772 [0.623, 0.967]], [SURVIVES (same)],
  [16], [B0], [neg], [32719], [0.482], [0.501 [0.395, 0.643]], [SURVIVES (same)],
  [16], [B0], [neg], [65479], [0.403], [0.441 [0.350, 0.562]], [SURVIVES (same), extrapolated $phi$],
  [16], [B0], [plain], [991], [1.688], [1.976 [1.576, 2.441]], [REVERSED (same)],
  [16], [B0], [plain], [2011], [1.081], [1.344 [1.087, 1.673]], [UNRESOLVED (same)],
  [16], [B0], [plain], [4051], [0.735], [1.107 [0.866, 1.415]], [*SURVIVES #sym.arrow UNRESOLVED*],
  [16], [B0], [plain], [8191], [0.477], [0.694 [0.574, 0.845]], [SURVIVES (same)],
  [16], [B0], [plain], [16363], [0.384], [0.603 [0.471, 0.779]], [SURVIVES (same)],
  [16], [B0], [plain], [32719], [0.334], [0.406 [0.324, 0.516]], [SURVIVES (same)],
  [28], [B2], [plain], [991], [0.791], [0.925 [0.751, 1.126]], [*SURVIVES #sym.arrow UNRESOLVED*],
  [28], [B2], [plain], [2011], [0.434], [0.540 [0.437, 0.670]], [SURVIVES (same)],
  [28], [B2], [plain], [4051], [0.257], [0.388 [0.302, 0.499]], [SURVIVES (same)],
  [28], [B2], [plain], [8191], [0.153], [0.222 [0.182, 0.271]], [SURVIVES (same)],
  [28], [B2], [plain], [16363], [0.103], [0.162 [0.128, 0.209]], [SURVIVES (same)],
  [28], [B2], [plain], [32719], [0.082], [0.099 [0.079, 0.126]], [SURVIVES (same)],
)

A verdict uses the #sym.section 5a band rule: ranked only where the order holds at w = 0 and w = 1.
Distance remaining to the strongest rho measured here, point IC/rho at w = 0 against the
`lanesQ`-batched `rho_neg`: row 16 B0 is 1.28 times above rho at q = 4051, 0.90 at q = 8191, 0.77
at q = 16363 and 0.50 at q = 32719; row 28 B2 is 0.93 at q = 991, 0.54 at q = 2011 and 0.10 at
q = 32719. [pcc:unverified]

Counted from the `prereg` and `prereg_ends` fields of `published.jsonl`, the 19 published inputs
above are 9 `point+interval`, 3 `point only` and 7 `no`: 12 were quoted in the frozen protocol
#sym.section 6.3 in some form and 7 were not quoted at all. A verdict needs both ends of the band,
and only 2 rows are quoted with a w = 1 band (row 16 B0 against `neg` at q = 4051 and q = 65479);
7 carry a w = 0 band only, 3 a bare point, 7 nothing. Revision 2 of this report said 11 and 8, and
called them quoted verbatim; that count reproduces from no labelling of the file and is withdrawn
(`ADDENDUM-20261229.md` item 14). [pcc:unverified]

Of the two cells whose standing changes, row 16 B0 against `plain` at q = 4051 moves on a
preregistered input: #sym.section 6.3 quotes its w = 0 band 0.735 [0.662, 0.816] and repricing
that alone gives 1.107 [0.866, 1.415], which contains 1. Row 28 B2 at q = 991 does not:
#sym.section 6.3 quotes only the bare point 0.791 there, with no band and no w = 1 reading, while
the UNRESOLVED verdict is carried by the repriced 0.925 [0.751, 1.126], which needs the post-freeze
band [0.70982, 0.88091], and by the w = 1 end 0.613 [0.477, 0.790] from the post-freeze reading
0.52363 [0.45146, 0.61815]. Revision 2's claims that both standing changes are preregistered and
that no conclusion rests on a post-freeze input are false and are withdrawn: one of the two does,
and so does the w = 1 half of almost every cell in the table. [pcc:unverified]

== The frozen decision rule: antecedent holds, consequent does not

The frozen protocol #sym.section 7 is not reworded here. It takes *NOT DECIDED BY BATCHING* when
$phi_"best" (q)$ #sym.lt.eq 1, or its interval contains 1, or it lies inside the A/A spread, at
every at-risk q, and attaches the consequent "Then every cell keeps the standing AUDIT.md
revision 5 gives it".

The antecedent holds on the reading used here, with $phi_"best"$ measured against the unbatched
negation-map walk `rho_neg`: at every at-risk q the point is inside the #sym.plus.minus 0.206 A/A
spread and the interval contains 1, except q = 2011, where the interval lies below 1 and the
batched arm is slower, which is the same antecedent's $phi$ #sym.lt.eq 1 branch. The consequent
does not hold: row 16 B0 against `plain` at q = 4051 (1.107 [0.866, 1.415]) and row 28 B2 at
q = 991 (0.925 [0.751, 1.126]) both move SURVIVES #sym.arrow UNRESOLVED. The frozen rule is
falsified by this data. [pcc:unverified]

The two come apart because both falsifying cells have `plain` as their published reference and
both move on the negation map, which the antecedent does not cover: it compares batched arms with
unbatched `rho_neg` only. M-eq(`plain`) / M-eq(best batched) is 1.17 at q = 991 and 1.51 at
q = 4051, against 1.044 and 1.076 for the same arms against `rho_neg`. Read strictly against
#sym.section 6.2, which assigns `plain` as row 28's reference, the antecedent itself also fails
for that row at the at-risk q = 2011, where $phi_"best"$ against `plain` is 1.244
[1.126, 1.380] — above 1, interval excluding 1, point outside the A/A spread. Reading "the
unbatched reference" of #sym.section 7 as unbatched `rho_neg` is a post-freeze interpretive
choice, recorded in `ADDENDUM-20261229.md` item 16. [pcc:unverified]

The verdict stands with that limitation attached, and no new verdict word is invented for it:
*NOT DECIDED BY BATCHING*, the lever is dead, and two cells nonetheless change standing, on the
negation map and not on batching. [pcc:unverified]

== The q = 65479 number the protocol promised

The frozen protocol #sym.section 7 undertook to report one repriced number for q = 65479 from the
published ratio, without a run; revision 1 did not produce it and wrongly claimed it had. No arm
was run at q = 65479, so the factor applied is the largest $phi$ measured anywhere in the panel,
1.094 [0.969, 1.241] (`lanesQ8` against `neg` at q = 16363), an upper bound on what batching buys
at any size tested. Repricing the published 0.403 [0.361, 0.453] at w = 0 and 0.192
[0.173, 0.217] at w = 1 by it gives 0.441 [0.350, 0.562] and 0.211 [0.168, 0.269], both entirely
below 1, so the cell keeps its ROBUST standing; the arithmetic ceiling $phi$ = 1.19 would leave it
at 0.479 [0.429, 0.539] and 0.229 [0.206, 0.258]. [pcc:unverified]

= Predictions scored

- *P1, identity control: confirmed exactly.* 240 paired (q, seed, i) comparisons over
  q #sym.in {991, 2011, 4051, 8191}, seeds 1 to 3; both `lanesK1` and `lanesQ1` agree with
  `rho_neg` in all 15 counted and structural fields, 0 mismatches. [pcc:unverified]
- *P2, calibration: confirmed.* `rho_neg` steps over $sqrt(ell)$ is 0.964, 0.874, 0.903,
  0.908, 0.895, 1.013 at q = 991 to 32719, against $sqrt(pi\/4)$ = 0.886. No arm was
  excluded by the frozen calibration rule. [pcc:unverified]
- *P3, the audit's "near 1 at q = 8191, 0.6 to 0.8 at q = 32719": failed.* Against `neg` the
  repriced B0 is 0.902 at 8191 and 0.501 at 32719; against `plain`, 0.694 and 0.406.
  [pcc:unverified]
- *P4, B0 below 1 at both ends of the band for q #sym.gt.eq 16363: confirmed.* [pcc:unverified]
- *P5, the audit's "1.1 to 1.4 at q = 991, 0.74 to 1.0 at q = 2011" for row 28: failed at both.*
  0.925 [0.751, 1.126] and 0.540 [0.437, 0.670]. [pcc:unverified]
- *P6, this session's own prior, registered before data: confirmed closely.* M-eq per walk step
  relative to `rho_neg`, seed-matched, is 1.053 to 1.070 for `lanesK16` and 1.157 to 1.187 for
  `lanesQ16` at q #sym.gt.eq 2011, against the predicted 1.08 and 1.20; realised whole-run $phi$
  is 0.902 to 1.094, against the predicted 1.00 to 1.15. [pcc:unverified]

= Why batching cannot win on this family

#table(
  columns: 7, align: (left, right, right, right, right, right, right),
  stroke: 0.4pt + luma(180),
  table.header([*arm*], [*q*], [*M-eq/step*], [*#sym.div neg*], [*steps/$sqrt(ell)$*], [*#sym.div neg*], [*$phi$*]),
  [neg], [8191], [74.4], [1.000], [0.908], [1.000], [1.000],
  [lanesK16], [8191], [69.8], [1.067], [1.082], [1.191], [0.896],
  [lanesQ16], [8191], [63.0], [1.182], [1.082], [1.191], [0.992],
  [neg], [16363], [73.9], [1.000], [0.895], [1.000], [1.000],
  [lanesQ8], [16363], [63.0], [1.172], [0.959], [1.071], [1.094],
  [lanesQ16], [16363], [62.3], [1.186], [1.112], [1.243], [0.954],
  [lanesQ32], [16363], [62.0], [1.191], [1.172], [1.310], [0.910],
  [lanesQ64], [16363], [62.0], [1.191], [1.211], [1.354], [0.879],
)

*The arithmetic gain is capped near 1.19.* AUDIT.md prices a K-inversion at r_inv = 15 to 26 F_q
multiplications; that is the price of an F_q inversion. The K-inversion this code performs
(`Kf::inv`, `research/quartic_n4_20261019/common.rs` L312 to L327) is already a Frobenius and norm
inversion: 4 + 11 + 5 + 3 = 23 F_q multiplications plus one F_q inversion, so 38 M-eq at
r_inv = 15, inside an addition of 56 multiplications and 1 inversion, 71 M-eq. Montgomery batching
in K, the literal Plan C arm, replaces 23 mul + 1 inv by 3 K-multiplications = 33 multiplications
and saves 5 of 71, a factor 1.076 per addition; batching the F_q norm inside `Kf::inv` saves 12 of
71, a factor 1.203. Measured per step, seed-matched, at q = 991 to 32719: 0.984, 1.053, 1.060,
1.067, 1.069, 1.070 for `lanesK16` and 1.065, 1.157, 1.172, 1.182, 1.186, 1.187 for `lanesQ16`.
[pcc:unverified]

*L lanes cost L distinguished-point tails.* The mask is fixed at
`dbits = floor(log2(sqrt(ell)/64))`, so the mean distinguished-point interval is about
$sqrt(ell)\/64$ whatever L is, and L lanes leave L unfinished tails of about half of that:
about 14% extra steps at L = 16 and about 56% at L = 64. The measurement reproduces the shape but
not the size, and it is noisy. Seed-matched steps over `neg` is 1.064, 1.080, 1.067 at L = 8 for
q = 991, 4051, 16363; 1.020, 1.282, 1.189, 1.191, 1.243, 1.144 at L = 16 for q = 991 to 32719;
1.358, 1.068, 1.305 at L = 32 and 1.317, 1.217, 1.349 at L = 64 for q = 991, 4051, 16363. The
product of the two effects peaks just above 1 at L = 8 to 16. [pcc:unverified]

Even in the ceiling case, where the distinguished-point rate were retuned jointly with L and the
whole 1.19 arithmetic gain recovered with no step-count loss at all, no verdict in the table moves.
Applied to the published ratio at both sizes, row 16 B0 against `neg` reads 1.414 [1.295, 1.551]
at w = 0 and 0.607 [0.559, 0.659] at w = 1 at q = 4051, whose ends disagree in sign and so stay
UNRESOLVED, and 0.840 [0.765, 0.927] and 0.379 [0.345, 0.422] at q = 16363, both below 1 and so
still SURVIVES. [pcc:unverified]

= Seed matching

The frozen protocol #sym.section 6.1 pools all seeds of a q, and the table above obeys it. The
winning arm at q = 4051 (`lanesQ32`) and at q = 16363 (`lanesQ8`) comes from grid G3, which ran
seeds 1 to 3, while the reference pools run seeds 1 to 5, so those two headline cells are not
seed-matched. Recomputed on the intersection, $phi$ against `neg` is 1.081 [0.943, 1.247] at
q = 4051 instead of 1.076 and 1.098 [0.962, 1.263] at q = 16363 instead of 1.094, and against
`plain` 1.560 [1.332, 1.833] instead of 1.507 and 1.591 [1.335, 1.879] instead of 1.571. The four
other sizes are already matched at seeds 1 to 5. Carried through the repricing, no verdict changes:
row 16 B0 against `neg` at q = 4051 reads 1.284 [1.026, 1.626] and 0.551 [0.443, 0.691], and every
q = 16363 cell stays SURVIVES. [pcc:unverified]

= Method, controls and limits

The panel is 5,180 records on the frozen N4 GHS-weak instances
`Inst::search(q, seed, 200000)`, q #sym.in {991, 2011, 4051, 8191, 16363, 32719}, seeds 1 to 5,
arms `plain`, `neg`, `lanesK{1,8,16}`, `lanesQ{1,8,16,32,64}`, including a 900-run A/A grid and a
360-run identity grid. All 5,180 succeeded; nothing was discarded. 520 of them re-execute 460
(arm, q, seed, i) keys already run in another grid, as `seeds.json` declares, and all 520 agree
with their first execution in all 15 counted fields; being replays of the same planted target and
the same walk stream, they are excluded from the aggregates of this revision, which therefore rest
on 4,660 distinct runs. Measurement wall time was 13 minutes on two pinned vCPUs. The primary
metric is the counted M-eq = mul + r_inv #sym.dot.c inv + r_lmul #sym.dot.c lmul at the frozen
`N4V2_FIXED` = 15, 1.1; wall and CPU times are secondary and unverified on this shared host.
[pcc:unverified]

A/A: two independent 150-run samples of `neg` give 0.989 [0.904, 1.089] at q = 991, 1.078
[0.961, 1.206] at q = 4051 and 1.008 [0.894, 1.124] at q = 16363, a worst-case spread of
#sym.plus.minus 0.206. Reproduction of the published rho side, priced at each size's own r_inv and
r_lmul as published in `research/quartic_n4v2_20261020/results/summary.json`, is within
#sym.minus 3.7% and +2.7% of the published rho M-eq of that file; priced at this host's own
measured r_inv it is within #sym.minus 1.3% and +9.4%. Both are inside the frozen 15% gate.
[pcc:unverified]

Of the 19 published inputs, 7 were not quoted in the frozen protocol #sym.section 6.3 at all, 3
were quoted as a bare point and 7 with a w = 0 band only, so only 2 are preregistered at both ends
of the band; one of the two cells that change standing, row 28 B2 at q = 991, therefore rests on a
post-freeze input, as does the w = 1 half of almost every other cell. The study verdict satisfies
the #sym.section 7 antecedent but not its consequent, and the #sym.section 7 reading of "the
unbatched reference" as `rho_neg` rather than #sym.section 6.2's per-row reference is a post-freeze
interpretive choice. [pcc:unverified]

The IC side is not re-measured: it is carried from the frozen summaries of
`research/quartic_n4v2_20261020` and `research/quartic_n4_la_20261021`, because a rho-side law
change leaves it untouched. The repriced intervals are the outer product of the published interval
and this session's $phi$ interval, so they over-cover. The q = 65479 row is the only one whose
$phi$ is not measured at its own size. Of the pilot runs declared in the protocol
#sym.section 9, only the 96-run q = 991 pilot survives; the declared 2 runs at q = 32719 and the
3-run L = 1 smoke test were not retained and cannot be recovered, and no number here uses pilot
data. Threads and SIMD do not enter M-eq, so this study says nothing about a wall-time batched
rho. `research-kb` was unavailable in this session (ToolSearch found no `search_knowledge` tool);
prior art is cited by repository path. [pcc:unverified]
