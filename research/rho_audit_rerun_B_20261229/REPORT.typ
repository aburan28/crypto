#set page(paper: "a4", margin: 2cm, numbering: "1")
#set text(font: "DejaVu Sans", size: 9.5pt)
#set par(justify: true)
#show heading.where(level: 1): it => block(above: 1.1em, below: 0.6em, text(size: 13pt, weight: "bold", it.body))
#show heading.where(level: 2): it => block(above: 0.9em, below: 0.45em, text(size: 10.5pt, weight: "bold", it.body))

#align(center)[
  #text(size: 15pt, weight: "bold")[Plan B rerun: genus-3 index calculus against a negation rho with the fast group law]

  #v(0.2em)
  #text(size: 9.5pt)[`research/rho_audit_rerun_B_20261229` · 2026-12-29, repaired 2026-12-30 · branch `claude/rho-audit-reruns-20261229`]

  #v(0.1em)
  #text(size: 9.5pt)[Executes `research/rho_reference_audit_20261121/AUDIT.md` (revision 5), Step 5, Plan B]
]

#v(0.4em)
#block(fill: rgb("#fdf3f3"), inset: 8pt, radius: 3pt, width: 100%)[
  *Verdict under the frozen rule (`PROTOCOL.md` §9 — p = 32771, FPM#sub[mid], step-1 reading (c)): REVERSED.* The 95% interval there is 1.651 [1.213, 2.450], wholly above 1. [pcc:unverified] Outside that rule, as a band sensitivity, the same reading is above 1 at FPM#sub[high] (1.405 [1.032, 2.083]) and below 1 at FPM#sub[low] (0.458 [0.338, 0.674]). [pcc:unverified] The frozen decision words are used here for the one band point the rule reads.

  *Repaired 2026-12-30.* An independent verifier rejected the 2026-12-29 version and filed six defects; all six are accepted and repaired, none disputed, with no rerun and no new measurement. Three changed numbers, in the third decimal, and the verdict is unchanged. `ADDENDUM.md` §§6-12, `RESULTS.md` §11.

  *Standing is unchanged.* Audit revision 5 records rows 4 and 5 as unranked across the §5a GAE band, hence NOT-A-CLAIM. This study is an *FPM-band reading only*; it ranks nothing in the GAE band. It qualifies the reading that revision 5 called "AT-RISK in the FPM band only".
]

= 1. What was asked and what was done

The audit asks whether this lab's "IC at or below rho" rows survive an honestly
stronger rho. Row 5's genus-3 cell rests on
`genus_ladder_scale_20261115/RESULTS.md`: 2LP+pre over rho in FPM#sub[mid] of
0.591, 0.741 and 0.537 at p = 8209, 16411 and 32771. [pcc:unverified] Plan B
strengthens rho two ways without touching the walk: it gives rho the fast
genus-3 group law `FastJ`, which had never been wired into the rho driver, and
it prices rho at its ideal step count s\* = sqrt(pi r / 4) rather than at the
step count six recorded runs happened to take.

A `--group-law cantor|fast` switch was added to `src/bin/genus_ladder.rs` and
the walk code it names, with counts tallied as executed and a Cantor fallback on
degenerate inputs, two unit tests, and an in-run identity control demonstrated
before any data.

= 2. The reading

#figure(image("figure.svg", width: 100%))

#v(0.3em)
*Step 1, the decisive reading* (recorded runs repriced; rho deterministic at
s\*, so the interval comes from the IC runs alone). 2LP+pre over rho, FPM#sub[mid]:

#table(
  columns: (auto, auto, auto, auto, auto),
  align: (right, right, left, left, left),
  stroke: 0.4pt + rgb("#bbbbbb"),
  table.header[*p*][*recorded*][*(a) Cantor rho at s\**][*(b) fast rho, Cantor IC*][*(c) fast law both arms*],
  [8209], [0.591], [0.657 [0.465, 1.203]], [1.650 [1.168, 3.022]], [*1.505 [1.064, 2.758]*],
  [16411], [0.741], [1.022 [0.831, 1.165]], [2.569 [2.088, 2.927]], [*2.362 [1.916, 2.689]*],
  [32771], [0.537], [0.710 [0.522, 1.053]], [1.786 [1.313, 2.645]], [*1.651 [1.213, 2.450]*],
)
[pcc:unverified]

*Steps 2-3, measured.* 60 rho runs and 12 IC runs per prime per law; 432 runs
completed, none failed, none capped. At p = 32771 reading (c) is
1.543 [1.147, 2.706] in FPM#sub[mid], which contains the step-1 point 1.651.
[pcc:unverified] The measured fast-law walk took 1.018, 1.039 and 1.070 times
s\*. [pcc:unverified]

*The band matters.* At FPM#sub[low] (I = 1) reading (c) at p = 32771 is
0.458 [0.338, 0.674] from step 1 and 0.428 [0.320, 0.772] measured, both wholly
below 1. [pcc:unverified] The frozen rule reads only FPM#sub[mid], where the
verdict is REVERSED; the honest statement of the row is that the IC arm is
behind the matched rho where an inversion costs 10 or 30 multiplications and
ahead of it where it costs 1. [pcc:unverified]

*Reproducibility of the intervals.* Every interval above is drawn from a
bootstrap stream keyed by SHA-256 of the cell label over the frozen manifest's
seed 20261229. The 2026-12-29 version keyed it with Python's builtin `hash()`
on tuples containing strings, which is salted per process, so none of its
published endpoints could be reproduced; `reprice.json` and `analysis.json` are
now byte-identical across `PYTHONHASHSEED` values. [pcc:unverified]

= 3. Where the recorded margin went

One genus-3 group operation costs 219.02 multiplications and 5.00 inversions
under Cantor against 97.08 and 1.00 under `FastJ`, a factor 2.512 in
FPM#sub[mid]. [pcc:unverified] Phase 0 measured that at p = 8209 and 16411
only; at the decision prime the fast cost is measured in situ on this study's
own 60 `phase2_R_fast_32771` runs, 97.034 and 1.000, a factor 2.513
[pcc:unverified] — the 2026-12-29 version silently substituted the mean of the
two phase-0 primes there. [pcc:unverified] Rho is almost pure group work while the 2LP arm
spends about three quarters of its FPM on linear algebra, so the cheaper law
helps rho far more. [pcc:unverified] Separately, the six recorded rho runs took
1.112, 1.380 and 1.323 times s\* [pcc:unverified]: repricing at s\* with Cantor
on both sides alone moves p = 32771 from 0.537 to 0.710 and p = 16411 from 0.741
to 1.022. [pcc:unverified] About a third of the recorded margin was rho's own
walk-length noise.

= 4. Controls

- *IC1 identity*, before any data: 24 pairs, *0 mismatches* on every counted
  field of both arms. [pcc:unverified] The flag changes price, nothing else.
- *IC3 tally closure*: exact on all 12 rho pairs; short on all 12 IC pairs by
  exactly `verify_ops` (46-59 of about 45,000, about 0.1%). [pcc:unverified]
  *This is a mispricing, not a reporting omission*, and the 2026-12-29
  diagnosis of it (a missing `trivial_ops` assignment) is withdrawn: `IcResult`
  has no `trivial_ops` field at all, and the cause is the `certify` closure
  calling `curve.mul` directly instead of the routed law, so those operations'
  Cantor field work is dropped from the fast arm while the Cantor arm keeps it.
  Both arms now price `verify_ops` at Cantor. The correction raises the IC side
  by 0.003-0.02% of IC FPM — measured (c) at FPM#sub[mid] 1.4691 to 1.4694,
  2.2808 to 2.2810, 1.5425 to 1.5425 — i.e. towards the reversal, not away.
  [pcc:unverified] The closure identity still cannot be checked from the jsonl,
  because the instrument emits no counter for these operations.
- *P3 fallback rate*: 3.37e-4 overall, far under the 0.01 bound.
  [pcc:unverified]
- *AA1 A/A*: 1.276, 1.179 and 1.189, every interval containing 1, so no block
  effect — but the floor is wide, and the measured effect at p = 32771 sits
  inside it. [pcc:unverified] That is precisely why step 1, which removes rho's
  walk noise, carries the weight.
- *AA2 reproduction*: the 18 cells shared with the recorded study reproduce it
  with *0 mismatches*. [pcc:unverified]
- *IC2 and NEG not obtained.* The two unit tests exist but never ran: `rustc`
  was killed for lack of memory compiling the lib-test crate on this shared
  host, three times. Nothing here evidences them. IC1 covers the identity
  property independently; the genus-2 negative control NEG is *missing* from
  this study.

= 5. Distance to rho, and limits

At p = 32771 under the fast law the IC arm costs 1.65x (step 1) or 1.54x
(measured) the matched rho at FPM#sub[mid] [pcc:unverified]: it must become
about 1.6x cheaper to draw level. At FPM#sub[low] it is still 0.46x of rho.
[pcc:unverified] Three primes and three curves each support no exponent claim.
s\* is a lower bound for rho, so readings (b) and (c) are read against an
idealised rho, though the measured walk came within 7% of it. [pcc:unverified]
Wall times enter no number here: the host is a shared 4-vCPU container and every
figure is counted FPM.

#v(0.5em)
#line(length: 100%, stroke: 0.4pt + rgb("#bbbbbb"))
#text(size: 8pt)[Protocol and seeds frozen at 2026-12-29T05:39:42Z (`FROZEN.sha256`); post-freeze changes, the 2026-12-30 repairs included, in `ADDENDUM.md`. One binary for every measured cell, sha256 in `binaries.sha256`. The bench record's `commit` field does not resolve in this repository and its `branch` field is stale; both predate this study, are disclosed in `ADDENDUM.md` §9 and have not been back-edited. `AUDIT.md` asks for `--arms ac` and this study ran `--arms c` only (`ADDENDUM.md` §10). `research-kb` unavailable in this session; no `source_id` recorded. Full per-cell tables, both the repaired and the superseded readings, scored predictions and threats in `RESULTS.md`.]
