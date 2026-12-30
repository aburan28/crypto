#set page(paper: "a4", margin: 2cm, numbering: "1")
#set text(font: "DejaVu Sans", size: 9.5pt)
#set par(justify: true)
#show heading.where(level: 1): it => block(above: 1.1em, below: 0.6em, text(size: 13pt, weight: "bold", it.body))
#show heading.where(level: 2): it => block(above: 0.9em, below: 0.45em, text(size: 10.5pt, weight: "bold", it.body))

#align(center)[
  #text(size: 15pt, weight: "bold")[Plan B rerun: genus-3 index calculus against a negation rho with the fast group law]

  #v(0.2em)
  #text(size: 9.5pt)[`research/rho_audit_rerun_B_20261229` · 2026-12-29 · branch `claude/rho-audit-reruns-20261229`]

  #v(0.1em)
  #text(size: 9.5pt)[Executes `research/rho_reference_audit_20261121/AUDIT.md` (revision 5), Step 5, Plan B]
]

#v(0.4em)
#block(fill: rgb("#fdf3f3"), inset: 8pt, radius: 3pt, width: 100%)[
  *Verdict: REVERSED at FPM#sub[mid], the frozen reading point, and at FPM#sub[high]; the row SURVIVES at FPM#sub[low].* [pcc:unverified]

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
  [8209], [0.591], [0.657 [0.465, 1.203]], [1.650 [1.168, 3.028]], [*1.505 [1.064, 2.762]*],
  [16411], [0.741], [1.022 [0.829, 1.165]], [2.569 [2.083, 2.927]], [*2.361 [1.922, 2.691]*],
  [32771], [0.537], [0.710 [0.522, 1.052]], [1.785 [1.312, 2.645]], [*1.651 [1.213, 2.447]*],
)
[pcc:unverified]

*Steps 2-3, measured.* 60 rho runs and 12 IC runs per prime per law; 432 runs
completed, none failed, none capped. At p = 32771 reading (c) is
1.542 [1.144, 2.787] in FPM#sub[mid], which contains the step-1 point 1.651.
[pcc:unverified] The measured fast-law walk took 1.018, 1.039 and 1.070 times
s\*. [pcc:unverified]

*The band matters.* At FPM#sub[low] (I = 1) reading (c) at p = 32771 is
0.458 [0.338, 0.674] from step 1 and 0.428 [0.318, 0.766] measured, both wholly
below 1. [pcc:unverified] The frozen rule reads at FPM#sub[mid], so the verdict
is REVERSED, but the row is reversed only where an inversion costs 10 or 30
multiplications and survives where it costs 1. [pcc:unverified]

= 3. Where the recorded margin went

One genus-3 group operation costs 219.02 multiplications and 5.00 inversions
under Cantor against 97.08 and 1.00 under `FastJ`, a factor 2.512 in
FPM#sub[mid]. [pcc:unverified] Rho is almost pure group work while the 2LP arm
spends about three quarters of its FPM on linear algebra, so the cheaper law
helps rho far more. [pcc:unverified] Separately, the six recorded rho runs took
1.112, 1.380 and 1.323 times s\* [pcc:unverified]: repricing at s\* with Cantor
on both sides alone moves p = 32771 from 0.537 to 0.710 and p = 16411 from 0.741
to 1.022. [pcc:unverified] About a third of the recorded margin was rho's own
walk-length noise.

= 4. Controls

- *IC1 identity*, before any data: 24 pairs, *0 mismatches* on every counted
  field of both arms. [pcc:unverified] The flag changes price, nothing else.
- *IC3 tally closure*: exact on all 12 rho pairs; short by about 0.1% on all 12
  IC pairs. [pcc:unverified] Diagnosed to one missing assignment — the IC path
  never copies `trivial_ops` — and shown to be a reporting omission, not a
  mispricing, since trivial operations do no field work. It can only
  under-count IC work, so it biases against this verdict.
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
#text(size: 8pt)[Protocol and seeds frozen at 2026-12-29T05:39:42Z (`FROZEN.sha256`); post-freeze changes in `ADDENDUM.md`. One binary for every measured cell, sha256 in `binaries.sha256`. `research-kb` unavailable in this session; no `source_id` recorded. Full per-cell tables, scored predictions and threats in `RESULTS.md`.]
