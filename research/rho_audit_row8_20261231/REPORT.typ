#set page(paper: "a4", margin: 2cm, numbering: "1")
#set text(font: ("DejaVu Sans", "Liberation Sans"), size: 9.5pt)
#set par(justify: true)
#show heading: it => block(above: 1.0em, below: 0.6em)[#text(weight: "bold")[#it.body]]

#align(center)[
  #text(size: 16pt, weight: "bold")[Row 8 of the rho-reference audit, settled]

  #text(size: 11pt)[How much a faster group law can recover at genus 6--10,
  bounded in phase 1 and #emph[measured] in phase 2]

  #text(size: 9pt)[Study `research/rho_audit_row8_20261231` · branch
  `claude/rho-audit-row8-20261231` · 2026-12-31]
]

#block(fill: rgb("#fff4e0"), inset: 8pt, radius: 3pt, width: 100%)[
  *Standing.* Every number in this report is `[pcc:unverified]`: one producer,
  one shared container, no replay certificate, no independent validator report
  and no `VALIDATION.json`. Nothing here is a leaderboard row, and nothing
  re-ranks row 8 in the GAE band of AGENTS.md §5a. Readings are in
  $"FPM"_1 = "mul" + 10 dot "inv"$, the convention row 8 is recorded in, with
  the $"FPM"_(g^2)$ convention reported beside it.
]

= The question

`research/rho_reference_audit_20261121/AUDIT.md` (revision 6) prices row 8's
rho reference with a group operation costed by *Cantor* arithmetic, and
estimated — without measuring — that a faster group law would cost 1.2 to 2.5
times less, which could move the row's "index calculus at or below rho" cells.
In PR #29 two such estimates were tested: at genus 3 the estimate held and the
row reversed; for the GHS-weak rows it was wrong and the lever bought nothing.
An estimate is not a result in either direction, so row 8 was settled in two
phases: a bound on what *any* law in a bounded family could recover, and then
a law, written and measured.

= Phase 1: the bound

One Cantor group operation was profiled at the row's cells on the walk mix the
rho reference is priced on, with the instrument's own counters. The reduction
loop, not the composition, holds the work, and its share grows with genus
(52% of the multiplications at $g = 3$, 70% at $g = 10$); the extended gcd
shrinks from 21.5% to 9.7%; inversions fall from 18.6% to 3.8% of
$"FPM"_1$. Two accounting floors were frozen before the data, and the bound
reported is the larger (more generous) factor: $B = 4.40$ to $5.10$ across
$g = 6$--$10$. Calibrated at genus 3 only, the bound was checked out of sample
at genus 4, where it holds and is tight to 20%.

Repriced at that bound, one at-risk cell returned "can still flip" ($g = 6$,
$p = 31$, clearing by 1%) and one missed by 2% ($g = 8$, $p = 17$). Both
readings rest on Floor B, which *credits* a hypothetical law with deleting the
whole reduction loop.

#figure(image("figure.png", width: 100%), caption: [Phase 1: where a Cantor
group operation spends its field work, and the two floors. `[pcc:unverified]`])

= Phase 2: the law, written and measured

`NagaoJ` (`src/cryptanalysis/genus_ladder_nagao.rs`, additive to the crate) is
the genus-generic form of the scheme `FastJ` implements at genus 3 and 4: the
extended gcd is replaced by a $g times g$ linear solve, one reduction step is
folded into the composition, and the remaining reduction steps compute only
the coefficients the exact quotient needs. Degenerate inputs are delegated to
Cantor and counted separately.

*Correctness first.* The law returns exactly Cantor's divisor — same `deg`,
`u` and `v` — on 960\u{2009}000 random generic pairs across 48 (cell, curve)
combinations and on 1344 degenerate cases: *0 mismatches*. The law arm's walk
has the same SHA-256 divisor-fingerprint chain as the Cantor arm at every
combination, the Cantor arm reproduces phase 1's counts exactly, and the
measured factor sits below phase 1's bound at every cell.

#figure(image("figure_phase2.png", width: 100%), caption: [Phase 2: what one
group operation costs under Cantor, under the law written here and under
`FastJ`; and the measured factor against the bound and against what a flip
would need. Shaded: the at-risk cells. `[pcc:unverified]`])

#table(
  columns: 8,
  align: (left, left, right, right, right, right, right, left),
  inset: 4pt,
  stroke: 0.4pt + gray,
  [*cell*], [*arm*], [*E rec.*], [*F meas.*], [*E(F)*], [*F needed*], [*E(B)*], [*verdict*],
  [g6 p31], [E_deg2_lp], [0.425], [1.538], [0.515], [4.45], [1.010], [UNRESOLVED],
  [g8 p17], [D_deg2_full], [0.444], [1.283], [0.484], [4.97], [0.981], [SURVIVES],
  [g7 p31], [D_deg2_full], [0.214], [1.547], [0.261], [10.21], [0.550], [SURVIVES],
  [g6 p53], [E_deg2_lp], [0.133], [1.711], [0.174], [15.97], [0.345], [SURVIVES],
  [g6 p101], [E_deg2_lp], [0.072], [1.757], [0.098], [27.72], [0.200], [SURVIVES],
  [g7 p53], [D_deg2_full], [0.064], [1.670], [0.083], [33.81], [0.181], [SURVIVES],
  [g8 p31], [D_deg2_full], [0.066], [1.447], [0.078], [36.90], [0.173], [SURVIVES],
  [g6 p211], [E_deg2_lp], [0.024], [1.866], [0.035], [77.10], [0.073], [SURVIVES],
)

*Row 8: UNRESOLVED, and the one unresolved cell is unresolved by the bound,
not by the law.* The measured factor is 1.06 to 1.87 across $g = 6$--$10$ and
*falls* with genus (2.30 at $g = 3$, 1.11 at $g = 10$) while the bound rises:
the gap between what a law could in principle recover and what a written law
does recover widens with genus. At $g = 6$, $p = 31$ the law recovers 1.54
where a flip needs 4.45.

= Price convention

Repriced under $"FPM"_(g^2)$ (one linear-algebra product modulo $r tilde p^g$
at $g^2$ field products), no cell changes side on the recorded reading, but
two further cells — $g = 7, p = 31$ and $g = 8, p = 17$ — move from SURVIVES
to UNRESOLVED, because the heavier price raises $E(B)$ above 1 while the
measured law still leaves them at 0.52 and 0.59. The convention changes how
many cells the *bound* fails to settle; it changes nothing about what the
measured law does.

= What is not settled

`NagaoJ` is one law, 5--9% behind `FastJ`'s explicit formulas where both
exist; an explicit genus-6 law might reach perhaps 1.7x where this one reaches
1.54x, which is not the order of the 4.45x a flip needs. The bound remains an
accounting bound and is what leaves one cell unresolved; the reduction loop
this law still runs (1.6 to 2.7 iterations per operation after the folded one)
is direct evidence against Floor B's credit of deleting it in full, and a
floor rebuilt on that measured residual would close the cell — that rebuild is
not done here. Karatsuba, FFT and fast Euclidean methods, a different walk,
and repricing the index-calculus arm's own non-group-law work are all outside
both the law and the bound. Control `cargo test` is blocked on this host for
lack of memory; the identity control stands in its place at full grid scale.

#block(fill: rgb("#f0f0f0"), inset: 8pt, radius: 3pt, width: 100%)[
  Protocols `PROTOCOL.md`, `PROTOCOL_PHASE2.md`; freezes `FROZEN.sha256`,
  `FROZEN_PHASE2.sha256`; post-freeze changes `ADDENDUM.md`; results
  `RESULTS.md`; data `profile.jsonl`, `anchor.jsonl`, `nagao.jsonl`; analyses
  `analysis.json`, `analysis_phase2.json`. Bench records
  `benchmarks/records/20261231T0104Z-rho-audit-row8-genus6-10.json` and
  `benchmarks/records/20261231T0226Z-rho-audit-row8-phase2-nagao.json`.
]
