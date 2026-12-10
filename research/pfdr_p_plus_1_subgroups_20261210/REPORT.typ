// Some definitions presupposed by pandoc's typst output.
#let blockquote(body) = [
  #set text( size: 0.92em )
  #block(inset: (left: 1.5em, top: 0.2em, bottom: 0.2em))[#body]
]

#let horizontalrule = [
  #line(start: (25%,0%), end: (75%,0%))
]

#let endnote(num, contents) = [
  #stack(dir: ltr, spacing: 3pt, super[#num], contents)
]
#show terms: it => {
  it.children
    .map(child => [
      #strong[#child.term]
      #block(inset: (left: 1.5em, top: -0.4em))[#child.description]
      ])
    .join()
}

#let conf(
  title: none,
  authors: none,
  date: none,
  abstract: none,
  cols: 1,
  margin: (x: 0.8in, y: 0.8in),
  paper: "us-letter",
  lang: "en",
  region: "US",
  font: ("Libertinus Serif", "New Computer Modern", "DejaVu Sans"),
  fontsize: 10pt,
  sectionnumbering: none,
  doc,
) = {
  set page(
    paper: paper,
    margin: margin,
    numbering: "1",
  )
  set par(justify: true)
  set text(lang: lang,
           region: region,
           font: font,
           size: fontsize)
  set heading(numbering: sectionnumbering)

  if title != none {
    align(center)[#block(inset: 2em)[
      #text(weight: "bold", size: 1.5em)[#title]
    ]]
  }

  if authors != none {
    let count = authors.len()
    let ncols = calc.min(count, 3)
    grid(
      columns: (1fr,) * ncols,
      row-gutter: 1.5em,
      ..authors.map(author =>
          align(center)[
            #author.name \
            #author.affiliation \
            #author.email
          ]
      )
    )
  }

  if date != none {
    align(center)[#block(inset: 1em)[
      #date
    ]]
  }

  if abstract != none {
    block(inset: 2em)[
    #text(weight: "semibold")[Abstract] #h(1em) #abstract
    ]
  }

  if cols == 1 {
    doc
  } else {
    columns(cols, doc)
  }
}
#show: doc => conf(
  cols: 1,
  doc,
)


= EXP-PFDR-PP1-SUBGROUP-20261210: odd-order torus-subgroup bases on the
break-even ladder (result: O-SUB-BE)
<exp-pfdr-pp1-subgroup-20261210-odd-order-torus-subgroup-bases-on-the-break-even-ladder-result-o-sub-be>
Protocol #link("PROTOCOL.md"), frozen in commit `4a0e492` before the
pilot and the main block. Driver `implementation/run.py` (R2-FAM driver
with the families replaced), figure #link("slopes.svg"), analysis
#link("results/analysis-main.json"). Reproduce: `scripts/run_all.sh`
(about 35 minutes on 4 cores, 20,388 main jobs).

== Result
<result>
#strong[Reading `O-SUB-BE`] (verbatim from `analysis-main.json`): valid
lines 6, alive 0, `break_even_met` false, no failed infrastructure job,
selftest pass (246 kernel checks plus the subgroup-builder checks),
calibration `n = 10`, mean −0.080, sd 0.891 (gate passes).

Slope of `log₂ κ` on `log₂ N`, five rungs (16, 20, 24, 28, 32 bits), 95%
curve-cluster bootstrap interval, break-even `δ* = 1/3`:

#align(center)[#table(
  columns: 3,
  align: (col, row) => (left,left,left,).at(col),
  inset: 6pt,
  [family], [θ \= 0.30], [θ \= 0.35],
  [`d = 1` Dickson, generic `u` (control)],
  [−0.0009 \[−0.0096, 0.0072\]],
  [0.0020 \[−0.0050, 0.0090\]],
  [`d = 4` #strong[torus subgroup, order dividing `p + 1`]],
  [0.0035 \[−0.0051, 0.0122\]],
  [0.0010 \[−0.0078, 0.0093\]],
  [`d = 5` split subgroup, order dividing `p − 1`],
  [0.0021 \[−0.0060, 0.0103\]],
  [0.0022 \[−0.0053, 0.0094\]],
)
]

All six lines are class `SUB-BE`. The mean `κ` per rung is about 1 (0.92
to 1.05): a pair-sum count on these bases is indistinguishable from the
random-base count, as for every earlier structured family.

== Claims, as preregistered
<claims-as-preregistered>
- #strong[C1 (confirmatory): supported.] Both `d = 4` lines have a slope
  below `1/3` (class `SUB-BE`) with all blocking controls valid. Reading
  `O-SUB-BE` for the `p + 1` torus subgroup base. The upper 95% limit is
  0.0122, 27 times below the break-even rate.
- #strong[C2 (contrast, descriptive): the intervals overlap.] The
  `d = 4` and `d = 5` intervals overlap at both θ, so the result is
  \"within the same interval\". No difference between the `p + 1` side
  and the `p − 1` side is licensed.
- #strong[C3 (instrument): passes.] The `d = 1` line reads `SUB-BE` as
  in R2-FAM. The planted-growth lines recover their design slopes (γ \=
  1/6: 0.1635 and 0.1679; γ \= 1/3: 0.334 and 0.3334; γ \= 1/2: 0.4989
  and 0.4993; γ \= 0: about 0). The Z/N interval control reads `ALIVE`
  at 0.700 and 0.648 as expected. C4, C5 and C6 pass.

#image("slopes.png")

== What this does not show
<what-this-does-not-show>
- It covers pair-sum coincidences of Dickson-type x-bases of 16 to 32
  bits with a subgroup order `d` between `3.4 b` and `48 b`. It does not
  test the 131,239 column base of the P-256 campaign (a `2^96`
  subgroup), a base that is the full trace set of a subgroup when `d` is
  much larger than `b`, or any priced index calculus. Nothing here is a
  statement about rho.
- A null on these bases is not a proof that no `p + 1` structure helps.
  It says the structure that was measured, consecutive powers of a small
  odd-order element of the norm-one torus, produces no coincidence
  growth above random bases.
- The curve rule differs from R2-FAM (curves must have a window subgroup
  on both sides), so `d = 1` was re-run here instead of being borrowed.

== Data custody (deviation)
<data-custody-deviation>
The raw job file `results/main/main-jobs.jsonl` (17,591,974 bytes,
SHA-256
`94463003274e27541bfbe65c212e9d2efdfaba12db99e3cfdb7ab07028a79a5f`) is
#strong[not in the artifact store]: the AWS identity in the producing
session was invalid (`InvalidClientTokenId`), so `tools/artifacts` could
not push it. The manifest `results/main/.artifacts.json` records its
hash and size and says so. It is regenerated by `scripts/run_all.sh`
with the frozen seeds. This is a gap in the retained evidence, not a
result.

The container was restarted twice during the run (the census resumed
from its job log; completed jobs were not repeated).
