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


= Replication of the PKM-tower Solinas-vs-matched comparison: not
replicated
<replication-of-the-pkm-tower-solinas-vs-matched-comparison-not-replicated>
Protocol #link("PROTOCOL.md"), frozen in commit `4b7c313` (hashes in
`FROZEN.sha256`) before any run. Counts only (`L0`), run locally
(recorded in the protocol). Figure #link("replication.svg"); analysis
#link("result-B.json") (replication) and #link("result-B-pooled.json")
(descriptive pooled run); audit summary #link("audit-summary.json").
Instruments: the study-1 generator and analysis program (hashes in
`FROZEN.sha256`), `run_all.sh`.

== Result
<result>
#strong[Not replicated, in the protocol\'s wording: within the
matched-prime distribution.] The first study\'s design B read `exp(T)`
1.18 to 1.20 (uncorrected p 0.06 to 0.11). On 32 disjoint Solinas-type
primes the ratio is below 1 at every weight and nowhere near the
threshold `0.0033`:

#align(center)[#table(
  columns: 3,
  align: (col, row) => (right,right,right,).at(col),
  inset: 6pt,
  [`w` (GAE per native op)], [`exp(T)`], [p (two-sided, 200,000 draws)],
  [0],
  [0.980],
  [0.784],
  [0.1],
  [0.980],
  [0.777],
  [1],
  [0.979],
  [0.767],
)
]

Instrument valid: 240 curves analysed, 0 unverified, 2 excluded (the
shared `(22, 1299)` key, stated in the protocol), replay-all audits of
the 3 sessions all pass, positive control median
`S(ic-pkm-lowt) / S(ic-pkm)` at `w = 0.1` is 2.72 (needs 1.10), A/A
deviation 0.

Per size at `w = 0.1`, geometric mean of `R = S(ic-pkm) / S(rho-neg)`:

#align(center)[#table(
  columns: 6,
  align: (col, row) => (right,right,right,right,right,right,).at(col),
  inset: 6pt,
  [bits], [Solinas primes], [matched primes], [Solinas], [matched],
  [ratio],
  [22],
  [10],
  [27],
  [37.68],
  [38.14],
  [0.988],
  [24],
  [12],
  [33],
  [28.85],
  [28.50],
  [1.012],
  [26],
  [10],
  [29],
  [48.00],
  [49.00],
  [0.980],
)
]

For comparison, the first study\'s per-size ratios at `w = 0.1` were 22
bits: 1.137, 24 bits: 1.009, 26 bits: 1.008; most of its excess sat at
22 bits, a size with 5 Solinas-type primes.

#image("replication.png")

#strong[Descriptive pooled run] (first study\'s 22, 24 and 26-bit primes
plus these, one stratified permutation test, not part of the decision
rule): `exp(T)` 1.045, 1.043, 1.037 at `w = 0, 0.1, 1`, p 0.44, 0.45,
0.51; 15, 18 and 16 Solinas-type primes against 41, 51 and 47 matched
primes per size (6 curves excluded for shared identifiers across the two
sets). The pooled ratio is 1.04 (product over three sizes) and is
nowhere near significance.

== Reading
<reading>
The 1.2× in the first study was within the scatter of five or six primes
per size. No difference between Solinas-type and matched primes has been
found in the index-calculus counts of either arm (pair table, PKM tower)
or in the pair-sum coincidence ladder, at the sizes tested. That is the
evidence; it is not a proof for larger primes.

== What this does not show
<what-this-does-not-show>
Only PKM-tower counts at 22 to 26 bits with 8 public targets per curve.
A difference at cryptographic sizes, in other arms, or in wall time is
not excluded; the primes of each size are few by construction.

== Corrections and disclosures
<corrections-and-disclosures>
- The protocol\'s power line gives `C(45,12)` as about `2.8·10¹⁰`; the
  correct value is about `2.9·10¹⁰`. It does not change any statement
  (the number of arrangements still far exceeds the draws).
- The replication was prompted by a non-significant result of the first
  run: exploratory origin, fixed confirmatory rule, as the protocol
  says.
- Raw sessions (182 MB) are not stored (no valid AWS identity): only
  hashes, the audit summary and per-curve rows. `run_all.sh` regenerates
  them in about 9 minutes from the frozen specs.
