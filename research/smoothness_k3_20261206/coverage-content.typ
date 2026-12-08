#let record = json("record.json")
#let rows = record.instances.map(row => (
  label: str(row.p) + " · " + str(row.seed).slice(6),
  n: row.order,
  inherited: row.caps.last().inherited.covered,
  planted: row.caps.last().planted.covered,
))
#let blue = rgb("236c85")
#let dark = rgb("233446")
#let pale = rgb("b3c9d4")
#let graph = grid(
  columns: (65pt, 1fr, 76pt),
  gutter: 8pt,
  row-gutter: 5pt,
  [*Prime · seed*], [*Share of fibre covered*], align(right)[*Points covered*],
  ..rows.map(row => (
    text(dark, row.label),
    block(width: 100%, height: 8pt, fill: rgb("f1f4f5"), radius: 2pt)[
      #place(left, rect(width: (row.planted / row.n) * 100%, height: 8pt, fill: blue, stroke: none, radius: 2pt))
      #place(left, rect(width: (row.inherited / row.n) * 100%, height: 8pt, fill: pale, stroke: none, radius: 2pt))
    ],
    align(right, text(dark, str(row.inherited) + " → " + str(row.planted))),
  )).flatten(),
)
#let chart = block(width: 100%, inset: 9pt, fill: rgb("fafcfc"), stroke: 0.5pt + rgb("dce5e8"), radius: 4pt)[
  #set text(size: 8.5pt, fill: dark)
  #graph
  #v(6pt)
  #box(width: 9pt, height: 6pt, fill: pale) Inherited
  #h(12pt)
  #box(width: 9pt, height: 6pt, fill: blue) Additional planted coverage
  #v(3pt)
  Bars end at the fraction of the full fibre. Seed labels show the day of December 2026.
]
#chart
