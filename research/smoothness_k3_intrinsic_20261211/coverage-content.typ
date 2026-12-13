#let rows = json("record.json").fields
#let dark = rgb("254354")
#let teal = rgb("247692")
#let pale = rgb("e7edef")
#block(width: 100%, inset: 10pt, radius: 4pt, fill: rgb("f7fafb"), stroke: 0.5pt + rgb("d5e1e7"))[
  #set text(size: 9pt, fill: dark)
  #grid(columns: (53pt, 1fr, 78pt), column-gutter: 10pt, row-gutter: 7pt,
    [*Field*], [*Affine fibre coverage*], align(right)[*Targets with a section*],
    ..rows.map(row => (
      [#row.prime],
      block(width: 100%, height: 8pt, fill: pale, radius: 2pt)[
        #place(left, rect(width: (row.hits / row.targets) * 100%, height: 8pt, fill: teal, stroke: none, radius: 2pt))
      ],
      align(right)[#row.hits / #row.targets],
    )).flatten(),
  )
  #v(5pt)
  Every finite coordinate target is included. Each bar is the exact proportion of the affine fibre.
]
