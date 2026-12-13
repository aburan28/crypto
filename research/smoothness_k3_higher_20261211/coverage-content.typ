#let evidence = json("record.json")
#let fields = (6, 8)
#let blue = rgb("25748b")
#let light = rgb("e7eef0")
#block(radius: 4pt, fill: rgb("f7fafb"), inset: 9pt, width: 100%, stroke: 0.5pt + rgb("d0dce0"))[
  #set text(size: 9pt)
  #grid(columns: (52pt,1fr,53pt,1fr,53pt), column-gutter: 7pt, row-gutter: 7pt,
    [*Height*], [*F₅ target hits*], [*Count*], [*\#7004 controls recovered*], [*Count*],
    ..fields.map(h => {
      let rows = evidence.toy.rows.filter(row => row.height == h)
      let hits = rows.filter(row => row.witnesses.len() > 0).len()
      let checked = evidence.original.len()
      let recovered = evidence.original.filter(case => case.rows.any(row => row.height == h and row.denominator_hits > 0)).len()
      (
        [#h], block(height: 7pt, width: 100%, fill: light)[#place(left, rect(height: 7pt, width: 100% * hits / rows.len(), fill: blue, stroke: none))], [#hits / #rows.len()],
        block(height: 7pt, width: 100%, fill: light)[#place(left, rect(height: 7pt, width: 100% * recovered / checked, fill: blue, stroke: none))], [#recovered / #checked],
      )
    }).flatten(),
  )
  #v(3pt)
  F₅ searched every coefficient in each selected case. The original tests supplied lower coefficients.
]
