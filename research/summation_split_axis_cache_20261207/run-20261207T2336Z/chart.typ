#set page(width: 170mm, height: 64mm, margin: 7mm)
#set text(font: "DejaVu Sans", size: 9pt)
#let rows = csv("results.csv")
#let cell(i) = {
  let r = rows.at(i)
  let ratio = float(r.at(9)) / float(r.at(8))
  let fill = if ratio >= 20 { rgb("#a33e39") } else if ratio >= 10 { rgb("#cc7867") } else { rgb("#e8d9d2") }
  let ink = if ratio >= 20 { white } else { black }
  rect(width: 25mm, height: 8mm, fill: fill, stroke: white, inset: 1mm)[#align(center)[#text(fill: ink)[#str(calc.round(ratio, digits: 1))×]]]
}
#text(size: 12pt, weight: "bold")[Modeled L1 data misses · candidate / baseline]
#v(3mm)
#grid(columns: (31mm, 27mm, 27mm, 27mm, 27mm), gutter: 1mm, align: (left, center, center, center, center),
 [Prime / width], [16], [32], [48], [58],
 [4099], cell(1), cell(2), cell(3), cell(4),
 [4294967291], cell(5), cell(6), cell(7), cell(8),
)
#v(3mm)
#text(size: 7.5pt, fill: rgb("#4e5964"))[Callgrind two-level cache model · correlated inputs · not hardware timing]
