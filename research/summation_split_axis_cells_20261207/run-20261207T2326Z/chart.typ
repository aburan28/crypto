#set page(width: 170mm, height: 95mm, margin: 7mm)
#set text(font: "DejaVu Sans", size: 9pt)
#let rows = csv("results.csv")
#let cell(i) = {
  let reduction = (1.0 - float(rows.at(i).at(7))) * 100.0
  let fill = if reduction >= 15 { rgb("#188579") } else if reduction >= 8 { rgb("#78c3b8") } else if reduction >= 3 { rgb("#b6ded8") } else { rgb("#e1efed") }
  rect(width: 25mm, height: 8mm, fill: fill, stroke: white, inset: 1mm)[#align(center)[#str(calc.round(reduction, digits: 1))%]]
}
#text(size: 12pt, weight: "bold")[Tensor loop order · instruction reduction by case]
#v(3mm)
#grid(columns: (31mm, 27mm, 27mm, 27mm, 27mm), gutter: 1mm, align: (left, center, center, center, center),
 [Prime / width], [4], [6], [8], [11],
 [4099], cell(1), cell(2), cell(3), cell(4),
 [8191], cell(5), cell(6), cell(7), cell(8),
 [65519], cell(9), cell(10), cell(11), cell(12),
 [2147483647], cell(13), cell(14), cell(15), cell(16),
 [4294967291], cell(17), cell(18), cell(19), cell(20),
)
#v(2mm)
#text(size: 7.5pt, fill: rgb("#4e5964"))[One previously inspected system per cell · post-hoc, producer-checked · no wall-time claim]
