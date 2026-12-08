#set page(width: 180mm, height: 90mm, margin: 8mm)
#set text(font: "DejaVu Sans", size: 9pt)
#let data = csv("results.csv")
#let row(i) = {
  let r = data.at(i)
  let empty = int(r.at(3))
  let nonempty = int(r.at(4))
  (r.at(0), grid(columns: (82mm * nonempty / 512, 82mm * empty / 512), gutter: 0mm, rect(width: 100%, height: 6mm, fill: rgb("#2a9d8f"), stroke: none), rect(width: 100%, height: 6mm, fill: rgb("#aab6c5"), stroke: none)), str(nonempty), str(empty))
}
#text(size: 12pt, weight: "bold")[Rust asymmetric-grid checks · 512 cases per field]
#v(3mm)
#grid(columns: (31mm, 84mm, 18mm, 18mm), gutter: 1mm, align: (left, left, right, right),
  [Prime], [Nonempty / empty solution sets], [Nonempty], [Empty],
  ..row(1), ..row(2), ..row(3), ..row(4), ..row(5),
)
#v(3mm)
#text(size: 7.5pt, fill: rgb("#4e5964"))[Producer-written differential and grid check · no timing claim]
