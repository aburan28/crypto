#set page(width: 168mm, height: 76mm, margin: 8mm)
#set text(font: "DejaVu Sans", size: 9pt)
#let d = json("summary.json")
#let bar(value, color) = rect(width: 82mm * (value / d.candidate_ir), height: 7mm, fill: color, stroke: none)
#text(size: 12pt, weight: "bold")[Same-crate power-cache S4 · Callgrind instructions]
#v(3mm)
#grid(columns: (35mm, 84mm, 31mm), gutter: 1mm, align: (left, left, right),
  [Baseline], bar(d.baseline_ir, rgb("#355070")), str(d.baseline_ir),
  [Power cache], bar(d.candidate_ir, rgb("#c1744a")), str(d.candidate_ir),
  [Baseline A/A], bar(d.baseline_aa_ir, rgb("#8b9caf")), str(d.baseline_aa_ir),
)
#v(3mm)
#text(size: 7.5pt, fill: rgb("#4e5964"))[20 fixed systems · 220 calls per arm · unreviewed local observation]
