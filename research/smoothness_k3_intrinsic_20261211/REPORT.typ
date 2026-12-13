#set document(title: "Intrinsic height-four sections on an elliptic K3")
#set page(paper: "a4", margin: (x: 1.7cm, y: 1.6cm), numbering: "1")
#set text(font: "Libertinus Serif", size: 11pt, fill: rgb("263847"))
#set par(leading: 0.59em)
#show heading.where(level: 1): set text(size: 15pt, fill: rgb("236c85"))
#show link: set text(fill: rgb("236c85"))

#text(size: 25pt, weight: "bold")[Intrinsic height-four sections on an elliptic K3]

#text(size: 10pt)[11 December 2026 · Follow-up to #link("https://github.com/isogeny-labs/crypto/pull/7004")[crypto \#7004] · #raw("[pcc:unverified]")]

= Complete witness comparison

The solver takes the coordinates of a target on a fixed prime-order fibre and returns polynomial sections of height four passing through the target. It computes the formal square root through the supplied ordinate and eliminates the last unknown numerator coefficient before rechecking the full section equation.

Both methods returned identical complete witness sets for all 54 affine targets. All eight signed planted sections were recovered. The producer replay is byte-identical. #raw("[pcc:unverified]")

#include "coverage-content.typ"

#table(columns: (auto, auto, auto, auto, auto, auto),
  align: right, stroke: (x: none, y: 0.35pt + rgb("dce5e8")), inset: 5pt,
  [*Field*], [*Witnesses*], [*Triples*], [*Quadratic cases*], [*Replay checks*], [*Exhaustive tuples*],
  [13], [22], [39,546], [250], [36,722], [514,098],
  [29], [10], [878,004], [974], [848,754], [25,462,116],
)

The candidate uses two prefix evaluations per triple. The exhaustive reference enumerates four free coefficients per target. The table records different kinds of arithmetic work and contains no measured timing. #raw("[pcc:unverified]")

= Why the elimination is complete

The square-root recurrence divides by $2y_0$, which is nonzero on the admitted affine targets. Holding the first three free coefficients of $X$ fixed, let $v$ be its fourth. Its first appearance is at degree four. Consequently $y_7(v)$ is affine. If it vanishes identically, $y_8(v)$ is quadratic with leading coefficient $(3x_0-m^2)/(2y_0)$, where $m=(3x_0^2+A_0)/(2y_0)$. The leading coefficient could vanish only at a flex. The prime-order target group has no nonzero three-torsion. At most two choices of $v$ reach the full polynomial check. #raw("[pcc:unverified]")

= Scope and sources

The explicit model has a squarefree degree-24 discriminant over both fields. The instrument searches its full affine height-four slice, and the orthogonal and translated tables of #link("https://github.com/isogeny-labs/crypto/pull/7004")[\#7004] concern a different K3. Converting that pencil and running the denominator cases at heights six and eight remain open.

#link("https://github.com/isogeny-labs/crypto/pull/7786")[Protocol, source, raw results and replay] · #link("https://arxiv.org/abs/0907.0298")[Schütt and Shioda, Elliptic Surfaces, §§7.12, 11.8 and 12.1]
