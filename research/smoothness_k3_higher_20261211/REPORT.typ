#set document(title: "Higher-height section search on the original elliptic K3")
#set page(paper: "a4", margin: (x: 1.7cm, y: 1.6cm), numbering: "1")
#set text(font: "Libertinus Serif", size: 11pt, fill: rgb("263847"))
#set par(leading: 0.59em)
#show heading.where(level: 1): set text(size: 15pt, fill: rgb("236c85"))
#show link: set text(fill: rgb("236c85"))

#text(size: 24pt, weight: "bold")[Higher-height section search on the original elliptic K3]

#text(size: 10pt)[11 December 2026 · #link("https://github.com/isogeny-labs/crypto/pull/7800")[crypto \#7800] · #raw("[pcc:unverified]")]

= Exact results

The extended solver searches normalized denominators and polynomial numerators for sections of heights six and eight. On the explicit model over F₅, its full witness sets matched exhaustive enumeration in all eight target-height cases. The exhaustive reference checked 20 million tuples and the height-eight $P+N$ control was recovered. #raw("[pcc:unverified]")

#include "coverage-content.typ"

#table(columns: (1fr,auto,auto), align: (left,right,right), stroke: (x: none, y: 0.35pt + rgb("dce5e8")), inset: 6pt,
  [*Search boundary*], [*Height six*], [*Height eight*],
  [F₅ prefixes explored], [93,750], [3,906,250],
  [F₅ exhaustive tuples], [468,750], [19,531,250],
  [F₅ accepted witnesses], [18], [17],
  [Original rank-nine fixtures checked], [8], [8],
  [Original reconstructions recovered after search], [8], [8],
)

= From the original pencil to polynomial witnesses

Projection from the zero section replaces the ternary cubic by a binary quartic. Its invariants give a short Weierstrass model. The explicit map agrees with the fibre scaling at the target. The eight degree-24 discriminants were squarefree. The controls were evaluated in the original plane group law at 24 parameters per witness. Sixteen samples reconstruct the rational coordinates and eight confirm the interpolation. The solver recovered the witness after hiding the last numerator coefficient, both with its denominator fixed and with the last denominator coefficient searched. #raw("[pcc:unverified]")

= Why the coefficient step terminates

With the lower numerator coefficients and denominator fixed, the final numerator coefficient enters the square-root series at degree $d=4+2m$. Forbidden terms below degree $2d$ are affine in it. If they vanish identically, the degree-$2d$ term is quadratic, with nonzero leading coefficient away from flex targets. The candidate rechecks all polynomial coefficients and primitivity. For the smallest original prime, the complete enumeration would still visit about $1.13 times 10^18$ prefixes at height six and $1.21 times 10^27$ at height eight. The original panel checks coefficient completion and the F₅ panel checks complete coordinate-only search. #raw("[pcc:unverified]")

#link("https://github.com/isogeny-labs/crypto/pull/7004")[Original rank-nine fixtures] · #link("https://github.com/isogeny-labs/crypto/pull/7786")[Height-four solver] · #link("https://arxiv.org/abs/0907.0298")[Schütt and Shioda, Elliptic Surfaces]
