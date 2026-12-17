#set page(paper: "a4", margin: (x: 18mm, y: 16mm))
#set text(font: "Libertinus Serif", size: 12pt, fill: rgb("#173348"))
#set par(leading: 0.55em)
#let tag(body) = text(size: 9pt, weight: "bold", fill: rgb("#117668"), body)
#show link: underline
#tag[FINITE FIELDS   /   T-886 #h(1fr) 16 DECEMBER 2026]
#v(4pt)
#text(weight: "bold", size: 24pt)[One rational point on two conjugate axes]
#v(1pt)
An ordinary abelian surface can be simple over its finite base field and have a
theta divisor whose only rational point is the origin. Such examples exist over
every finite field. Over the quadratic extension they split into two elliptic curves.

#image("axes.svg", width: 100%)
#text(size: 10pt)[Left, the two elliptic components shown schematically near their intersection. Right, exact counts over $bb(F)_17$ for the chosen polarizations. Simplicity refers to the base field.]

#tag[WHY THE COMPONENTS MATTER]

For $q>16$ the Weil bound gives a smooth genus-two curve more than one point.
Instead take the Weil restriction of $E$ from $K=bb(F)_(q^2)$ to $k=bb(F)_q$.
The product polarization descends with its two axes. In product coordinates
a rational point is $(P,sigma P)$, where $sigma$ is conjugation. If either
coordinate is the origin, both are. The divisor is singular at this point.

#tag[HOW TO DISTINGUISH THE SURFACES]

For ordinary $E$ of trace $t$ over $K$, an elliptic subvariety exists over $k$
exactly when $2q+t$ is a square. Indeed an elliptic curve of trace $s$ over $k$
has trace $s^2-2q$ over $K$. Adjunction and the elliptic isogeny classification
give the test. Both $t=plus.minus 1$ occur, and the candidate squares differ by two.

#table(columns:(2fr,1fr,1fr,1fr),inset:5pt,stroke:none,align:center,
fill:(x,y)=>if y==0 {rgb("#e4efee")},
[Equation over $K$, $u^2=3$], [Points over $K$], [$2q+t$], [Simple over $k$],
[$y^2=x^3+x+5+u$], [291], [33], [Yes],
[$y^2=x^3+2x+2$], [323], [1], [No])

#tag[REPRODUCTION AND SCOPE]

#text(size: 10.5pt)[
#link("https://github.com/isogeny-labs/crypto/tree/6eebba9ce8cb8e8bd0a3afa0a3e493e57d09cccf/docs/genus2-theta-descent")[Proof, data and replay, 6eebba9ce8] · Rust 1.98.1, shared CPU. Both builds reproduced 84,099 and 83,011 curve points over the quartic field. Lean checks the fixed-point and square arguments. The geometric proof uses #link("https://arxiv.org/pdf/math/0607515#page=3")[Weil’s classification] and #link("https://www.numdam.org/article/ASENS_1969_4_2_4_521_0.pdf#page=17")[Waterhouse’s trace theorem].]
