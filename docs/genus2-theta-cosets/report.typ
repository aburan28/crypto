#set page(paper: "a4", margin: (x: 17mm, y: 16mm))
#set text(font: "Libertinus Serif", size: 12pt, fill: rgb("#14364c"))
#set par(leading: 0.48em)
#let label(body) = text(size: 10pt, weight: "bold", fill: rgb("#007566"), body)
#show link: underline
#label[GENUS TWO   /   FINITE FIELDS #h(1fr) T-900    ·    16 DECEMBER 2026]
#v(5pt)
#text(size: 23pt, weight: "bold")[Three equal cosets on a smooth theta]
#v(3pt)
Let $q >= 17$ be an odd prime power with $q equiv 2 mod 3$.
Take an elliptic curve of trace $3-2q$ over $FF_(q^2)$ and restrict scalars to $FF_q$.
In the rational group $G$ of this surface, *each coset of $3G$ contains exactly
$(q+1)/3$ points of any smooth principal theta defined over the base field*.
Translation over that field preserves the three counts.

#v(4pt)
#image("cosets.svg",width:100%)
#v(2pt)
#label[WHY THE POINTS DIVIDE EVENLY]

Write $n_0$ for the count in $3G$ on the symmetric theta. Pull back the curve
along a degree-three isogeny whose rational image is $3G$. The resulting
genus-four curve has $3 n_0$ rational points. Its quotient by inversion is
a genus-one curve $D$. Counting both the ordinary and the negated Frobenius
fixed points gives
$ 2 \# D(FF_q) = 3 n_0 + q + 1. $

An order-three symmetry lifts to the cover. On three-torsion the image of
its fixed subgroup is a line whose two nonzero points lie on the theta.
The induced action on $D$ therefore has a geometric fixed point, forcing
$j(D)=0$. The input elliptic curve has nonzero $j$.
Since cubing permutes the base field, $D$ has $q+1$ rational points.
This determines $n_0$, and inversion exchanges the two remaining cosets.

#v(3pt)
#label[CHECK AT 17]

The Rust replay compares the sets from all 321 diagonal lifts and all
103,041 pairs on the ambient product upstairs. Both give the same 18
points. All 321 translations give the same three counts.
Lean checks the finite linear algebra and count implications. The
geometric argument is a written proof.

#v(4pt)
#line(length: 100%, stroke: 0.6pt + rgb("#b5c6ce"))
#set text(size:10pt)
#let root = "https://github.com/isogeny-labs/crypto/blob/main/docs/genus2-theta-cosets/"
#link("https://github.com/isogeny-labs/crypto/pull/8487")[PR 8487]   ·
#link(root + "README.md")[Proof and references]   ·
#link(root + "counts.txt")[Point counts]   ·
#link(root + "Cosets.lean")[Lean statements]   ·
#link("https://github.com/isogeny-labs/crypto/pull/8478")[Surface construction]
