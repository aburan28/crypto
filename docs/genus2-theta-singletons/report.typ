#set page(paper: "a4", margin: (x: 18mm, y: 16mm))
#set text(font: "Libertinus Serif", size: 12pt, fill: rgb("#173348"))
#set par(leading: 0.58em)
#let tag(body) = text(size: 9pt, weight: "bold", fill: rgb("#117668"), body)
#show link: underline
#tag[FINITE FIELDS   /   T-883 #h(1fr) 16 DECEMBER 2026]
#v(3pt)
#text(size: 22pt, weight: "bold")[One rational point on a smooth theta curve]
#v(1pt)
Over an odd prime field, a smooth geometrically irreducible genus-two theta curve can have just one rational
point exactly when $p in {3, 5, 7, 11}$. The Abel embedding identifies the curve
with its theta divisor. It remains one-dimensional over the algebraic closure.

#image("counts.svg", width: 100%)
#text(size:10pt)[T-883  /  Exact counts of equations, including isomorphic models. All 552,519 monic quintics in five fields were checked without sampling. The diagram uses $y^2=x^5-x+2$ over $bb(F)_5$.]

#tag[WHY THE ENUMERATION SUFFICES]

The #link("https://math.mit.edu/~poonen/papers/Qpoints.pdf#page=220")[Hasse–Weil bound]
gives $1 >= q+1-4 sqrt(q)$ for a one-point curve, so $q <= 16$.
The hyperelliptic involution fixes the unique rational point. Sending its branch
value to infinity gives a degree-five model. Scaling the coordinates makes it
monic. See #link("https://antsmath.org/ANTSXVI/papers/Howe.pdf#page=4")[Howe, §2] and
#link("https://www.jmilne.org/math/xnotes/JVs.pdf#page=7")[Milne, Prop. 2.3].

Over five, $x^5=x$ on field elements. The right side is always the nonsquare 2
and the derivative is $-1$. The smooth point at infinity maps to the identity.
Over thirteen, a one-point curve would have a twist with $2(13+1)-1=27$ points.
#link("https://jtnb.centre-mersenne.org/item/JTNB_1991__3_2_261_0.pdf#page=6")[Serre’s formula in Perret, Theorem 5] gives a maximum of 26.

#tag[EXAMPLE QUINTICS]

#table(columns: (1fr,1fr,1.65fr,1fr),inset: 6pt,stroke: none, fill: (x,y) => if y == 0 {rgb("#e4efee")}, align: center, [$p=3$], [$p=5$], [$p=7$], [$p=11$], [$x^5+2x+2$], [$x^5+4x+2$], [$x^5+x^3+5x^2+5x+5$], [$x^5+7$])

#tag[REPRODUCIBLE FINITE CHECK]

The polynomial gcd agreed with a sieve for squared factors on every model.
For every smooth model, root-table counts matched direct substitution.
All five fields passed in both debug and optimized builds. This classification
leaves nonprime fields and characteristic two outside its scope.

#text(size:10pt)[
  #link("https://github.com/isogeny-labs/crypto/tree/aae37196183362636b863c8bc1c9b7991b24c8a9/docs/genus2-theta-singletons")[Source and reproduction commands, commit aae3719618] · Rust 1.98.1 · shared CPU, exp build and exp compute. Deterministic checks, no seeds or timing claim. Counts in census.txt beside this report.
]
