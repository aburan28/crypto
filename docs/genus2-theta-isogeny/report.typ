#set page(paper: "a4", margin: (x: 17mm, y: 16mm))
#set text(font: "Libertinus Serif", size: 12pt, fill: rgb("#183952"))
#set par(leading: 0.52em)
#let tag(body) = text(size: 9pt, weight: "bold", fill: rgb("#087264"), body)
#show link: underline
#tag[FINITE FIELDS   /   T-891 #h(1fr) 16 DECEMBER 2026]
#v(3pt)
#text(weight: "bold", size: 23pt)[One isogeny class, two rational theta counts]

Over $bb(F)_17$, the two surfaces below have the same Weil polynomial
$T^4+T^2+289$. Their chosen theta divisors have 1 and 18 rational points.
The least degree of an isogeny between the underlying surfaces over this field
is *36*, in either direction.

#image("isogeny.svg", width: 100%)
#text(size:10pt)[Here $R$ is restriction of scalars from $K=bb(F)_17 [u] slash (u^2-3)$.
The arrows show degrees. The bars count points on the chosen divisors.]

#tag[THE TWO SURFACES]

On $A=R(E)$, where $E: y^2=x^3+x+5+u$, Frobenius exchanges the axes.
Their intersection is the only rational point on their union.
On the Jacobian $J$ of $y^2=(x^3+x+3)(x^3+8x+14)$, the Abel image has
16 affine points and two at infinity.

#tag[EXCLUDING LOWER DEGREES]

The two isomorphic sources $A$ and $A'$ allow a choice of pullback with
$x^2 <= 12 d$ where $d$ is the degree. The two-torsion comparison makes $d$ a multiple of four.
Together with $d=x^2-33y^2$ this leaves 4, 12, 16 and 36 in the range studied.
The elliptic components can satisfy all constraints only at 36, with degrees
five and seven.

#tag[REALIZING THE MINIMUM]

The two elliptic maps give $M$ of degree 144. On two-torsion the target
has a unique Frobenius-stable plane. It agrees with both the image of $M$
on two-torsion and the kernel of the dual quotient. Thus $M$ lifts to $J$,
and the lift has degree $144/4=36$.

#text(size: 10pt)[
#link("https://github.com/isogeny-labs/crypto/tree/3da3347c7156297ec83e9b6316dd70c17f1189b8/docs/genus2-theta-isogeny")[Proof, sources and replay at 3da3347c71]
· Shared CPU · Rust 1.100.1, both builds · Lean 4.35.0 checks the conditional integer bound. The geometry and descent are written proofs.
#link("https://arxiv.org/pdf/2101.00917#page=2")[Florit–Smith, §2.1] · #link("https://www.jmilne.org/math/xnotes/AVs.pdf#page=21")[Milne, §§12 and 19].]
