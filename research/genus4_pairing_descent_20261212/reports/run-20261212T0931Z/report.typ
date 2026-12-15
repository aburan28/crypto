#let ink = rgb("#153549")
#let teal = rgb("#006757")
#let study = "https://github.com/isogeny-labs/crypto/blob/984d3b3b3d48a2c628f4e2e5c1dbaaed0749de8b/research/genus4_pairing_descent_20261212/"
#let refurl(url,label)=text(fill:teal,link(url,underline(label)))
#let file(path,label)=refurl(study+path,label)
#set document(title:"Fields of definition of pairings on the F11 genus four kernels")
#set page(paper:"a4",margin:(x:18mm,y:19mm),
header: context {set text(size:8pt,fill:teal,weight:"bold"); [ISOGENY LABS   /   FINITE FIELD GEOMETRY #h(1fr) 12 DECEMBER 2026]},
footer: context {set text(size:8pt,fill:ink); [#link("https://github.com/isogeny-labs/crypto/pull/7960")[PR 7960]   /   rh1-bb1cde3ab7a93208   /   #raw("[pcc:unverified]") #h(1fr) #counter(page).display("1 / 1",both:true)]})
#set text(font:"DejaVu Sans",size:11.2pt,fill:ink)
#set par(leading:0.65em)
#show heading.where(level:1): set text(size:19pt,fill:ink)
#show heading.where(level:2): set text(size:13.5pt,fill:teal)
= Perfect symmetric pairings in degree four

#text(size:12pt)[Each finite kernel of the fixed genus four carrier over $bold(F)_(11)$ has a perfect symmetric pairing into the fourth roots of unity *exactly when the extension degree is a multiple of four*. No extension admits a perfect skew-symmetric or alternating pairing.]

#image("degrees.svg",width:100%)

The bars count pairings on either kernel separately in the bases of #refurl("https://github.com/isogeny-labs/crypto/blob/43040f7d74cd934a6c050abdfe2829728da57c9a/research/genus4_kernel_orbits_20261212/README.md","PR 7952"). Of the 458,752 perfect symmetric forms over the splitting field, one seventh already exist over the quartic field.

== An explicit identification

Write both groups as three cyclic factors of order four followed by two of order two. The map from the trace kernel to its dual simply swaps the first and third coordinates. The same swap is its inverse.

#block(fill:rgb("#e6f3ef"),width:100%,inset:9pt,radius:4pt)[
$ J(a,b,c,d,e) = (c,b,a,d,e), quad J^(-1)(p,q,r,s,t)=(r,q,p,s,t) $
$ B((a,b,c,d,e),(p,q,r,s,t)) = a r + b q + c p + 2 d s + 2 e t space (mod 4) $]

Here $B$ is the exponent of the induced symmetric pairing on either group. Fourth-power Frobenius adds $2 a$ to the third trace coordinate and $2 r$ to the first dual coordinate. The swap intertwines these two actions.

#image("swap.svg",width:100%)

These hexadecimal IDs give two rows of the #file("witness.tsv","full matching"). Over the quadratic field, Frobenius squared changes the exponent on the first generator paired with itself from 0 to 2. The swap therefore first works in degree four.

#text(size:9.2pt)[#file("fixtures/trace.tsv","Trace tuples")  ·  #file("fixtures/dual.tsv","Dual classes")  ·  #file("tables.rs","Checks on points")  ·  #refurl("https://github.com/isogeny-labs/crypto/blob/codex/genus4-pairing-descent-20261212/research/genus4_pairing_descent_20261212/README.md","Full derivation")]

#pagebreak()
= Which pairings descend?

Frobenius $F$ has order eight on the kernels. It raises fourth roots of unity to power 11, negating exponents modulo four. A matrix $P$ over an extension of degree $m$ must satisfy

$ (F^m)^t P F^m = (-1)^m P space (mod 4). $

The operation $P arrow.r -F^t P F$ has eighth power the identity. Its powers indexed by $m$ and $d = gcd(m,8)$ generate the same subgroup. Read the row for $d$ below. Subtracting the preceding row counts forms whose smallest field has exactly that degree.

#block(width:100%)[
#set text(size:10.5pt)
#table(columns:(0.67fr,1fr,1.24fr,0.98fr,1fr),align:(center,right,right,right,right),stroke:none,inset:7pt,fill:(x,y)=>if y==0 {teal} else if calc.odd(y){rgb("#eff5f6")} else {white},
..("Degree","Symmetric","Perfect sym.","Skew","Alternating").map(it=>text(weight:"bold",fill:white,it)),
[1],[128],[0],[64],[16],
[2],[4,096],[0],[2,048],[256],
[4],[524,288],[65,536],[131,072],[4,096],
[8],[2,097,152],[458,752],[262,144],[8,192])]
The tests overlap. The last two columns contain no perfect forms. A zero diagonal implies skew symmetry by expansion at a sum. Skew symmetry alone allows a diagonal exponent of two.

== The obstruction in small degrees

Let $X,Y,Z,R,S$ be the five generators. Write $c,e,f$ for the entries of a symmetric form on $(X,Z),(Y,Z),(Z,Z)$. Frobenius squared sends $R$ to $R+2Y$, sends $X$ to $X+2Y+Z$ and fixes $Z$. Invariance on $(R,Z),(X,Z),(X,X)$ in that order gives

$ 2e=0, quad 2e+f=0, quad 2c+f=0 space (mod 4). $

So $2Z$ pairs trivially with everything. This rules out a perfect symmetric form in degrees one and two.

== Counting the perfect forms

Reduce the first three rows and columns modulo two. Divide the bottom two-by-two block by two. Perfection requires both binary blocks to be invertible, since the equations on points killed by two are block triangular. For skew forms the first block is alternating of odd size and always singular.

For symmetric forms, the quartic condition leaves four invertible first blocks. Degree eight allows 28. There are four invertible last blocks, 64 lifts of each first block and 64 choices of mixed entries. Multiplying gives the two positive totals above.

#text(size:9.4pt)[#file("replay.sh","sh replay.sh")  ·  #file("check-lean.sh","sh check-lean.sh")  ·  #file("results.txt","Exact counts")  ·  #file("controls.rs","Nine controls")  ·  #file("Descent.lean","Proofs")]

#text(size:9.2pt)[Shared Linux, rustc 1.100.1 and Lean 4.35.0. Source 984d3b3b3d48. The comparison concerns these finite kernels only.]
