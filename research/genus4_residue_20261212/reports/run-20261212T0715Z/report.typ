#let ink = rgb("#143448")
#let teal = rgb("#00685e")
#let study = "https://github.com/isogeny-labs/crypto/tree/e1456477c21273f9e6d87255ee1624be1b4c2dd6/research/genus4_residue_20261212/"
#let refurl(url,label)=text(fill:teal,link(url,underline(label)))
#let file(path,label)=refurl(study+path,label)
#set document(title:"Genus four pullbacks with non-rational support")
#set page(paper:"a4",margin:(x:18mm,y:19mm),
header: context {set text(size:8pt,fill:teal,weight:"bold"); [ISOGENY LABS   /   FINITE FIELD GEOMETRY #h(1fr) 12 DECEMBER 2026]},
footer: context {set text(size:8pt,fill:ink); [#link("https://github.com/isogeny-labs/crypto/pull/7936")[PR 7936]   /   rh1-bb1cde3ab7a93208   /   #raw("[pcc:unverified]") #h(1fr) #counter(page).display("1 / 1",both:true)]})
#set text(font:"DejaVu Sans",size:11.3pt,fill:ink)
#set par(leading:0.72em)
#show heading.where(level:1): set text(size:20pt,fill:ink)
#show heading.where(level:2): set text(size:13pt,fill:teal)
= Genus four pullbacks over F11 and F41

#text(size:12pt)[At $q=11$, the selected fibre has *no rational point* over $K=bb(F)_(q^4)$. At $q=41$, only two of its four points are rational over $K$. Both traces reduce to degree-four divisors over the base field.]

#image("orbits.svg",width:100%)

== The two representatives

On $C_q:Y^2=R_q (v)$ take the four points cut out by $A_4 (v)=0$ and $Y=B_4 (v)$, then subtract twice the fibre above infinity. Lists start at the constant coefficient. The source points use the packed power basis.

#block(fill:rgb("#eef5f4"),width:100%,inset:9pt,radius:4pt)[
  *F11   ·   order 71   ·   P = (12413, 9848)*
  #linebreak()
  #raw("R  = [5, 4, 0, 1, 10, 10, 3, 9, 0, 5, 6]")
  #linebreak()
  #raw("A₄ = [0, 4, 1, 6, 1]     B₄ = [4, 9, 10, 9]")
  #v(5pt)
  *F41   ·   order 707,249   ·   P = (839412, 2312754)*
  #linebreak()
  #raw("R  = [29, 8, 22, 24, 32, 31, 29, 29, 40, 2, 37]")
  #linebreak()
  #raw("A₄ = [38, 36, 1, 39, 1]  B₄ = [23, 13, 4, 33]")
]

The order-four parameter at 11 gives two rational branch points above the conic denominator. The order-three parameter at 41 gives a conjugate pair. The first qualifying seeds were 3 and 4. These selected examples give no estimate of how often the method succeeds.

#text(size:9.2pt)[#file("PROTOCOL.md","Selection rule")  ·  #file("witness-11.txt","F11 coordinates and exclusions")  ·  #file("witness-41.txt","F41 coordinates and exclusions")]

#pagebreak()
= Checking the trace without splitting

For a map $(N/J,Y m/l)$ and a point $(x,y)$, take the monic polynomial $A$ proportional to $N-x J$. Compute $B=y l m^(-1) mod A$. The #file("residue.rs","pullback code") checks $B^2=R mod A$ in this ring. It joins four disjoint conjugate fibres by the Chinese remainder theorem before any factorization.

#image("maps.svg",width:100%)

== Correct the origin and project back

Each origin fibre is equivalent to two branch points and a hyperelliptic pair. Treating it as four copies of one branch point introduces a nonzero two-torsion error. The error cancels in the full trace. The #file("trace.rs","group check") includes it for each individual pullback.

The #file("push.rs","projection check") adds every closed point’s full Frobenius orbit. Both the 16 original terms and the compact representative project to $[4]P$. The first projections are (2099, 2901) and (2612249, 428024). Multiplication by 18 and 530,437 respectively recovers the inputs on these subgroups.

== An independent check over the base field

The #file("verify.rs","standalone checker") reads the two text files. For the degree-16 support $A_(16)$ and degree-four support $A_4$, it checks both ordinate signs and $a^2-R b^2=c A_(16) A_4$. The norm scalars are 3 and 9. This certifies the reduction separately from computing the class order.

#text(size:9.4pt)[Run #file("replay.sh","sh replay.sh") with stable Rust. Both cases completed, with six tests each and exact output comparison. Shared Linux, rustc 1.100.1, source e1456477c212. No timing claim. Repeated roots, overlapping conjugate supports and nonunit denominators remain outside this chart.]

#text(size:9.3pt)[
#refurl("https://github.com/isogeny-labs/crypto/pull/7932","F17 predecessor")  ·  #refurl("https://arxiv.org/abs/2309.01959","Bruin and Kulkarni, Remark 3.3")  ·  #refurl("https://doi.org/10.1090/S0025-5718-1987-0866101-0","Cantor")  ·  #refurl("https://github.com/isogeny-labs/crypto/blob/codex/genus4-residue-20261212/research/genus4_residue_20261212/README.md","Derivation, counts and limitations")]
