#let ink = rgb("#142e49")
#let teal = rgb("#00685e")
#let study = "https://github.com/isogeny-labs/crypto/tree/a860816fdac5d136332242064f53b83cc7d896f2/research/genus4_trace_f17_20261212/"
#let refurl(url,label) = text(fill:teal,link(url,underline(label)))
#let file(path,label) = refurl(study + path,label)
#set document(title:"A genus four trace divisor over F17")
#set page(paper:"a4",margin:(x:18mm,y:19mm),
  header: context {set text(size:8pt,fill:teal,weight:"bold"); [ISOGENY LABS    /    FINITE FIELD GEOMETRY #h(1fr) 12 DECEMBER 2026]},
  footer: context {set text(size:8pt,fill:ink); [#link("https://github.com/isogeny-labs/crypto/pull/7932")[PR 7932]   /   rh1-bb1cde3ab7a93208   /   #raw("[pcc:unverified]") #h(1fr) #counter(page).display("1 / 1",both:true)]})
#set text(font:"DejaVu Sans",size:11.3pt,fill:ink)
#set par(leading:0.68em)
#show heading.where(level:1): set text(size:21pt,fill:ink)
#show heading.where(level:2): set text(size:13pt,fill:teal)
= A genus four trace divisor over F17

#text(size:12pt)[A point of order *20,897* on an elliptic curve over a quartic extension gives a class of exactly that order on a genus four Jacobian over F17. We checked its order directly in two coordinate systems.]

#image("trace.svg",width:100%)

== A representative over the base field

Take $C: Y^2=R(v)$ with the coefficients of $R$ given below in ascending order. Let $infinity_+$ and $infinity_-$ be the two points where $Y/v^5$ tends to $+1$ and $-1$, and let $H=infinity_+ + infinity_-$. The class is represented by the three points over the roots of $A_3$, plus $infinity_+$, minus $2H$.

#block(fill:rgb("#eef5f4"),inset:10pt,width:100%,radius:4pt)[
  #raw("R = [5, 13, 15, 5, 4, 8, 7, 10, 10, 1, 1]")
  #v(2pt)
  $ A_3(v) = v^3 + 3v^2 + 6v + 16, quad Y = B_3(v) = 2v^2 + 10v + 1 $
]

The cubic is irreducible and divides $R-B_3^2$. Both reductions give the same coefficients. #file("compact.rs","Direct projection") of this small divisor agrees with projection of all 16 original terms on every elliptic factor. The twelve cross terms vanish, and the four diagonal entries agree with multiplication by four.

== Reproduce the calculation

#file("PROTOCOL.md","Protocol")  ·  #file("replay.sh","sh replay.sh")  ·  #file("main.rs","Rust entry point")  ·  #file("witness.txt","All coordinates")
#linebreak()
#text(size:9.3pt)[One fixed case on shared Linux with rustc 1.100.1. Five tests passed and the deterministic output matched byte for byte. Source commit a860816fdac5. No performance measurements or general density estimate. Independent review remains open.]

#pagebreak()
= How the checks fit together

With $sigma$ the 17th-power Frobenius, the four curves $E_i$ have equations $y^2=product_(j!=i)(X-alpha_j)$. Their packed branch values are 44000, 14809, 21071 and 14062 in conjugate order. The integer encoding is the base-17 expansion in the power basis of $K$, constant first.

== Two covers with five common branch points

The genus two halves use $F(u)=u^4+6u^2+9u+14$. They share its four roots and infinity. Two distinct extra branch points give a Klein four cover of the line with seven branch points. Riemann–Hurwitz gives $2g-2=-8+14=6$. The #file("carrier.rs","reconstruction") parametrizes the conic quotient, recovers $R$, and checks all four morphisms as polynomial identities after clearing denominators.

#image("counts.svg",width:100%)
#text(size:9pt)[Source   #file("field.rs","field.rs") and #file("witness.txt","witness.txt"). The independent count on $E_0$ gives 83,588 points and trace $-66$. The excess 264 is $-4 times (-66)$. The curve counts give $L(T)=1+66T^4+83521T^8$.]

== The origin changes each pullback

The #file("trace.rs","origin fibre") comprises two branch points $W,W'$ over $v^2=14$ and a hyperelliptic pair. Subtracting $4W$ alone leaves the two-torsion class $[W'-W]$. Multiplication by 20,897 detects this error on every single fibre. The four corrections cancel in the trace. #file("jacobian.rs","Cantor reduction") after moving either branch point to infinity verifies the order and produces the representative on page one.

== What Proposition 4 rules out

For $Q=17^4$, the prime 20,897 divides none of $Q-1,Q,Q+1$. No faithful translation action of this subgroup on the projective line over $K$ exists. The transfer uses conjugate divisor pullbacks. It requires no such action.

#text(size:9.1pt)[
#refurl("https://doi.org/10.1007/978-3-642-55220-5_3","Faugère et al., Proposition 4")  ·  #refurl("https://arxiv.org/abs/2309.01959","Bruin and Kulkarni, Remark 3.3")  ·  #refurl("https://doi.org/10.1093/ietfec/e89-a.5.1246","Arita, quartic descent")  ·  #refurl("https://github.com/isogeny-labs/crypto/blob/codex/genus4-trace-f17-20261212/research/genus4_trace_f17_20261212/README.md","Full argument and related repository studies").]
