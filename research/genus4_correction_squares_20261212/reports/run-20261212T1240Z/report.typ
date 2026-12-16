#let ink = rgb("#153549")
#let teal = rgb("#006757")
#let study = "https://github.com/isogeny-labs/crypto/blob/9628a02c2fe1ec84166d069f4e116cf6cf1da5a5/research/genus4_correction_squares_20261212/"
#let refurl(url,label)=text(fill:teal,link(url,underline(label)))
#let file(path,label)=refurl(study+path,label)
#set document(title:"Quadratic roots of quartic corrections on the F11 genus four kernels")
#set page(paper:"a4",margin:(x:18mm,y:19mm),
header: context {set text(size:8pt,fill:teal,weight:"bold"); [ISOGENY LABS   /   FINITE FIELD GEOMETRY #h(1fr) 12 DECEMBER 2026]},
footer: context {set text(size:8pt,fill:ink); [#link("https://github.com/isogeny-labs/crypto/pull/7996")[PR 7996]   /   rh1-bb1cde3ab7a93208   /   #raw("[pcc:unverified]") #h(1fr) #counter(page).display("1 / 1",both:true)]})
#set text(font:"DejaVu Sans",size:11.5pt,fill:ink)
#set par(leading:0.65em)
#show heading.where(level:1): set text(size:19pt,fill:ink)
#show heading.where(level:2): set text(size:13.5pt,fill:teal)
= Which quartic corrections are squares?

Above the 2,816 quadratic classes of #refurl("https://github.com/isogeny-labs/crypto/blob/c239beebd4d2172f4171e0a34b4850925cb24b7d/research/genus4_descent_obstructions_20261212/README.md","PR 7992"), *10,240 of 425,984* quartic targets have compatible roots. Every class admits a root of the identity. *None admits a root of the original $F^4$* preserving the chosen pairing. Counts apply separately to either fixed genus four kernel over $bold(F)_(11)$.

#image("targets.svg",width:100%)

== A test for a compatible root

Write $T_h$ for a shear and $alpha$ for conjugation by $F^2$. A quadratic correction $h$ must make $T_h F^2$ preserve the chosen lift of the pairing. The square is
$ (T_h F^2)^2 = T_(h + alpha h) F^4. $

Let $S$ be the stabilizing shears. Every quadratic solution differs from any other by an element of $S$. This group has exponent two and $alpha^2=1$. So the possible square corrections form a translate of $W=(1+alpha) S$.

The #file("actions.tsv","action table") gives one root of the identity for each combination of action and defect. Let $u$ be the correction with $T_u F^4 = 1$. Thus *a target $T_t F^4$ has a root exactly when $t-u in W$*. Here $u$ has word #raw("00000002"). A first-row calculation excludes the zero word from the translate in every case.

== How many roots?

Put $w=|W|$. There are $w$ attained targets per class. Each has $abs(S) \/ w$ roots, since the roots form a coset of the kernel of $1+alpha$. Conjugating by a stabilizing shear adds an element of $W$ and leaves the square unchanged. This gives $abs(S) \/ w^2$ root orbits per attained target.

#text(size:9.5pt)[#file("counts.tsv","Totals") · #file("restriction.rs","Matrix test") · #file("points_check.rs","Point composition") · #refurl("https://github.com/isogeny-labs/crypto/blob/codex/genus4-correction-squares-20261212/research/genus4_correction_squares_20261212/README.md","Full derivation")]

#pagebreak()
= Roots, missed targets and exact orders

#image("example.svg",width:100%)

For the indicated root, the trace point with ID #raw("1157") maps first to #raw("7d3b") and then to #raw("195f"). The corresponding dual IDs are #raw("001d"), #raw("008d") and #raw("00bf"). The missed target fixes the first generator but moves the second.

== Counts per quadratic class

#text(size:10.3pt)[#table(columns:(1fr,1.25fr,1.3fr,1fr,1.15fr,1.2fr),align:right,stroke:none,fill:(i,j)=>if j==0 {ink} else if calc.odd(j) {rgb("#eff5f6")},
table.header(..("Type","Classes","Targets","Hits","Roots","Orbits").map(s=>text(fill:white,weight:"bold",s))),
[E],[128],[1,024],[16],[64],[4],
[E],[128],[1,024],[8],[128],[16],
[M],[1,024],[64],[1],[64],[64],
[M],[1,536],[64],[4],[16],[4])]

Roots and orbits are per hit. E denotes elementary type and M mixed type. Every target is its own orbit. Counts use one representative per class.

== Exact orders of the quadratic operators

#text(size:10.5pt)[#table(columns:(1.4fr,1.5fr,1.45fr,1.65fr),align:right,stroke:none,fill:(i,j)=>if j==0 {ink} else if calc.odd(j) {rgb("#eff5f6")},
table.header(..("Order","Operators","Orbits","Square order").map(s=>text(fill:white,weight:"bold",s))),
[1],[512],[512],[1],
[2],[114,176],[73,728],[1],
[4],[311,296],[40,448],[2])]

In mixed case #raw("M267"), pairing #raw("0221"), class 0, all 64 roots square to the identity. The correction #raw("0000888b") cancels $F^2$ itself. The other 63 roots have order two. Across all classes, 74,240 of 114,688 root orbits square to the identity.

#text(size:9.4pt)[#file("examples.tsv","Original IDs") · #file("profiles.tsv","Class totals") · #file("orders.tsv","Orders") · #file("controls.rs","Eleven controls") · #file("Squares.lean","Lean proofs")]

#text(size:9.2pt)[#file("replay.sh","sh replay.sh targets E001 8124 4") · #file("check-lean.sh","sh check-lean.sh") · #file("lean-output.txt","Fresh replay")]

#text(size:9pt)[Shared Linux, rustc 1.100.1 and Lean 4.35.0. Source 9628a02c2fe1. Finite kernels only.]
