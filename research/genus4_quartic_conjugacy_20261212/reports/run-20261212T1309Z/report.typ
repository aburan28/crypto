#let ink = rgb("#153549")
#let teal = rgb("#006757")
#let study = "https://github.com/isogeny-labs/crypto/blob/4f924bfdf48b3cc89679fd040ca43786ddccdb87/research/genus4_quartic_conjugacy_20261212/"
#let refurl(url,label)=text(fill:teal,link(url,underline(label)))
#let file(path,label)=refurl(study+path,label)
#set document(title:"Conjugacy on the F11 genus four kernels")
#set page(paper:"a4",margin:(x:18mm,y:19mm),
header: context {set text(size:8pt,fill:teal,weight:"bold"); [ISOGENY LABS   /   FINITE FIELD GEOMETRY #h(1fr) 12 DECEMBER 2026]},
footer: context {set text(size:8pt,fill:ink); [#link("https://github.com/isogeny-labs/crypto/pull/8000")[PR 8000]   /   rh1-bb1cde3ab7a93208   /   #raw("[pcc:unverified]") #h(1fr) #counter(page).display("1 / 1",both:true)]})
#set text(font:"DejaVu Sans",size:11.5pt,fill:ink)
#set par(leading:0.65em)
#show heading.where(level:1): set text(size:19pt,fill:ink)
#show heading.where(level:2): set text(size:13.5pt,fill:teal)
= Can a square recover the original action?

*No.* Even allowing every group automorphism, none of the 10,240 attained targets in #refurl("https://github.com/isogeny-labs/crypto/blob/96abad43011ea1907d46449a1e82b08dc7882333/research/genus4_correction_squares_20261212/README.md","PR 7996") is conjugate to $F^4$. The obstruction is visible in the image of $A-I$ for the target operator $A$. The counts below apply separately to each fixed genus four kernel over $bold(F)_(11)$.

#image("image.svg",width:100%)

== Why the image separates all squares

In the trace basis, $F^4$ adds $2a Z$ to a point whose first coordinate is $a$. Its displacement image has size two. Changing coordinates preserves the image size.

The cross pairing identifies the displacement of each target with a symmetric binary form $d$ on the quotient modulo doubling. The image size is $2^("rank" d)$. For an attained square there is a symmetric form $s$ and an involution $P$ induced by $F^2$ with
$ d(x,y) = s(x,y)+s(P x,P y). $

Hence $d(P x,P y)=d(x,y)$ and $d(x,P x)=0$. If $d$ had rank one, it would be $d(x,y)=ell(x)ell(y)$ for a nonzero linear functional $ell$. Its diagonal gives $ell(P x)=ell(x)$, so $d(x,P x)=ell(x)$. That contradicts the vanishing above.

== Reconciliation with the quadratic roots

#text(size:10.4pt)[#table(columns:(1.35fr,1.3fr,1.3fr,1.45fr,1.25fr),align:right,stroke:none,fill:(i,j)=>if j==0 {ink} else if calc.odd(j) {rgb("#eff5f6")},
table.header(..("Image size","Targets","Attained","Roots","Orbits").map(s=>text(fill:white,weight:"bold",s))),
[1],[2,816],[2,816],[114,688],[74,240],
[2],[21,760],[0],[0],[0],
[4],[107,520],[6,400],[245,760],[36,352],
[8],[179,200],[0],[0],[0],
[16],[114,688],[1,024],[65,536],[4,096])]

#text(size:9.5pt)[#file("counts.tsv","Totals") · #file("by_image.tsv","Image sizes") · #file("operator.rs","Point check") · #refurl("https://github.com/isogeny-labs/crypto/blob/codex/genus4-quartic-conjugacy-20261212/research/genus4_quartic_conjugacy_20261212/README.md","Full derivation")]

#pagebreak()
= Why size two is insufficient

Write $v$ for the nonzero displacement when the image has size two. Its half norms are the values $B(x,x)$ modulo four for all $x$ with $2x=v$. The reference direction is $2Z$. The 21,760 size-two cases split as follows.

#text(size:10.7pt)[#table(columns:(4fr,1fr),align:(left,right),stroke:none,fill:(i,j)=>if j==0 {ink} else if calc.odd(j) {rgb("#eff5f6")},
table.header(..("Decision","Targets").map(s=>text(fill:white,weight:"bold",s))),
[The direction has no half in the group],[12,288],
[All halves have odd norm],[6,144],
[Group conjugate with disjoint half norms],[192],
[Isometric conjugate preserving the subgroup],[3,136])]

== Two tests for a conjugator

A group automorphism works exactly when $v$ has a half of even norm. An isometry of $B$ preserving $L$ setwise works exactly when $v$ and $2Z$ have a half norm in common. The half norms can vary within one direction, so checking just one half can miss a valid conjugator.

#image("halves.svg",width:100%)

The target above sends $Z$ to $Z+2 X$, with trace ID #raw("6ce4") and dual ID #raw("001c"). Swapping $X$ and $Z$ gives a group conjugator. For class 5 a subgroup-preserving isometry sends the trace basis to #raw("c6c6 0426 33fd 020a aaaa"). No such isometry exists for class 4.

The replay checks the two tests against 168 changes of binary basis and reflections from the point data. Every positive decision comes with a change of coordinates checked on all 256 points of both kernels.

#text(size:9.4pt)[#file("examples.tsv","Point IDs") · #file("by_action.tsv","Class counts") · #file("conjugacy.rs","Conjugators") · #file("controls.rs","Controls") · #file("Conjugacy.lean","Lean proofs")]

#text(size:9.2pt)[#file("replay.sh","sh replay.sh records E001 8124 4") · #file("check-lean.sh","sh check-lean.sh") · #file("lean-output.txt","Fresh replay")]

#text(size:9pt)[Shared Linux, rustc 1.100.1 and Lean 4.35.0. Source 4f924bfdf48b. Finite kernels only.]
