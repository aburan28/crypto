#let ink = rgb("#153549")
#let teal = rgb("#006757")
#let study = "https://github.com/isogeny-labs/crypto/blob/90a80484e1877eec6b4459db7abfc153912cc52c/research/genus4_square_criterion_20261212/"
#let refurl(url,label)=text(fill:teal,link(url,underline(label)))
#let file(path,label)=refurl(study+path,label)
#set document(title:"Recognizing compatible squares on the F11 genus four kernels")
#set page(paper:"a4",margin:(x:18mm,y:19mm),
header: context {set text(size:8pt,fill:teal,weight:"bold"); [ISOGENY LABS   /   FINITE FIELD GEOMETRY #h(1fr) 12 DECEMBER 2026]},
footer: context {set text(size:8pt,fill:ink); [#link("https://github.com/isogeny-labs/crypto/pull/8004")[PR 8004]   /   rh1-bb1cde3ab7a93208   /   #raw("[pcc:unverified]") #h(1fr) #counter(page).display("1 / 1",both:true)]})
#set text(font:"DejaVu Sans",size:11.5pt,fill:ink)
#set par(leading:0.65em)
#show heading.where(level:1): set text(size:19pt,fill:ink)
#show heading.where(level:2): set text(size:13.5pt,fill:teal)
= Which quartic operators are squares?

*Two tests recover all 10,240 compatible squares* among the 425,984 targets in #refurl("https://github.com/isogeny-labs/crypto/blob/96abad43011ea1907d46449a1e82b08dc7882333/research/genus4_correction_squares_20261212/README.md","PR 7996"). The counts use the same 2,816 classes and chosen lifts in either fixed genus four kernel over $bold(F)_(11)$.

For the quartic operator $A$, the displacement $A-I$ determines a symmetric binary form $d$ on $V=Q \/ 2Q$ via the chosen pairing. Let $P$ be the involution induced on $V$ by $F^2$. Test the operator itself, including the original $F^4$ factor of the action.

#image("tests.svg",width:100%)

== A necessary and sufficient test

+ *Twisted test.* Check $d(x,P x)=0$ for every vector $x$.
+ *Fixed pairs.* Check $d(a,b)=0$ whenever $P a=a$ and $P b=b$.

A compatible square has $d(x,y)=s(x,y)+s(P x,P y)$ for some symmetric binary form $s$. Both tests follow by cancellation. Conversely, expanding the first test at $x+y$ gives $d(x,P y)=d(y,P x)$. This implies $d(P x,P y)=d(x,y)$.

== Why each test matters

Both counterexamples have displacement rank two. In E001, target #raw("00000208") is invariant and vanishes on fixed pairs, but $d(X,P X)=1$. In E002, target #raw("08008002") passes the twisted test, yet the fixed vectors $Y,R$ satisfy $d(Y,R)=1$. Both use pairing #raw("8124") and class 4.

#text(size:9.5pt)[#file("counts.tsv","Totals") · #file("binary.rs","Binary tests") · #file("examples.tsv","Point examples") · #refurl("https://github.com/isogeny-labs/crypto/blob/codex/genus4-square-criterion-20261212/research/genus4_square_criterion_20261212/README.md","Proof and replay")]

#pagebreak()
= Constructing the preimage

Choose a basis that $P$ permutes in pairs or fixes. Index a symmetric matrix by unordered positions, including the diagonal. Both tests together make every fixed position zero. Each two-position orbit has equal entries in $d$. Copy its value into one position of $s$, leaving the other zero.

#image("matrix.svg",width:100%)

For this example the preimage gives word #raw("00082208") after doubling and changing back to the original coordinates. Adding the identity root #raw("00000020") gives correction #raw("00082228"). The corrected operator sends the point with trace ID #raw("1157") to #raw("7533") and then #raw("195f"). The corresponding dual IDs are #raw("001d"), #raw("00d7") and #raw("00bf").

== Ranks and root orbits

If $P$ swaps $r$ pairs in dimension $n$, the unordered positions have $p=r(n-r)$ two-position orbits. Their common entries give $2^p$ possible squares. Each fixed position gives one free root bit after quotienting by stabilizing shears.

#text(size:10.1pt)[#table(columns:(0.7fr,0.65fr,1.25fr,1fr,1fr,1fr,1.5fr),align:right,stroke:none,fill:(i,j)=>if j==0 {ink} else if calc.odd(j) {rgb("#eff5f6")},
table.header(..("n","r","Classes","Rank 0","Rank 2","Rank 4","Orbits / hit").map(s=>text(fill:white,weight:"bold",s))),
[3],[0],[1,024],[1],[0],[0],[64],
[3],[1],[1,536],[1],[3],[0],[4],
[4],[1],[128],[1],[7],[0],[16],
[4],[2],[128],[1],[7],[8],[4])]

Ranks count squares per class. In total, 2,816 squares have rank zero, 6,400 have rank two and 1,024 have rank four. The construction recovers all *114,688 quadratic root orbits* and reproduces the target records of #refurl("https://github.com/isogeny-labs/crypto/blob/3adfb582027ede1bc29d508231f86ce651b3ee34/research/genus4_quartic_conjugacy_20261212/README.md","PR 8000").

#text(size:9.4pt)[#file("types.tsv","Types") · #file("construct.rs","Root construction") · #file("controls.rs","Controls") · #file("Criterion.lean","Lean proofs") · #file("lean-output.txt","Fresh replay")]

#text(size:9.2pt)[#file("replay.sh","sh replay.sh decisions E001 8124 4 0000020a") · #file("check-lean.sh","sh check-lean.sh")]

#text(size:9pt)[Shared Linux, rustc 1.100.1 and Lean 4.35.0. Source 90a80484e187. Finite kernels only.]
