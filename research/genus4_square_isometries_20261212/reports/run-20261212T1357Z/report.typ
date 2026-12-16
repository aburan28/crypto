#let ink = rgb("#153549")
#let teal = rgb("#006757")
#let study = "https://github.com/isogeny-labs/crypto/blob/45a70c9308f40246487bcd1e51b2c984c2bb16fb/research/genus4_square_isometries_20261212/"
#let refurl(url,label)=text(fill:teal,link(url,underline(label)))
#let file(path,label)=refurl(study+path,label)
#set document(title:"Moving targets to compatible squares on the F11 genus four kernels")
#set page(paper:"a4",margin:(x:18mm,y:19mm),
header: context {set text(size:8pt,fill:teal,weight:"bold"); [ISOGENY LABS   /   FINITE FIELD GEOMETRY #h(1fr) 12 DECEMBER 2026]},
footer: context {set text(size:8pt,fill:ink); [#link("https://github.com/isogeny-labs/crypto/pull/8008")[PR 8008]   /   rh1-bb1cde3ab7a93208   /   #raw("[pcc:unverified]") #h(1fr) #counter(page).display("1 / 1",both:true)]})
#set text(font:"DejaVu Sans",size:11.2pt,fill:ink)
#set par(leading:0.65em)
#show heading.where(level:1): set text(size:19pt,fill:ink)
#show heading.where(level:2): set text(size:13.5pt,fill:teal)
= Which targets can move to a square?

*6,336 additional quartic targets* become compatible squares after an isometry of the chosen pairing $B$ that stabilizes $L$ setwise. The 10,240 direct squares from #refurl("https://github.com/isogeny-labs/crypto/blob/b9496bd53a50214e0c5e6116caf783dcb6c7b30b/research/genus4_square_criterion_20261212/README.md","PR 8004") remain reachable. Together they account for *16,576 of 425,984 targets* on each fixed genus four kernel over $bold(F)_(11)$.

We conjugate only the target. Frobenius and the induced involution $P$ on $V=Q \/ 2Q$ stay fixed. A new target has a compatible root at its destination.

#image("shapes.svg",width:100%)

== Counting by orbits

Of 117,376 orbits, 109,312 have no direct square. The figure shows the other 8,064 orbits. In 1,632 of them only some members are squares. In the last row, each orbit contributes ten new targets. This accounts for 3,840 of the 6,336 gains.

#text(size:10.4pt)[#table(columns:(1fr,1.1fr,1fr,1fr,1.2fr),align:right,stroke:none,fill:(i,j)=>if j==0 {ink} else if calc.odd(j) {rgb("#eff5f6")},
table.header(..("Rank","Targets","Direct","New","Misses").map(s=>text(fill:white,weight:"bold",s))),
[0],[2,816],[2,816],[0],[0],
[1],[21,760],[0],[0],[21,760],
[2],[107,520],[6,400],[3,264],[97,856],
[3],[179,200],[0],[0],[179,200],
[4],[114,688],[1,024],[3,072],[110,592],
[*Total*],[*425,984*],[*10,240*],[*6,336*],[*409,408*])]

Rank measures the binary displacement of the full operator. The 3,136 isometric conjugates of $F^4$ from #refurl("https://github.com/isogeny-labs/crypto/blob/3adfb582027ede1bc29d508231f86ce651b3ee34/research/genus4_quartic_conjugacy_20261212/README.md","PR 8000") all have rank one and remain misses.

#text(size:9.4pt)[#file("ranks.tsv","Rank counts") · #file("shapes.tsv","Orbit sizes") · #file("orders.tsv","Group orders") · #file("orbits.rs","Enumeration") · #refurl("https://github.com/isogeny-labs/crypto/blob/codex/genus4-square-isometries-20261212/research/genus4_square_isometries_20261212/README.md","Full argument")]

#pagebreak()
= Which quotient changes lift?

Put $Q=M \/ L$ and $W=Q[2] \/ 2Q$. A binary change of basis on $V$ lifts to an isometry stabilizing $L$ exactly when it preserves $W$, the self-pairing modulo four on $W$ and its parity on $V$. Polarization gives the necessary doubling relations. Adding elements of $L$ to the generator images then corrects the pairing.

The tests of PR 8004 require $d(x,P x)=0$ for every $x$ and $d(a,b)=0$ for each pair fixed by $P$. Changes commuting with $P$ preserve both tests. They yield no new squares. In each successful orbit, they act transitively on its direct squares.

== One isometry on the original points

Use E001, cross code #raw("8124"), class 4 and pairing #raw("088110"). The map has columns #box[#raw("01 02 0c 08")] in the basis $X,Y,Z,S$. It sends $Z$ to $Z+S$ and fixes the other three vectors. Since $P X=X+Z$, it does not commute with $P$.

#image("points.svg",width:100%)

The destination has root correction #raw("88008820"). The diagram illustrates $g A = (g A g^(-1))g$ at $Y$. Both paths agree on all 256 points of each kernel. The same isometry moves rank-four target #raw("02082080") to #raw("020a20a0").

== Why rank alone fails

Rank-two target #raw("00082002") remains a miss. Swapping $X$ and $Z$ would take it to the direct square #raw("0000020a"). That swap preserves parity and the polarized form, yet the self-pairings are 0 and 2 modulo four. No isometry lifts the swap.

#text(size:9.4pt)[#file("group.rs","Lift construction") · #file("sample.tsv","Point IDs") · #file("controls.rs","Controls") · #file("Transport.lean","Lean proofs") · #file("lean-output.txt","Fresh replay")]

#text(size:9.4pt)[#file("replay.sh","sh replay.sh moves E001 8124 4 0808a802") · #file("check-lean.sh","sh check-lean.sh")]

#text(size:9pt)[Shared Linux, rustc 1.100.1 and Lean 4.35.0. Source 45a70c9308f4. Finite kernels only.]
