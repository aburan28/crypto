#let ink = rgb("#153549")
#let teal = rgb("#006757")
#let study = "https://github.com/isogeny-labs/crypto/blob/6a275701bd713ac38b5a35a696b51dae43ee5f99/research/genus4_descent_obstructions_20261212/"
#let refurl(url,label)=text(fill:teal,link(url,underline(label)))
#let file(path,label)=refurl(study+path,label)
#set document(title:"Descent obstructions on the F11 genus four kernels")
#set page(paper:"a4",margin:(x:18mm,y:19mm),
header: context {set text(size:8pt,fill:teal,weight:"bold"); [ISOGENY LABS   /   FINITE FIELD GEOMETRY #h(1fr) 12 DECEMBER 2026]},
footer: context {set text(size:8pt,fill:ink); [#link("https://github.com/isogeny-labs/crypto/pull/7992")[PR 7992]   /   rh1-bb1cde3ab7a93208   /   #raw("[pcc:unverified]") #h(1fr) #counter(page).display("1 / 1",both:true)]})
#set text(font:"DejaVu Sans",size:11.5pt,fill:ink)
#set par(leading:0.65em)
#show heading.where(level:1): set text(size:19pt,fill:ink)
#show heading.where(level:2): set text(size:13.5pt,fill:teal)
= Why a fixed class can lack a fixed lift

On the two genus four kernels over $bold(F)_(11)$, a class can be fixed by Frobenius while every pairing in it moves. The obstruction is nonzero for *all 2,816 quadratic classes* and *58,368 quartic classes* in #refurl("https://github.com/isogeny-labs/crypto/blob/7fc24fb342f9acecfed53cb72812ca9df73dbff4/research/genus4_lift_classes_20261212/README.md","PR 7988"). The other 13,824 quartic classes give zero.

#image("classes.svg",width:100%)

== Changing the representative

Fix the subgroup $L$ and its pairing $C$ with the quotient $Q=M\/L$. A shear sends $x$ to $x+h([x])$ for a homomorphism $h$ from $Q$ to $L$. It adds a symmetric difference $K+K^t$ to the chosen lift $B$, where $K(u,v)=C(h(u),v)$. These differences form a group $R$.

In degree $d$, put $G=F^d$. The change in the pairing is
$ D(x,y)=11^d B(G^(-1)x,G^(-1)y) - B(x,y) space (mod 4). $

A fixed class has $D in R$. Changing the lift changes $D$ by a coboundary $r-alpha r$, up to sign, where $alpha$ is the induced action on $R$. The class has a fixed lift exactly when $D$ belongs to the coboundary subgroup.

== Changing Frobenius

Every fixed class allows a shear after $G$ that preserves a chosen pairing and satisfies the degree-eight power relation. A nonzero obstruction means that *no such correction is conjugate to the original action by a shear*.

#text(size:9.4pt)[#file("obstructions.tsv","Obstruction values")  ·  #file("systems.tsv","Group sizes")  ·  #file("moves.tsv","Changes of lift")  ·  #refurl("https://github.com/isogeny-labs/crypto/blob/codex/genus4-descent-obstructions-20261212/research/genus4_descent_obstructions_20261212/README.md","Full derivation")]

#pagebreak()
= Two lifts, one obstruction

For subgroup E001 use the trace generators $2X,2Y,2Z,R$ and quotient representatives $X,Y,Z,S$. The example below uses a pairing defined in degree two and the hexadecimal labels of #refurl("https://github.com/isogeny-labs/crypto/blob/7fc24fb342f9acecfed53cb72812ca9df73dbff4/research/genus4_lift_classes_20261212/README.md","PR 7988").

#image("representatives.svg",width:100%)

Changing the lift by the shear with $h([X])=R$ changes the defect by #raw("00000208"). In degree two this is a coboundary. The first lift is preserved by applying the square of Frobenius followed by the shear with $h([X])=2X$. Both shears take zero values on the other quotient generators. The trace and dual IDs of $2X$ are #raw("22aa") and #raw("0028").

== Counting corrected operators

Identify two corrections if conjugate by a shear preserving the chosen pairing. Test separately whether any shear conjugates the corrected operator to the original Frobenius.

#text(size:10.7pt)[#table(columns:(1fr,1.4fr,1.3fr,1.6fr),align:right,stroke:none,fill:(i,j)=>if j==0 {ink} else if calc.odd(j) {rgb("#eff5f6")},
table.header(..("Degree","Corrections","Orbits","Original orbits").map(s=>text(fill:white,weight:"bold",s))),
[2],[425,984],[114,688],[0],
[4],[14,942,208],[14,942,208],[13,824])]

The 13,824 quartic controls each have exactly one original orbit, the zero correction. Even these controls admit 2,345,472 other corrections in total. The counts use one chosen representative per fixed class in one kernel.

#text(size:9.4pt)[#file("examples.tsv","Point IDs")  ·  #file("counts.tsv","Totals")  ·  #file("direct.tsv","Direct checks")  ·  #file("controls.rs","Eleven controls")  ·  #file("Obstruction.lean","Lean proofs")]

#text(size:9.2pt)[#file("replay.sh","sh replay.sh classes E001 8124 4 2")  ·  #file("check-lean.sh","sh check-lean.sh")  ·  #file("lean-output.txt","Fresh replay")]

#text(size:9pt)[Shared Linux, rustc 1.100.1 and Lean 4.35.0. Source 6a275701bd71. Finite kernels only.]
