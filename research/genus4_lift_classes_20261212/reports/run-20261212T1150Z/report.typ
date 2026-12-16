#let ink = rgb("#153549")
#let teal = rgb("#006757")
#let study = "https://github.com/isogeny-labs/crypto/blob/92f8668c1aef977a309ad53c1f944c224e98a4fc/research/genus4_lift_classes_20261212/"
#let refurl(url,label)=text(fill:teal,link(url,underline(label)))
#let file(path,label)=refurl(study+path,label)
#set document(title:"Symmetric lift classes on the F11 genus four kernels")
#set page(paper:"a4",margin:(x:18mm,y:19mm),
header: context {set text(size:8pt,fill:teal,weight:"bold"); [ISOGENY LABS   /   FINITE FIELD GEOMETRY #h(1fr) 12 DECEMBER 2026]},
footer: context {set text(size:8pt,fill:ink); [#link("https://github.com/isogeny-labs/crypto/pull/7988")[PR 7988]   /   rh1-bb1cde3ab7a93208   /   #raw("[pcc:unverified]") #h(1fr) #counter(page).display("1 / 1",both:true)]})
#set text(font:"DejaVu Sans",size:11.5pt,fill:ink)
#set par(leading:0.65em)
#show heading.where(level:1): set text(size:19pt,fill:ink)
#show heading.where(level:2): set text(size:13.5pt,fill:teal)
= When a fixed class has no fixed lift

In the two genus four kernels over $bold(F)_(11)$, *2,816 classes* of symmetric pairings are fixed over degree two. None contains a representative defined over that field. Over degree four, *58,368 fixed classes* still have no representative over the same field.

#image("fixed.svg",width:100%)

== What counts as the same lift?

For a subgroup $L$ of order 16 in the kernel $M$, fix a perfect pairing $C$ on $L times Q$ into $mu_4$, with $Q=M\/L$. A lift is a perfect symmetric pairing on $M$ inducing $C$. We compare lifts under automorphisms of $M$ that fix $L$ pointwise and induce the identity on $Q$.

#text(size:10.8pt)[#table(columns:(1.2fr,1.6fr,1.25fr,1.4fr,1.3fr),align:right,stroke:none,fill:(i,j)=>if j==0 {ink} else if calc.odd(j) {rgb("#eff5f6")},
table.header(..("Type of Q","Automorphisms","Stabilizer","Lifts / class","Classes / C").map(s=>text(fill:white,weight:"bold",s))),
[$C_2^4$],[65,536],[1,024],[64],[16],
[$C_4 ⊕ C_2^2$],[1,024],[64],[16],[8])]

Here $C_n$ is cyclic of order $n$. For each of the 32,928 choices of $(L,C)$ that lift geometrically, one bit per generator of $Q$ distinguishes the classes. Over degree eight there are *268,800 classes* in each kernel.

== Recovering the count of individual lifts

In degree four, 96 elementary and 1,536 mixed pairings have lifts. Counting representatives in each class gives

#block(fill:rgb("#e6f3ef"),width:100%,inset:8pt,radius:4pt)[
#align(center)[*96 × 16 × 64 + 1,536 × 8 × 16 = 294,912*]]

This matches #refurl("https://github.com/isogeny-labs/crypto/blob/2a1f7efd2dab32c77b8008a46d616000e3e97510/research/genus4_pairing_extensions_20261212/README.md","PR 7980"). In degree eight the same count gives 4,816,896 lifts.

#text(size:9.2pt)[#file("orbits.tsv","Orbit sizes")  ·  #file("counts.tsv","Field totals")  ·  #file("actions.tsv","Permutations")  ·  #file("fields.tsv","Least degrees")  ·  #refurl("https://github.com/isogeny-labs/crypto/blob/codex/genus4-lift-classes-20261212/research/genus4_lift_classes_20261212/README.md","Full derivation")]

#pagebreak()
= One pairing, two class fields

Take *E001* with pairing #raw("8124") in the original trace basis. The subgroup generators $2X,2Y,2Z,R$ have IDs #raw("22aa 0808 8888 020a"). The classes of $X,Y,Z,S$ give the #file("bases.tsv","quotient basis").

#image("cycles.svg",width:100%)

== Read the label from the diagonal

A shear adds $h([x])$ to each $x$, where $h$ maps $Q$ to $L$ additively. It changes the lift by a matrix $K+K^t$ on $Q$. Every bilinear matrix $K$ occurs, so this eliminates all off-diagonal differences.

Subtract a reference lift. At a generator of order two, divide the even diagonal difference by two. At a generator of order four, take its parity. The resulting bits, starting with the low bit, give the hexadecimal class label.

== Check the square of Frobenius

For E001 and #raw("8124") the square sends the four label bits to

$ (t_0 + t_2 + 1, t_1 + t_3, t_2, t_3) space "over" space bold(F)_2. $

Label zero moves to one. Label four is fixed, although its representative #raw("088110") moves to #raw("088130"). The shear carrying one to the other has $h([X])=2X$ and zero correction on the other three generators.

The #file("action.rs","native check") uses the point permutations and the action on fourth roots of unity. A separate #file("fixed.rs","binary rank calculation") checks each fixed count.

#text(size:9.5pt)[#file("examples.tsv","Shear witnesses")  ·  #file("controls.rs","Eleven controls")  ·  #file("Lifts.lean","Lean proofs")  ·  #file("lean-output.txt","Fresh replay")]

#text(size:9.4pt)[#file("replay.sh","sh replay.sh E001")  ·  #file("check-lean.sh","sh check-lean.sh")  ·  #file("profiles.tsv","All ten field profiles")]

#text(size:9pt)[Shared Linux, rustc 1.100.1 and Lean 4.35.0. Source 92f8668c1aef. Finite kernels only.]
