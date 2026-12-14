#let ink = rgb("#153549")
#let teal = rgb("#006757")
#let study = "https://github.com/isogeny-labs/crypto/blob/6c95af5ef633b1453af90540e49d761bca97b50c/research/genus4_self_dual_subgroups_20261212/"
#let refurl(url,label)=text(fill:teal,link(url,underline(label)))
#let file(path,label)=refurl(study+path,label)
#set document(title:"Self-dual subgroups on the F11 genus four kernels")
#set page(paper:"a4",margin:(x:18mm,y:19mm),
header: context {set text(size:8pt,fill:teal,weight:"bold"); [ISOGENY LABS   /   FINITE FIELD GEOMETRY #h(1fr) 12 DECEMBER 2026]},
footer: context {set text(size:8pt,fill:ink); [#link("https://github.com/isogeny-labs/crypto/pull/7969")[PR 7969]   /   rh1-bb1cde3ab7a93208   /   #raw("[pcc:unverified]") #h(1fr) #counter(page).display("1 / 1",both:true)]})
#set text(font:"DejaVu Sans",size:11.2pt,fill:ink)
#set par(leading:0.65em)
#show heading.where(level:1): set text(size:19pt,fill:ink)
#show heading.where(level:2): set text(size:13.5pt,fill:teal)
= Ten subgroup orbits become eight

#text(size:12pt)[Across the seven quartic pairing representatives there are *45 stable self-dual subgroups in ten orbits*. The five degree-eight representatives have *67 in eight orbits*. For any one pairing over its indicated field, the subgroup’s abstract group type determines its orbit.]

#image("counts.svg",width:100%)

We use the perfect symmetric pairings of #refurl("https://github.com/isogeny-labs/crypto/blob/4e4bc67f8996b2a1ffbaf549670ed242c3752aae/research/genus4_pairing_isometry_20261212/README.md","PR 7965") on the finite kernels of one genus four carrier over $bold(F)_(11)$. Self-dual means $L=L^perp$. Each such subgroup has order 16. It has type $C_2^4$ or $C_4 ⊕ C_2^2$, where $C_n$ is cyclic of order $n$.

== What changes over the larger field

The elementary subgroups for A01 and A10 become isometric in A1. Those for A11 and A20 become isometric in A2. These two identifications account for the drop from ten orbits to eight.

The three orbits containing points of order four stay distinct. Under field extension, the orbit in N grows from 2 to 6 subgroups. Those in A10 and A11 each grow from 12 to 24 in A1 and A2, respectively.

== Counting the orbits

For example, A10 has 24,576 quartic self-isometries. The stabilizer of an elementary subgroup has order 8,192, giving an orbit of size 3. The stabilizer of a mixed subgroup has order 2,048, giving an orbit of size 12. The #file("classes.tsv","orbit table") lists generators and stabilizer orders for every case.

Weighting each representative by its number of forms gives 294,912 pairs of a form and subgroup over degree four and 4,816,896 over degree eight.

#text(size:9.3pt)[#file("subgroups.tsv","Every subgroup")  ·  #file("transfers.tsv","Field extensions")  ·  #file("results.txt","Exact counts")  ·  #refurl("https://github.com/isogeny-labs/crypto/blob/codex/genus4-self-dual-subgroups-20261212/research/genus4_self_dual_subgroups_20261212/README.md","Full derivation")]

#pagebreak()
= A self-dual subgroup in coordinates

In the trace basis $X,Y,Z,R,S$, reduce the first three coordinates modulo four and the last two modulo two. The quartic pairing N interchanges the first and third coordinates in the identification with the dual. Its exponent at two points is

$ B((a,b,c,d,e),(p,q,r,s,t))=a r+b q+c p+2d s+2e t space (mod 4). $

The following three generators give an example of type $C_4 ⊕ C_2^2$. The hexadecimal IDs are from the original coordinate tables of #refurl("https://github.com/isogeny-labs/crypto/blob/43040f7d74cd934a6c050abdfe2829728da57c9a/research/genus4_kernel_orbits_20261212/README.md","PR 7952").

#image("generators.svg",width:100%)

#block(fill:rgb("#e6f3ef"),width:100%,inset:9pt,radius:4pt)[
$ L=⟨ Z,2Y,R+S ⟩ = brace.l (0,2j,c,d,d) ∣ j,d in bold(F)_2, c in ZZ\/4 brace.r $]

Pairing against the three generators gives $a=0$, $2b=0$ and $2(d+e)=0$ modulo four. They describe $L$ itself. The #file("example.tsv","16 matched rows") include all elliptic coordinates and reduced divisor pairs. The #file("examples.rs","point check") recovers both annihilators using 4,096 pairing values on each side.

== A test for quartic stability

For all seven quartic forms the fourth power of Frobenius sends $x$ to $x+2a Z$. If $x$ and $F^4 x$ both lie in a self-dual subgroup, then

$ 0=B(x,F^4 x)-B(x,x)=2a space (mod 4). $

Thus the first coordinate is even for every member. Conversely, every such point is fixed. The eighth power fixes the full kernel.

== Reproduce the classification

The #file("subgroups.rs","native search") grows isotropic subgroups by index-two extensions and enumerates all self-isometries by their generator images. Its orders match all twelve stabilizer orders in PR 7965.

#text(size:9.3pt)[#file("replay.sh","sh replay.sh")  ·  #file("check-lean.sh","sh check-lean.sh")  ·  #file("controls.rs","Ten controls")  ·  #file("SelfDual.lean","Proofs")  ·  #file("lean-output.txt","Fresh check")]

#text(size:9.2pt)[Shared Linux, rustc 1.100.1 and Lean 4.35.0. Source 6c95af5ef633. Finite kernels only.]
