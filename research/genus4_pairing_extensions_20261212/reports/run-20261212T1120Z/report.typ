#let ink = rgb("#153549")
#let teal = rgb("#006757")
#let study = "https://github.com/isogeny-labs/crypto/blob/e0c5c53a4e09d379c37c9209072f7cff8b655412/research/genus4_pairing_extensions_20261212/"
#let refurl(url,label)=text(fill:teal,link(url,underline(label)))
#let file(path,label)=refurl(study+path,label)
#set document(title:"Lifting cross pairings on the F11 genus four kernels")
#set page(paper:"a4",margin:(x:18mm,y:19mm),
header: context {set text(size:8pt,fill:teal,weight:"bold"); [ISOGENY LABS   /   FINITE FIELD GEOMETRY #h(1fr) 12 DECEMBER 2026]},
footer: context {set text(size:8pt,fill:ink); [#link("https://github.com/isogeny-labs/crypto/pull/7980")[PR 7980]   /   rh1-bb1cde3ab7a93208   /   #raw("[pcc:unverified]") #h(1fr) #counter(page).display("1 / 1",both:true)]})
#set text(font:"DejaVu Sans",size:11.5pt,fill:ink)
#set par(leading:0.65em)
#show heading.where(level:1): set text(size:19pt,fill:ink)
#show heading.where(level:2): set text(size:13.5pt,fill:teal)
= Which pairings extend to the kernel?

In the two genus four kernels over $bold(F)_(11)$ from #refurl("https://github.com/isogeny-labs/crypto/blob/6be9c9b8bc0268993ba1e03fb65af7c572e5db37/research/genus4_subgroup_fields_20261212/README.md","PR 7974"), take a subgroup $L$ of order 16 and write $Q=M\/L$. For a perfect pairing $C$ on $L times Q$ into $mu_4$, a *lift* is a perfect symmetric form on $M$ giving $C$ when the first input belongs to $L$. A lift makes $L$ self-dual.

#image("quartic.svg",width:100%)

== Counting by field of definition

Each row counts all choices over that field, including choices already defined over a smaller field. The counts are the same for each kernel.

#text(size:10.6pt)[#table(columns:(1fr,1fr,1.4fr,1.4fr,1.2fr,1.3fr),align:right,stroke:none,fill:(i,j)=>if j==0 {ink} else if calc.odd(j) {rgb("#eff5f6")},
table.header(..("Degree","Stable L","Pairings","Never lift","Lift here","Lifts").map(s=>text(fill:white,weight:"bold",s))),
[1],[7],[96],[48],[0],[0],
[2],[43],[1,088],[592],[0],[0],
[4],[315],[83,520],[75,168],[1,632],[294,912],
[8],[507],[157,248],[124,320],[32,928],[4,816,896])]

“Lift here” counts pairings admitting an extension over that field. “Lifts” counts the extensions themselves. Every geometrically extendible pairing from degrees one or two first lifts in degree four.

== Why the last two columns differ

Any two lifts differ by a symmetric form on $Q$. If $Q=C_2^4$, its ten upper-triangular entries give *1,024 lifts*. For $Q=C_4 ⊕ C_2^2$, one entry has four choices and five have two, giving *128 lifts*. Here $C_n$ is cyclic of order $n$.

In degree four, 96 elementary and 1,536 mixed pairings extend. Multiplying each count by its number of lifts recovers *294,912*, as in PR 7974.

#text(size:9.4pt)[#file("totals.tsv","Field totals")  ·  #file("groups.tsv","All 872 cases")  ·  #file("profiles.tsv","Profiles")  ·  #file("examples.tsv","Witnesses")  ·  #refurl("https://github.com/isogeny-labs/crypto/blob/codex/genus4-pairing-extensions-20261212/research/genus4_pairing_extensions_20261212/README.md","Full derivation")]

#pagebreak()
= One entry decides geometric lifting

For subgroup *M267*, the rows $Z,2Y,S$ have trace IDs #raw("4e4e 0808 aaaa"). The quotient columns $[X],[Y],[R]$ use #raw("1157 0426 020a"). Both matrices below are perfect over the base field. Entries are exponents modulo four.

#image("matrices.svg",width:100%)

== Double the representatives

If $q=[x]$ has order two, put $delta q=2x$ modulo $2L$. For any two classes killed by two, a symmetric lift must satisfy

#block(fill:rgb("#e6f3ef"),width:100%,inset:8pt,radius:4pt)[
$ C(delta q,q')=C(delta q',q). $]

This is sufficient. On each pair of quotient generators, the two relations on the unknown entry of the lift agree precisely when this test passes. Here $2R=0$, so $C(2Y,[R])$ must vanish. Changing the highlighted entry from zero to two prevents lifting over every field.

== What the field adds

On $(Z,[X])$ both entries go from one to three under Frobenius. The multiplier $11$ modulo four matters. Even when the test above passes, no perfect symmetric lift exists in degrees one or two.

In degree four, Frobenius to the fourth power adds $2a Z$ to a point $x$ with first coordinate $a$. A geometrically extendible quartic pairing lifts there exactly when $C(2Z,[x])=2a$ for every $x$. For *E001*, pairing #raw("8241") has $C(2Z,[Y])=2$, so its 1,024 lifts first appear in degree eight.

#text(size:9.4pt)[#file("cross.rs","Pairing test")  ·  #file("ambient.rs","Ambient search")  ·  #file("rank.rs","Rank count")  ·  #file("controls.rs","Controls")  ·  #file("Extension.lean","Lean proofs")]

#text(size:9.4pt)[#file("replay.sh","sh replay.sh M267")  ·  #file("check-lean.sh","sh check-lean.sh")  ·  #file("lean-output.txt","Fresh replay")  ·  #file("bases.tsv","Matched point IDs")]

#text(size:9.1pt)[Shared Linux, rustc 1.100.1 and Lean 4.35.0. Source e0c5c53a4e09. Finite kernels only.]
