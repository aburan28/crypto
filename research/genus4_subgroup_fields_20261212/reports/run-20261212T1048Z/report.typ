#let ink = rgb("#153549")
#let teal = rgb("#006757")
#let study = "https://github.com/isogeny-labs/crypto/blob/2336f539c6f6b383b882fa45b62185003e39ff84/research/genus4_subgroup_fields_20261212/"
#let refurl(url,label)=text(fill:teal,link(url,underline(label)))
#let file(path,label)=refurl(study+path,label)
#set document(title:"Fields of self-dual subgroups on the F11 genus four kernels")
#set page(paper:"a4",margin:(x:18mm,y:19mm),
header: context {set text(size:8pt,fill:teal,weight:"bold"); [ISOGENY LABS   /   FINITE FIELD GEOMETRY #h(1fr) 12 DECEMBER 2026]},
footer: context {set text(size:8pt,fill:ink); [#link("https://github.com/isogeny-labs/crypto/pull/7974")[PR 7974]   /   rh1-bb1cde3ab7a93208   /   #raw("[pcc:unverified]") #h(1fr) #counter(page).display("1 / 1",both:true)]})
#set text(font:"DejaVu Sans",size:11.6pt,fill:ink)
#set par(leading:0.65em)
#show heading.where(level:1): set text(size:19pt,fill:ink)
#show heading.where(level:2): set text(size:13.5pt,fill:teal)
= When does a subgroup descend?

#text(size:12pt)[Of 1,459 order-16 subgroups in each of the two genus four kernels over $bold(F)_(11)$, *507 are self-dual for some perfect symmetric pairing into $mu_4$*. Seven are defined over the base field. Only 27 admit a compatible pairing for which both objects descend to degree four.]

#image("degrees.svg",width:100%)

Over degree $d$, a subgroup descends if $F^d$ preserves it as a set, where $F$ is Frobenius. Splitting requires $F^d$ to fix every point. For a pair to descend, $F^d$ must also preserve the form, allowing for its action on the fourth roots of unity. By #refurl("https://github.com/isogeny-labs/crypto/blob/435e74764e52d61adf7067c35e3c7a3846da0b10/research/genus4_pairing_descent_20261212/README.md","PR 7960"), a perfect symmetric form needs at least degree four.

== Which subgroups qualify?

The kernel is $M=C_4^3 ⊕ C_2^2$, with $C_n$ cyclic of order $n$. For a perfect pairing, a subgroup of order 16 equals its perpendicular exactly when its restriction is trivial. The #file("groups.rs","subgroup enumeration") gives three elementary subgroups containing $2M$ and 504 of type $C_4 ⊕ C_2^2$ meeting $2M$ in a plane. Two independent directions of order four would give a totally isotropic plane in a nondegenerate binary three-space, which is impossible.

== The extra quartic cases

There are 688,128 incidences with a quartic form. But 192 subgroups each admit 2,048 such forms while the subgroup itself requires degree eight.

#block(fill:rgb("#e6f3ef"),width:100%,inset:8pt,radius:4pt)[
#align(center)[Quartic pairs  #h(1em) *688,128 − 192 × 2,048 = 294,912*]]

All 507 subgroups descend by degree eight, giving *4,816,896 pairs*. Each elementary subgroup admits 229,376 forms and each of the other 504 admits 8,192. Both totals agree with #refurl("https://github.com/isogeny-labs/crypto/blob/52fca1e333b3dec7ce59c7e8c654063b4316401c/research/genus4_self_dual_subgroups_20261212/README.md","PR 7969").

#text(size:9.4pt)[#file("fields.tsv","Eight cases")  ·  #file("subgroups.tsv","Every subgroup")  ·  #file("forms.rs","Matrix search")  ·  #file("results.txt","Totals")  ·  #refurl("https://github.com/isogeny-labs/crypto/blob/codex/genus4-subgroup-fields-20261212/research/genus4_subgroup_fields_20261212/README.md","Full derivation")]

#pagebreak()
= One pairing, two different fields

Use the basis $X,Y,Z,R,S$ of #refurl("https://github.com/isogeny-labs/crypto/blob/43040f7d74cd934a6c050abdfe2829728da57c9a/research/genus4_kernel_orbits_20261212/README.md","PR 7952"). For trace coordinates $(a,b,c,d,e)$ and $(p,q,r,s,t)$, the quartic form with code #raw("080110") has exponent

$ a r+b q+c p+2(d t+e s) space (mod 4). $

All products of generators within each column below vanish in the exponent. Each subgroup contains 16 points, so both are self-dual. The #file("fixtures/matching.tsv","original IDs") match in order under the equivariant isomorphism of #refurl("https://github.com/isogeny-labs/crypto/blob/6ed2b99989da7eeb808c92d5b55d06e516fc900a/research/genus4_kernel_pairings_20261212/README.md","PR 7956").

#image("examples.svg",width:100%)

== What Frobenius moves

For *M267*, Frobenius sends $Z$ to $Z+S$ and $2Y$ to $2Y+2Z$. It fixes $S$. Thus it preserves the set and its square fixes every point. This is the only eligible subgroup that splits over the quadratic field.

For *M001*, $F^4 X=X+2Z$ lies outside the subgroup. Its trace ID changes from #raw("1157") to #raw("99df"). The form descends to degree four, but the pair first descends to degree eight. The #file("examples.tsv","point table") records both permutations.

The reverse occurs for *M007*. Its generators $X,2Z,R$ span a quartic subgroup. The fourth power sends $X$ to $X+2Z$ inside the subgroup. All 8,192 compatible forms first descend in degree eight.

== Reproduce the counts

The #file("fields.rs","permutation test") and #file("descent.rs","coordinate formulas") agree on all 507 rows. Rust checks every perfect symmetric form. Lean covers the binary counts, the two displayed examples and the incidence arithmetic.

#text(size:9.3pt)[#file("replay.sh","sh replay.sh")  ·  #file("check-lean.sh","sh check-lean.sh")  ·  #file("controls.rs","Eleven controls")  ·  #file("Incidence.lean","Proofs")  ·  #file("lean-output.txt","Fresh check")]

#text(size:9.2pt)[Shared Linux, rustc 1.100.1 and Lean 4.35.0. Source 2336f539c6f6. Finite kernels only.]
