#let blue = rgb("#15384e")
#let green = rgb("#00695e")
#let study = "https://github.com/isogeny-labs/crypto/tree/013b4ac71abfd910f579cac31700e1a136fa0298/research/cubic_smith_family_20261212/"
#let file(path, label) = text(fill: green, link(study + path, underline(label)))
#let refurl(url,label) = text(fill: green, link(url, underline(label)))
#set document(title: "Cubic Smith carriers over F31")
#set page(paper:"a4", margin:(x:18mm,y:19mm),
header: context {set text(size:8pt,fill:green,weight:"bold"); [ISOGENY LABS   /   FINITE FIELD GEOMETRY #h(1fr) 12 DECEMBER 2026]},
footer: context {set text(size:8pt,fill:blue); [#link("https://github.com/isogeny-labs/crypto/pull/7927")[PR 7927]   /   rh1-bb1cde3ab7a93208   /   #raw("[pcc:unverified]") #h(1fr) #counter(page).display("1 / 1",both:true)]})
#set text(font:"DejaVu Sans",size:11pt,fill:blue)
#set par(leading:0.65em)
#show heading.where(level:1): set text(size:22pt,fill:blue)
#show heading.where(level:2): set text(size:13pt,fill:green)
= Cubic Smith carriers over F31

#text(size:12pt)[Of 93 labelled pairings, *39* give smooth plane quartics. A second test using theta constants certifies *30* of them. The first eligible example carries an explicit class of order *1,229*.]

#v(3pt)
#image("census.svg",width:100%)
#text(size:8.5pt)[Source   #file("family.tsv","family.tsv")  ·  Counts are exact for this population. Orange marks possible cancellations in the enlarged radical set. All nine pass the canonical conic test.]

== Which cases are counted?

For each $b in bb(F)_(31)$, put $P=s^4+24s$, $D=4(s^3-3)$ and $F=D(P-b D)$. The genus 3 curve $H_b$ has equation $w^2=F$. Let $K=bb(F)_(31)[u]/(u^3-3)$, $a_i=u^(31^i)$ and $c$ be the sole rational root of $P-b D$. Pair infinity with $c$ and $a_i$ with $beta_(i+k)$, where $beta_i=a_i+3a_i^2/(c-a_i)$. Indices wrap modulo three. These are all three Frobenius-stable pairings.

The #file("smith.rs","pencil enumeration") sends the fixed pair to infinity and tries all remaining poles. Of 144 maps, 120 are regular, 78 have square norm and 75 pass both tests. Each of the three exceptional square maps has a regular partner. The nonsquare twist $3F$ flips the square test on every map.

== The denominator matters

Of 31 parameters, 30 have an elliptic source with $j$ outside the base field. Of those, six have a prime divisor above $31^2$. Their 18 pairings yield nine descended quartics and six conservative theta successes, one per eligible parameter. Multiplication by cube roots of unity relates some labels by isomorphism. These finite counts give no estimate for other fields or genus 4.

== Reproduce the calculation

#file("PROTOCOL.md","Protocol")  ·  #file("replay.sh","sh replay.sh")  ·  #file("main.rs","Rust entry point")  ·  #file("witness.txt","Divisor and counts")
#linebreak()
#text(size:9.6pt)[One complete deterministic census on shared Linux with rustc 1.100.1. No sampling, timing or isolation claim. Three tests passed and replay matched the two files byte for byte. Independent review remains open. Source commit 013b4ac71abf.]

#pagebreak()
= Following one divisor

For $b=1$, $c=7$, $k=2$, the first regular square map in pole order is $g=(s^3+20s+6)/(s^2+18s+11)$. Its norm has leading coefficient $19=9^2 mod 31$. The elliptic source is $E_0: Y^2=(X-1)(X-a_1)(X-a_2)$.

#image("maps.svg",width:100%)

== From the pairing to the equation

For $L_i=(s-a_i)^2-3a_i^2$, the identity $P-a_i D=L_i^2$ gives the degree-four projection $(X,Y)=(P/D, w L_1 L_2 / D^2)$. The three conjugate pullbacks have zero cross terms by independent sign changes. This gives the factor four in the dual identity. The Smith quotient contributes a factor two.

Write $g=N/B$ and $G=N-t B$. On a complete fibre with roots $s_i$ of $G$, choose $w_i^2=F(s_i)$ with the prescribed product. The canonical coordinates are the three sums $sum_i s_i^j B(s_i)/(G'(s_i) w_i)$ for $j=0,1,2$. Ten fibres give 40 zeros, exceeding the degree 16 of a quartic in canonical forms. The conic and quartic matrices have ranks 6 and 14. The gradient multiples span all 36 forms of degree seven.

#block(fill:rgb("#eef5f4"),width:100%,inset:8pt,radius:4pt)[
*Quartic coefficients*  ·  Descending first exponent, then second.
#linebreak()
#raw("4  2  12  22  5  26  4  11  29  29  6  10  15  21  1")
]

== Checks and limits

The #file("counts.rs","point counter") gives 32, 962 and 28,904 points in degrees one through three. Hence $L(T)=1-296 T^3+29791 T^6$. The #file("transport.rs","divisor check") uses $R=(20+9u+6u^2,5+10u+6u^2)$ and checks all 48 signed terms after tracing. The retraction gives the order without general quartic group arithmetic.

#text(size:9.6pt)[
#refurl("https://arxiv.org/abs/0806.2995","Smith, §§4–7") supplies the kernel and norm test. #refurl("https://doi.org/10.1007/s40993-025-00657-3","Ohashi et al., Algorithm 3.4") supplies the theta sums. #file("theta.rs","The code") allows independent radicals, so cancellation is inconclusive. #refurl("https://github.com/isogeny-labs/crypto/pull/7914","PR 7914") checked a final F19 equation. This replay derives the equation from its kernel. #refurl("https://github.com/isogeny-labs/crypto/blob/codex/smith-cubic-family-20261212/research/cubic_smith_family_20261212/README.md","Full derivation and prior studies").]
