#let ink = rgb("#17374a")
#let teal = rgb("#006858")
#let study = "https://github.com/isogeny-labs/crypto/blob/bf32c5d0b9a314e62eb3d0375f0b60172a290731/research/genus4_kernel_pairings_20261212/"
#let refurl(url,label)=text(fill:teal,link(url,underline(label)))
#let file(path,label)=refurl(study+path,label)
#set document(title:"Equivariant isomorphisms of the F11 genus four kernels")
#set page(paper:"a4",margin:(x:18mm,y:19mm),
header: context {set text(size:8pt,fill:teal,weight:"bold"); [ISOGENY LABS   /   FINITE FIELD GEOMETRY #h(1fr) 12 DECEMBER 2026]},
footer: context {set text(size:8pt,fill:ink); [#link("https://github.com/isogeny-labs/crypto/pull/7956")[PR 7956]   /   rh1-bb1cde3ab7a93208   /   #raw("[pcc:unverified]") #h(1fr) #counter(page).display("1 / 1",both:true)]})
#set text(font:"DejaVu Sans",size:11.2pt,fill:ink)
#set par(leading:0.68em)
#show heading.where(level:1): set text(size:20pt,fill:ink)
#show heading.where(level:2): set text(size:13.5pt,fill:teal)
= The two kernels are isomorphic

#text(size:12pt)[There are *512 isomorphisms* from the trace kernel to the dual kernel that preserve addition and commute with Frobenius. Each gives a perfect pairing into the fourth roots of unity. None gives a symmetric or alternating pairing.]

#image("square.svg",width:100%)

The diagram follows two of the #file("matching.tsv","256 matched points") from the fixed F11 genus four carrier. Start with elliptic tuple 1157. Applying the identification first or taking Frobenius first leads to dual class 0014. The IDs are hexadecimal.

== An identification and its inverse

Both kernels have three cyclic factors of order four and two of order two. In the #refurl("https://github.com/isogeny-labs/crypto/blob/43040f7d74cd934a6c050abdfe2829728da57c9a/research/genus4_kernel_orbits_20261212/README.md","bases from PR 7952"), reduce the first three outputs modulo four and the last two modulo two.

#block(fill:rgb("#e7f3f1"),width:100%,inset:10pt,radius:4pt)[
$ phi(a,b,c,d,e) = (c-b+2e, b, a+2b+2d, b+e, d) $
$ phi^(-1)(p,q,r,s,t) = (r+2q+2t, q, p+q+2(s+q), t, s+q) $]

== What Frobenius preserves

On the trace side Frobenius sends $(a,b,c,d,e)$ to $(a+2d,b+a,c+b,d,e+c)$. Pair a trace point with a dual point using the following exponent of a primitive fourth root of unity.

$ L((a,b,c,d,e),(p,q,r,s,t)) = a p + b q + c r + 2 d s + 2 e t space (mod 4) $

Applying Frobenius on both sides negates this exponent. Since $L$ is perfect, the sign rule determines the dual action uniquely.

The #file("records.rs","point check") reads all 512 original coordinate records. It checks Frobenius, addition in both groups, addition after transport and 65,536 pairing values. The #file("Identification.lean","Lean proof") checks additivity, equivariance and both compositions of the formulas.

#text(size:9.2pt)[#file("PROTOCOL.md","Protocol")  ·  #file("fixtures/trace.tsv","Elliptic tuples")  ·  #file("fixtures/dual.tsv","Jacobian classes")  ·  #refurl("https://github.com/isogeny-labs/crypto/blob/codex/genus4-kernel-pairings-20261212/research/genus4_kernel_pairings_20261212/README.md","Full derivation")]

#pagebreak()
= Why perfect pairings cannot be symmetric

Use $X,Y,Z$ for the first three trace generators. With $N=F-1$ on this group, $N X=Y$ and $N Y=Z$. For an equivariant map $f$, write $f(X)=(p,q,r,s,t)$. The #file("classification.rs","finite scan") and the group argument agree that $f$ is invertible exactly when *$r$ is odd*.

#image("forms.svg",width:100%)

== Why half the maps are invertible

Let $R,S$ be the last two trace generators and $D$ the dual Frobenius minus the identity. Put $v=f(X)$ and $w=f(R)$. The five images must be $v,D v,D^2 v,w,D^3 v$. Each of the 256 choices of $v$ admits exactly four solutions to $2 w=0$ and $D w=2 v$.

For odd $r$, if $f(2 i X+2 j Y+2 k Z+h R+l S)=0$ with binary coefficients, the last two coordinates force $h=l=0$. The first three, read backwards, force $i=j=k=0$. Any nonzero kernel would contain a point of order two.

== Two entries force a nonzero kernel point

Put $B(x,y)=L(x,f(y))$. The first three columns give

#block(fill:rgb("#e7f3f1"),width:100%,inset:9pt,radius:4pt)[
$ B(X,Y) = q-r-2p-2t, quad B(Y,X)=q $
$ f(2Z)=(2r,0,0,0,0) $]

If the entries are equal or opposite, they agree modulo two. Then $r$ is even, so $f(2Z)=0$ even though $2Z$ is nonzero. Expanding the diagonal at $x+y$ shows that alternating forms are skew-symmetric. A skew form can still have diagonal exponent two, which explains the separate tests.

== Reproduce the comparison

Run #file("replay.sh","sh replay.sh") and #file("check-lean.sh","sh check-lean.sh") for the native results and the proof replay. The isomorphism concerns these finite kernels only. The ambient varieties are outside the comparison.

#text(size:9.2pt)[#file("results.txt","Exact counts")  ·  #file("controls.rs","Eight controls")  ·  #file("lean-output.txt","Axiom reports and fresh check")]

#text(size:9.2pt)[One fixed F11 example. Shared Linux, rustc 1.100.1 and Lean 4.35.0. Source bf32c5d0b9a3.]
