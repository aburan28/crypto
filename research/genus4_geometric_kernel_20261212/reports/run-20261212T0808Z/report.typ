#let ink = rgb("#17384d")
#let teal = rgb("#00685e")
#let study = "https://github.com/isogeny-labs/crypto/blob/0175250e8fd716a53e94e2dff7a7edf06ae4ce08/research/genus4_geometric_kernel_20261212/"
#let refurl(url,label)=text(fill:teal,link(url,underline(label)))
#let file(path,label)=refurl(study+path,label)
#set document(title:"The geometric kernel of the genus four trace over F11")
#set page(paper:"a4",margin:(x:18mm,y:19mm),
header: context {set text(size:8pt,fill:teal,weight:"bold"); [ISOGENY LABS   /   FINITE FIELD GEOMETRY #h(1fr) 12 DECEMBER 2026]},
footer: context {set text(size:8pt,fill:ink); [#link("https://github.com/isogeny-labs/crypto/pull/7945")[PR 7945]   /   rh1-bb1cde3ab7a93208   /   #raw("[pcc:unverified]") #h(1fr) #counter(page).display("1 / 1",both:true)]})
#set text(font:"DejaVu Sans",size:11.2pt,fill:ink)
#set par(leading:0.68em)
#show heading.where(level:1): set text(size:20pt,fill:ink)
#show heading.where(level:2): set text(size:13.5pt,fill:teal)
= A kernel of 256 with four rational points

#text(size:12pt)[The genus four trace $T$ over F11 and its dual $U$ have the same geometric kernel type. Each contains *32 elements killed by two* and *224 of exact order four*. Each has four rational points, all killed by two.]

#block(fill:rgb("#e7f3f1"),width:100%,inset:9pt,radius:4pt)[
#align(center)[#text(size:13pt)[$(ker T)(overline(bb(F))_11) tilde.eq (ker U)(overline(bb(F))_11) tilde.eq (bb(Z) slash 4)^3 times (bb(Z) slash 2)^2$]]]

== Two maps from ten branch points

Each pair $P_i,Q_i$ is a basis of two-torsion on one elliptic factor. On the Jacobian, $b_i$ is the class of the difference between branch point $i$ and point 0. Even subsets give the same class as their complements. The #file("branch.rs","calculation") pulls back elliptic fibres and evaluates the projections at branch points independently.

#image("maps.svg",width:100%)

The maps are adjoint for the Weil pairings on all 65,536 pairs. Each has rank three on a space of dimension eight, leaving a kernel of size $2^5$.
== From rank to the full kernel

The #file("model.rs","upper involution") fixes the even projections and negates the odd ones. A second sign change separates the two maps within each pair. Cross projections vanish, so the two composites are multiplication by four. Duality gives degree $4^4=256$ for each map. With $a$ factors of order four and $b$ of order two, $2a+b=8$ and $a+b=5$.

#text(size:9.3pt)[#file("PROTOCOL.md","Protocol")  ·  #file("results.txt","Masks, coordinates and counts")  ·  #refurl("https://github.com/isogeny-labs/crypto/blob/47797bec97c42cd1ac715aa52b0dfd27df15d3d6/research/genus4_residue_20261212/witness-11.txt","Original F11 model")  ·  #refurl("https://github.com/isogeny-labs/crypto/blob/codex/genus4-geometric-kernel-20261212/research/genus4_geometric_kernel_20261212/README.md","Mathematical argument")]

#pagebreak()
= Excluding order four in the rational kernels

Both #file("main.rs","Frobenius checks") find four fixed points in the two-torsion kernel. One nonzero fixed point in each direction is a double inside the geometric kernel. For the trace it is $(5394,0)$. For the dual it is the difference of the two rational branch points.

#image("fixed.svg",width:100%)

== A separate test for rational halves

Each rational group has order $16 dot 923$ and four points killed by two. The #file("results.txt","order-eight witnesses") below give the two-primary group $(bb(Z) slash 8) times (bb(Z) slash 2)$ on both sides. The witnesses come from multiplying the elliptic point (11, 5850) and the class of (3, 1) relative to (2, 0) by 923.

#block(fill:rgb("#e7f3f1"),width:100%,inset:9pt,radius:4pt)[
#raw("P = (1370, 6934)                       4P = (5394, 0)")
#linebreak()
#raw("D = [6,4,7,4,1] / [8,0,10,3]           4D = [3,1] / []")]

Any rational point of order four is twice a rational point $x$ of order eight, up to rational two-torsion. If it lay in the kernel of $T$, then $2T(x)=0$. Since $U$ kills all rational two-torsion, $4x=U(T(x))=0$, a contradiction. Interchanging the maps handles the other kernel.

== What was checked

The #file("replay.sh","Rust replay") runs seven negative controls, matches the matrices to Lean and reproduces the counts. The #file("Kernel.lean","Lean module") checks the supplied matrices and conditional group arguments. Curve identities and the connection to the matrices use native arithmetic and the written derivation.

#text(size:9.2pt)[#file("lean-output.txt","Lean 4.35.0 replay")  ·  #file("controls.rs","Controls")  ·  #refurl("https://github.com/isogeny-labs/crypto/blob/446120acb3d5e94f7150c0044a64b81b12e674f5/research/genus4_full_trace_20261212/results.txt","Rational kernels from PR 7941")  ·  #refurl("https://arxiv.org/abs/2309.01959","Bruin and Kulkarni")]

#text(size:9.2pt)[One fixed carrier. Shared Linux, rustc 1.100.1, source 0175250e8fd7. The chart counts fixed two-torsion and geometric doubles. It does not count all points of order four over larger fields.]
