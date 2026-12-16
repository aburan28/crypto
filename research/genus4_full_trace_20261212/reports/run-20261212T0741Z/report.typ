#let ink = rgb("#15364a")
#let teal = rgb("#00685e")
#let study = "https://github.com/isogeny-labs/crypto/blob/0b9db9d239620863dc792631308b466284a0637e/research/genus4_full_trace_20261212/"
#let refurl(url,label)=text(fill:teal,link(url,underline(label)))
#let file(path,label)=refurl(study+path,label)
#set document(title:"The full genus four trace over F11")
#set page(paper:"a4",margin:(x:18mm,y:19mm),
header: context {set text(size:8pt,fill:teal,weight:"bold"); [ISOGENY LABS   /   FINITE FIELD GEOMETRY #h(1fr) 12 DECEMBER 2026]},
footer: context {set text(size:8pt,fill:ink); [#link("https://github.com/isogeny-labs/crypto/pull/7941")[PR 7941]   /   rh1-bb1cde3ab7a93208   /   #raw("[pcc:unverified]") #h(1fr) #counter(page).display("1 / 1",both:true)]})
#set text(font:"DejaVu Sans",size:11.2pt,fill:ink)
#set par(leading:0.7em)
#show heading.where(level:1): set text(size:21pt,fill:ink)
#show heading.where(level:2): set text(size:13.5pt,fill:teal)
= The full genus four trace over F11

#text(size:12pt)[The trace reaches *3,692 of 14,768* rational Jacobian classes. Each one has exactly four preimages. The only points sent to zero are the elliptic origin and the three points of order two.]

#image("trace.svg",width:100%)

Take the degree-four map $f:C -> E_0$ over $K=bb(F)_(11^4)$ and let $sigma$ raise coefficients to the eleventh power. The trace adds the four conjugates of the pullback of $[P-O]$. Its dual sends a rational divisor class to its direct image under $f$.

== Two independent enumerations

The #file("elliptic.rs","elliptic scan") tests every abscissa and includes infinity. The #file("dual.rs","reverse calculation") starts from the curve points (0, 4) and (3, 1) relative to $W=(2,0)$. Their classes generate 3,692 and then 14,768 elements. Counting the curve over extensions of degrees one through four gives 12, 122, 1,332 and 15,146 points. The resulting zeta function gives the same Jacobian order.

The #file("audit.rs","group checks") verify both composites on all inputs and check addition on 59,072 forward and 29,536 reverse generator edges. Comparing sets identifies each image with the doubles in the receiving group.

== One point from the earlier study

#block(fill:rgb("#eef5f4"),width:100%,inset:10pt,radius:4pt)[
#raw("P = (12413, 9848)           U(T(P)) = (2099, 2901)")
#linebreak()
#raw("T(P)    u = [10, 8, 5, 9, 1]    v = [7, 1, 2, 2]")]

Both input and class have order 71. The lists give Mumford coefficients from the constant term up after moving $W$ to infinity. The #file("pullback.rs","comparison") also matches the initial fibre, all 16 positive terms and the compact divisor.

#text(size:9.4pt)[#refurl("https://github.com/isogeny-labs/crypto/blob/47797bec97c42cd1ac715aa52b0dfd27df15d3d6/research/genus4_residue_20261212/witness-11.txt","Original F11 witness")  ·  #file("model.rs","Fixed curve and maps")  ·  #file("results.txt","Full counts and kernel elements")]

#pagebreak()
= How the 140 exceptions were checked

The #file("pullback.rs","residue calculation") and the sum of four corrected pullbacks agree for all 14,628 disjoint inputs. For every other input $P$, two distinct choices of $S$ give the same value of $T(P+S)-T(S)$. Only disjoint fibres enter those differences. Direct divisor arithmetic checks every result.

#image("counts.svg",width:100%)

== Where multiplicity matters

For 134 inputs the conjugate supports overlap. Cantor addition handles shared and opposite points. Two more inputs have a repeated root at nonzero ordinate. Retaining the full polynomial in the residue algebra gives the correct multiplicity. Removing it changes the trace in a control.

Two fibres lose a point at infinity in the original affine chart. Its class matters before the conjugates are added. At (5394, 0) the ordinate multiplier vanishes. Removing whole hyperelliptic pairs leaves the branch contribution. The elliptic origin itself gives zero.

== What the counts cover

Only 11,056 of the 14,628 disjoint inputs also pass the earlier finite compact chart. The other representatives have lower degree (1,352), repeated support (952) or a pole in a projection (1,268). Every class is usable in the chart based at $W$.

#text(size:9.6pt)[Run #file("replay.sh","sh replay.sh") to check the #file("controls.rs","seven controls"), printed counts and #file("tables.sha256","digest") of 29,536 rows. Shared Linux, rustc 1.100.1, source 0b9db9d23962. This calculation concerns rational points of one fixed curve. The geometric isogeny degree 256 comes from the #refurl("https://github.com/isogeny-labs/crypto/blob/47797bec97c42cd1ac715aa52b0dfd27df15d3d6/research/genus4_residue_20261212/README.md","cover construction").]

#text(size:9.4pt)[#file("PROTOCOL.md","Protocol")  ·  #file("jacobian.rs","Divisor arithmetic")  ·  #refurl("https://doi.org/10.1090/S0025-5718-1987-0866101-0","Cantor")  ·  #refurl("https://arxiv.org/abs/2309.01959","Bruin and Kulkarni, Remark 3.3")]
