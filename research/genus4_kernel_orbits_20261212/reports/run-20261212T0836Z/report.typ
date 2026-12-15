#let ink = rgb("#17384d")
#let teal = rgb("#00685e")
#let study = "https://github.com/isogeny-labs/crypto/blob/cf95e9a377b2acdef8eaa7bcb66e7773f2ed2a86/research/genus4_kernel_orbits_20261212/"
#let refurl(url,label)=text(fill:teal,link(url,underline(label)))
#let file(path,label)=refurl(study+path,label)
#set document(title:"Frobenius orbits in the F11 genus four kernels")
#set page(paper:"a4",margin:(x:18mm,y:19mm),
header: context {set text(size:8pt,fill:teal,weight:"bold"); [ISOGENY LABS   /   FINITE FIELD GEOMETRY #h(1fr) 12 DECEMBER 2026]},
footer: context {set text(size:8pt,fill:ink); [#link("https://github.com/isogeny-labs/crypto/pull/7952")[PR 7952]   /   rh1-bb1cde3ab7a93208   /   #raw("[pcc:unverified]") #h(1fr) #counter(page).display("1 / 1",both:true)]})
#set text(font:"DejaVu Sans",size:11.2pt,fill:ink)
#set par(leading:0.68em)
#show heading.where(level:1): set text(size:20pt,fill:ink)
#show heading.where(level:2): set text(size:13.5pt,fill:teal)
= Both kernels need a degree-eight field

#text(size:12pt)[The genus four trace over F11 and its dual each have *256 geometric kernel points in 54 Frobenius orbits*. Half of each kernel first appears over $bb(F)_(11^8)$. Every one of those 128 points has order four.]

#image("degree.svg",width:100%)

== How many points are defined over each field?

The chart counts each point once, by its smallest field. The table includes every point already defined over a smaller subfield. Both counts apply separately to the #file("trace.tsv","trace tuples") and the #file("dual.tsv","dual classes").

#set table(stroke:none,inset:(x:9pt,y:6pt),fill:(x,y)=>if y==0{ink}else if y==3{rgb("#dcefe9")}else{rgb("#f2f6f8")})
#show table.cell.where(y:0): set text(fill:white,weight:"bold")
#table(columns:(1fr,1fr,1fr,1fr,1fr),align:center,
  [Degree],[Order 1],[Order 2],[Order 4],[Total],
  [1],[1],[3],[0],[4],
  [2],[1],[7],[8],[16],
  [4],[1],[31],[96],[*128*],
  [8],[1],[31],[224],[*256*])

== Why the fourth power matters

On each kernel the fourth power of Frobenius fixes 128 points. It translates the other 128 by the unique nonzero rational double inside that geometric kernel. The trace tuple is 8888, with first elliptic coordinate (5394, 0). On the dual side it is class 0011, the difference of the rational branch points.

#text(size:9.2pt)[#file("results.txt","Exact counts")  ·  #file("binary.rs","Branch comparison")  ·  #refurl("https://github.com/isogeny-labs/crypto/blob/441926f4eee0a7f4c52243be99cb59902e6d646d/research/genus4_geometric_kernel_20261212/README.md","Geometric kernels")  ·  #refurl("https://github.com/isogeny-labs/crypto/blob/446120acb3d5e94f7150c0044a64b81b12e674f5/research/genus4_full_trace_20261212/results.txt","Rational lists")]

#pagebreak()
= Following a point around its orbit

Read the green IDs in the #file("trace.tsv","trace table") and the orange IDs in the #file("dual.tsv","dual table"). Each arrow advances both examples one step. The outlined boxes are four steps apart. Each example needs eight steps to return to its starting point.

#image("cycle.svg",width:100%)

== Two independent descriptions of the dual

The #file("torsion.rs","elliptic construction") halves two branch points on each conjugate factor. The #file("scan.rs","trace scan") covers all 65,536 points of four-torsion. Its zero fibre gives the trace kernel. Its full image gives the dual kernel because the composite is multiplication by four. Frobenius acts directly on the coefficients of each reduced divisor.

The #file("action.rs","character calculation") pairs each trace kernel point with a lift of a dual class. Frobenius raises fourth roots of unity to power 11, so the pairing exponent changes sign modulo four. This identity holds for all 65,536 pairs. Removing the sign causes 28,672 mismatches.

== Reproduction and limits

Run #file("replay.sh","sh replay.sh") to compare both coordinate tables and all counts. The #file("Orbits.lean","Lean calculation") checks the powers and fixed counts of the two explicit formulas. Their geometric interpretation uses the native calculation and the #refurl("https://github.com/isogeny-labs/crypto/blob/codex/genus4-kernel-orbits-20261212/research/genus4_kernel_orbits_20261212/README.md","written derivation").

#text(size:9.3pt)[#file("PROTOCOL.md","Protocol")  ·  #file("controls.rs","Eight controls")  ·  #file("lean-output.txt","Fresh Lean replay")  ·  #refurl("https://github.com/isogeny-labs/crypto/blob/47797bec97c42cd1ac715aa52b0dfd27df15d3d6/research/genus4_residue_20261212/witness-11.txt","Starting curve")]

#text(size:9.3pt)[One fixed F11 carrier. Shared Linux, rustc 1.100.1 and Lean 4.35.0. Source cf95e9a377b2. All IDs in the diagram are hexadecimal.]
