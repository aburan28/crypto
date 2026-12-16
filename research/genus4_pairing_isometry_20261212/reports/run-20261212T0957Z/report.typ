#let ink = rgb("#153549")
#let teal = rgb("#006757")
#let study = "https://github.com/isogeny-labs/crypto/blob/5b77aa052d025c9e57b4308a46de804441bebba7/research/genus4_pairing_isometry_20261212/"
#let refurl(url,label)=text(fill:teal,link(url,underline(label)))
#let file(path,label)=refurl(study+path,label)
#set document(title:"Isometry classes of pairings on the F11 genus four kernels")
#set page(paper:"a4",margin:(x:18mm,y:19mm),
header: context {set text(size:8pt,fill:teal,weight:"bold"); [ISOGENY LABS   /   FINITE FIELD GEOMETRY #h(1fr) 12 DECEMBER 2026]},
footer: context {set text(size:8pt,fill:ink); [#link("https://github.com/isogeny-labs/crypto/pull/7965")[PR 7965]   /   rh1-bb1cde3ab7a93208   /   #raw("[pcc:unverified]") #h(1fr) #counter(page).display("1 / 1",both:true)]})
#set text(font:"DejaVu Sans",size:11.2pt,fill:ink)
#set par(leading:0.65em)
#show heading.where(level:1): set text(size:19pt,fill:ink)
#show heading.where(level:2): set text(size:13.5pt,fill:teal)
= Seven quartic classes become five

#text(size:12pt)[The 65,536 perfect symmetric pairings over the quartic field fall into *seven isometry classes*. Over degree eight the 458,752 pairings give *five classes*. Every one of the five has a quartic representative.]

#image("extension.svg",width:100%)

These are the pairings into fourth roots of unity counted in #refurl("https://github.com/isogeny-labs/crypto/blob/435e74764e52d61adf7067c35e3c7a3846da0b10/research/genus4_pairing_descent_20261212/README.md","PR 7960") on each finite kernel of one genus four example over $bold(F)_(11)$. An isometry changes the basis while preserving the pairing values and commuting with the relevant power of Frobenius.

== The coordinate swap and the diagonal

The swap from PR 7960 represents the quartic class N. Over degree eight it is isometric to the diagonal form, which represents N in the larger field. The diagonal matrix itself fails the quartic field condition.

For the swap $P$ and diagonal $Q$, this matrix satisfies $P = T^t Q T$. It fails to commute with fourth-power Frobenius.

#block(fill:rgb("#e6f3ef"),width:100%,inset:7pt,radius:4pt)[
$ T=mat(3,1,1,2,0;0,1,1,0,0;1,3,0,0,0;1,1,1,1,0;0,0,0,0,1), quad
T^(-1)=mat(1,1,0,2,0;1,1,3,2,0;3,0,1,2,0;1,0,0,1,0;0,0,0,0,1) $]

In each degree-eight class, exactly one seventh of the forms are defined over the quartic field. For example A1 contains $2,048 + 4,096 = 6,144$ quartic forms among 43,008. The #file("extension.tsv","nine explicit maps and inverses") cover all seven arrows and both pairs that become isometric.

#text(size:9.4pt)[#file("orbits.tsv","Representatives and stabilizers")  ·  #refurl("https://github.com/isogeny-labs/crypto/blob/codex/genus4-pairing-isometry-20261212/research/genus4_pairing_isometry_20261212/README.md","Full derivation")  ·  #file("results.txt","Native totals")]

#pagebreak()
= Why two pairs of classes combine

Both kernels have three cyclic factors of order four followed by two of order two. On trace coordinates the fourth power of Frobenius adds twice the first coordinate to the third. The eighth power is the identity. This extra freedom lets more changes of basis act over degree eight.

== Three vectors distinguish the A classes

Write $M$ for the kernel. Restrict the pairing exponent to points killed by two and divide by two. This gives a binary form on $M[2] \/ 2 M$. It is nonalternating in class N and alternating in the A classes.

In the A classes the exponent of a point paired with itself gives a norm modulo four on $M \/ M[2]$. The binary pairing on this quotient singles out three orthogonal unit vectors, each of norm 1 or 3. In degree four two of them sum to the distinguished third coordinate vector. The other stands alone.

#image("signs.svg",width:100%)

The two digits count norms of 3 in the pair and on the singleton. In degree eight all three vectors can be permuted. Only the total matters. A01 and A10 both give A1, while A11 and A20 both give A2.

== Checking completeness

The native program generates all allowed basis changes from 26 elementary maps in degree four and 29 in degree eight. The two group orders are 100,663,296 and 2,113,929,216. Dividing a group order by the size of a class gives the stabilizer order for that class.

The #file("main.rs","orbit search") records a basis change for every visited form. An independent check compares the classes with the #file("classes.rs","norm test") and scans all 2,097,152 symmetric matrices. #file("Isometry.lean","Lean") checks the displayed certificates, the binary centralizer and the arithmetic of the class sizes.

#block(fill:rgb("#e6f3ef"),width:100%,inset:10pt,radius:4pt)[
Run #file("replay.sh","sh replay.sh 8 140110") to recover the map from the swap to the diagonal form. Run #file("check-lean.sh","sh check-lean.sh") for the fresh proof check.]

#text(size:9.2pt)[#file("controls.rs","Ten controls")  ·  #file("lean-output.txt","Axiom reports")  ·  Shared Linux, rustc 1.100.1 and Lean 4.35.0. \
Source 5b77aa052d02. The classification concerns the two finite kernels only.]
