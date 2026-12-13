#set document(title: "Reduced lex interpolation for split S4 systems", author: "isogeny-labs / crypto")
#let navy = rgb("#16384b")
#let teal = rgb("#08796f")
#let pale = rgb("#eaf3f4")
#let ink = rgb("#183344")
#let base = "https://github.com/isogeny-labs/crypto/blob/"
#let study = base + "a4ebff7f792730ef4e2f1c697f5a86f36fe0b567/research/summation_fiber_lex_20261212/"
#set page(paper:"a4",margin:(left:19mm,right:19mm,top:19mm,bottom:20mm),
header:text(size:8.5pt,weight:"bold",fill:teal)[COMPUTATIONAL ALGEBRA #h(1fr) S₄  /  12 DEC 2026],
footer:text(size:8pt,fill:navy)[T-249  /  Research note  /  \[pcc:unverified\] #h(1fr) #context counter(page).display("1 / 1",both:true)])
#set text(font:"Lato",size:11pt,fill:ink)
#set par(leading:0.58em,spacing:0.79em)
#show link: it => text(fill:teal, it)
#show heading.where(level:1): it => block(above:0pt,below:11pt,text(size:24pt,fill:navy,weight:"bold",it.body))
#show heading.where(level:2): it => block(above:14pt,below:6pt,text(size:14pt,fill:teal,weight:"bold",it.body))
= A smaller interpolation problem
Fix the fourth input of a summation polynomial on a smooth short Weierstrass curve in characteristic above three. Let $w$ bound the number of distinct values of each remaining coordinate. We seek the entire reduced lexicographic Gröbner basis for the polynomial and its three domain constraints, with $x > y > z$.

#table(columns:(2.3fr,1fr,1.52fr),inset:8pt,stroke:none,fill:(x,y)=>if y==0 {navy} else if calc.odd(y) {pale} else {white},
..("Reconstruction method","Field cost","Evidence").map(v=>text(fill:white,weight:"bold",v)),
[Dense, skips zero factors],[$Theta(w^6)$],[Worst-case proof],
[Descending interpolation],[$O(w^4)$],[Rust and proof],
[Fast univariate variant],[$tilde(O)(w^3)$],[Theory only])
#text(size:9pt)[Worst-case arithmetic as resource caps grow. Inversion counts as one operation. The tilde suppresses logarithmic factors. A direct cubic grid scan fits within each bound.]

== Use the bounded number of completions
Fix $y,z$ and one lift of the target to the curve. There are at most two lifts each for $y$ and $z$. Each choice determines the remaining point by addition. Discard infinity. This gives at most four distinct $x$ values per pair and at most $4w^2$ zeros. The argument uses the #link("https://arxiv.org/pdf/1503.08001#page=3")[summation polynomial zero criterion].

Group by the remaining coordinates. Recover coefficients from high powers to low. When a group of size $m$ first contributes, subtract every known term of degree at least $m$. Interpolate the residual once on its $m$ nodes. Its coefficients supply data for the remaining coordinates.

#image("fibers.svg",width:100%)
#text(size:9pt)[The three-point check over $bold(F)_5$. Omitting the subtraction makes the relation fail at $(2,1,0)$. The diagram shows the calculation because the tests record correctness, with no timing metric.]

== Why the answer is reduced
Each level uses just the groups longer than its exponent. The resulting monomials are closed under division and number exactly as many as the points. For any monomial, interpolation cannot increase its lexicographic order. Subtract the interpolant from each minimal monomial outside this set. The relations vanish, their tails are standard, and dimension forces equality with the point ideal. See the #link(study + "README.md")[full argument] and #link(study + "fiber.rs")[Rust implementation].

#pagebreak()
= Where the exponents come from
== An upper bound for all split domains
Let $N$ be the number of zeros and $h$ the number of reduced basis elements. For each of at most four $x$ layers, the number of standard $z$ powers decreases as the $y$ exponent rises. A new minimal outside monomial needs a drop or the start of a layer. There are at most $w$ drops per layer, plus a possible pure $x^4$. Thus $h <= 4(w+1)+1$.

For each right-hand side, the lengths of the univariate solves at one coordinate sum to $N$. Each length is at most $w$. Quadratic line solves and reusing an evaluated row for each distinct $z$ cost $O(N w)$ per right-hand side. The full cost is $O((h+1) N w) = O(w^4)$. Fast univariate routines with delayed evaluation of high terms bring the derived bound to $tilde(O)(w^3)$.

== A family that forces dense elimination
For $Y^2=X^3+X+1$ at primes above three other than 31, take the larger class of abscissas with square or nonsquare right side. Put zeros in the square class. The chosen lifts all have the same Frobenius sign. For each $z$, at most four $y$ choices need exclusion for infinity or two-torsion. At least $w-4$ values remain.

In the #link(base+"555a8f154bbc7f5bb2be33a519125a7e47f9b25c/src/cryptanalysis/f4_fp/split_domain_scaled/mod.rs#L346-L382")[reference pivot loop], an unselected row at column $y^i z^j$ evaluates that monomial minus a combination of earlier ones. The residual vanishes at the original pivot labels. Its leading coefficient in $y$ is monic of degree $j$ in $z$. For $i,j < floor(w/4)$, at least $(w-j)(w-4-i)$ unselected rows have nonzero residual. There are quadratically many such pivots, each updating quadratically many rows across quadratically many entries. That gives the sixth power even with zero skipping.

== What the Rust checks cover
#block(fill:pale,inset:11pt,radius:4pt,width:100%)[
*4,096 subsets* of a small box and *18 admitted S₄ examples* matched the reference term for term. *629, 1,093 and 2,029 roots* exceeded its 600-point cap. A separate vanishing and dimension check passed in all cases. The batched recursion matched all nonempty examples using direct evaluation.
]
The first check stopped at the reference cap. The revised check requires the exact refusal. It rejects a corrupted coefficient and an omitted generator. The source replay runs locally with Rust 1.100.1 and a 512 MiB process limit. Input selection is deterministic. These are producer checks of the listed cases.

#text(size:9.5pt)[
#link(study+"check.sh")[Run the checks]   /   #link(study+"check.rs")[Inputs and comparisons]   /   #link(study+"certificate.rs")[Dimension check]   /   #link(study+"schedule.rs")[Batched schedule] \
Prior work includes #link("https://arxiv.org/abs/math/0604133")[Lederer] and #link("https://www.csd.uwo.ca/~mmorenom/HPCA-ACA-2017/Dahan-HPC-ACA.pdf")[Dahan]. The comparison is specific to the repository's dense loop. It makes no claim of priority or of a bound uniform in the summation order.
]
