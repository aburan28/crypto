# Frobenius on the two F11 genus four kernels

12 December 2026 · [PR #7952](https://github.com/isogeny-labs/crypto/pull/7952) · [PDF](reports/run-20261212T0836Z/report.pdf) · [Trace tuples](trace.tsv) · [Dual classes](dual.tsv) · [Protocol](PROTOCOL.md) · [Output](results.txt)

**Both kernels split over $\mathbf F_{11^8}$, and degree eight is
necessary.** Each has 256 points in 54 Frobenius orbits. Exactly
128 points first occur over the degree-eight extension. All 128
have order four. This completes the extension counts left open in
[#7945](https://github.com/isogeny-labs/crypto/blob/441926f4eee0a7f4c52243be99cb59902e6d646d/research/genus4_geometric_kernel_20261212/README.md) for the fixed carrier.
The calculation awaits independent review. [pcc:unverified]

![Counts by the smallest field containing a point, for either kernel](reports/run-20261212T0836Z/degree.svg)

## Count each point once

Use arithmetic Frobenius $F$ on coordinates, raising them to the
eleventh power. The first three columns count the kernel points
fixed by $F^d$. The next column counts only points whose smallest
field of definition is $\mathbf F_{11^d}$. The last column counts
orbits of length $d$. The table applies separately to each kernel.

| $d$ | Order 1 fixed | Order 2 fixed | Order 4 fixed | First occur at $d$ | Orbits |
|---:|---:|---:|---:|---:|---:|
| 1 | 1 | 3 | 0 | 4 | 4 |
| 2 | 1 | 7 | 8 | 12 | 6 |
| 4 | 1 | 31 | 96 | 112 | 28 |
| 8 | 1 | 31 | 224 | 128 | 16 |

Thus the fixed totals are **4, 16, 128, 256** out of 256. The
two-torsion orbits of exact lengths 1, 2, 4, 8 number 3, 2, 6, 0
when the identity is excluded. The corresponding order-four counts
are 0, 4, 22, 16. For any other extension degree $n$ take the
row with $d=\gcd(n,8)$ for the fixed counts.

## Coordinates and Frobenius

Let $k=\mathbf F_{11}$,
$K=k[z]/(z^4+4z^3+1)$ and $L=K[w]/(w^2-14)$. The symbol 14
denotes $3+z$ in base-11 packing. Pack $a+bw$ as
$\operatorname{pack}(a)+14641\operatorname{pack}(b)$, where a quartic
element uses its four base-11 digits starting with the constant.
[The field check](field.rs) finds that 14 has order
$14640=2^4\cdot3\cdot5\cdot61$. A unit of this order accounts for
every nonzero residue in the quartic ring. Thus $K$ is a field and
14 is a nonsquare. The quadratic extension has $11^8$ elements.

Use smooth projective models and the [F11 projection of #7936](https://github.com/isogeny-labs/crypto/blob/47797bec97c42cd1ac715aa52b0dfd27df15d3d6/research/genus4_residue_20261212/witness-11.txt).
Write $C:Y^2=R(v)$ and $E_0:y^2=e(X)$ with coefficients in
ascending order

~~~text
R = [5,4,0,1,10,10,3,9,0,5,6]
e = [4394,5976,11894,1]
~~~

Set $A=\operatorname{Res}_{K/k}E_0$ and $B=\operatorname{Jac}(C)$.
Over $K$, $A$ splits as the four conjugate elliptic factors $E_i$.
For $f_0=(N/J,Ym/l)$ in [model.rs](model.rs), take
$f_i=f_0^{F^i}$, $T=\sum_i f_i^*:A\to B$ and $U=(f_{i*})_i$.
Use the standard principal polarizations, with the product
polarization on $A$. Denote the geometric kernels by $G=\ker T$
and $H=\ker U$.

### Why both kernels occur in the same scan

The [cover argument](https://github.com/isogeny-labs/crypto/blob/441926f4eee0a7f4c52243be99cb59902e6d646d/research/genus4_geometric_kernel_20261212/README.md) uses the
involution $(v,Y)\mapsto(-4/v,11078Y/v^5)$, fixing even projections
and negating odd ones. In each pair the two elliptic projections share
an abscissa and have independent ordinate square classes. Changing one
ordinate sign on the intermediate double cover kills the within-pair
cross homomorphism. In both cases a connected image killed by two is
zero. [The model checks](model.rs) repeat the rational-function,
sign and common-root identities. Each $f_i$ has degree four.

Diagonal push-pull gives $UT=[4]$. The dimensions are both four,
so $T$ is an isogeny and $TU=[4]$ as well. Duality makes the
degrees equal. Thus each degree is $4^4=256$, prime to 11. Both
kernels are étale and killed by four. In particular

$$
G=\{x\in A[4]:T(x)=0\},\qquad H=T(A[4]).
$$

The second equality follows from $UT=[4]$ and surjectivity of $T$.
Indeed any lift $x$ of $y\in H$ satisfies $4x=Uy=0$. This gives
actual Jacobian classes for the entire dual kernel.

### Construct all four-torsion inputs

For a permutation $(r,s,t)$ of the three elliptic roots, take
$u^2=r-s$, $v^2=r-t$. Every element of $K$ has a square root in
$K$ or $wK$. Search these sets in that order, using increasing
packed coefficients. [The point calculation](torsion.rs) checks
that $(r+uv,uv(u+v))$ doubles to $(r,0)$. The chosen halves are

| Half | Coordinates on $E_0$ | Double |
|---|---|---|
| $P$ | (122431032,121917102) | (2990,0) |
| $Q$ | (4590,3641) | (5394,0) |

The doubles are independent, so $P,Q$ form a basis of $E_0[4]$.
The code checks 16 distinct points and the full addition table.
Conjugate this basis on each factor. The resulting $16^4=65,536$
tuples exhaust $A[4]$ over $L$ and therefore also split $G,H$.

An elliptic tuple ID is a four-digit hexadecimal word. **Read the
rightmost digit first.** Digit $i$ encodes $a_i+4b_i$ for the point
$a_iF^iP+b_iF^iQ$ on $E_i$, with both scalars modulo four.
Frobenius shifts the factors one position. The last factor returns
to the first with the extra action

$$
F^4P=P+2Q,\qquad F^4Q=Q.
$$

This is computed on coordinates. A plain cyclic rotation would
incorrectly force every orbit length to divide four.

## From individual pullbacks to the two tables

For an elliptic point $(x,y)$ with $y\ne0$, set
$A_x=\operatorname{monic}(N-xJ)$. All twelve inputs of exact
order four on the first factor pass the squarefree degree-four and
unit checks here. Compute $B_x=yl/m\bmod A_x$ and check
$B_x^2=R\bmod A_x$. This gives the positive fibre without factoring.
For the three nonzero points killed by two, the gcd with $R$ gives
the branch part and the remaining square contributes whole
hyperelliptic pairs.

Move $W=(2,0)$ to infinity using $s=1/(v-2),t=Ys^5$.
The origin fibre is $W+(9,0)$ plus one hyperelliptic pair.
The correction relative to $4W$ is the nonzero class $[(9,0)-W]$
of order two. Add it to each positive pullback. The origin maps
to zero. [Cantor addition](jacobian.rs) works with reduced pairs
$u(s)=0,t=b(s)$ in this chart.

[The scan](scan.rs) constructs the image by repeatedly adding
the eight generator images until the set is closed. It records
a lift for each class. It then assigns every tuple its reduced
class and checks all $8\cdot65536=524288$ generator edges and
every Frobenius transition. Each of the 256 classes has 256 lifts.
A separate zero test compares the sum for factors 0 and 1 with the
negative sum for 2 and 3 on all 65,536 tuples. The two tests agree.
For $H$ Frobenius acts directly on the coefficients of the reduced
pair. [The orbit calculation](orbits.rs) follows each point until
its first return, checks that the action permutes the whole set and
records the least ID in each cycle.

![Two example rows followed through eight applications of Frobenius](reports/run-20261212T0836Z/cycle.svg)

The upper IDs follow the trace tuple 1157. After four steps it
becomes 99df. The lower IDs follow dual class 0001, reaching 0032
in four steps. Each returns to its start in eight steps. Matching
positions in this diagram have the same step number. The diagram
does not specify an isomorphism between the kernels.

## A compact description of both actions

Use $M=(\mathbf Z/4)^3\times(\mathbf Z/2)^2$ with coordinates
$(a,b,c,d,e)$. The [five generators](action.rs) of $G$ in product
notation are

~~~text
generator        x      y      z      r      s
tuple          1157   0426   4e4e   020a   aaaa
(F-1) image    0426   4e4e   aaaa   22aa   0000
~~~

The last two have order two. The word 22aa represents $2x$. The 256
combinations $ax+by+cz+dr+es$ are distinct and exhaust $G$.
This gives the action

$$
F_G(a,b,c,d,e)=(a+2d,\ b+a,\ c+b,\ d,\ e+c).
$$

All outputs are reduced in their respective coordinate groups.

### Pairing and the twist

Choose the primitive fourth root $\zeta=e_4(P,Q)$. There is no
need to identify its sign in the field. The conjugate basis on
factor $i$ has pairing $\zeta^{11^i}$. For product words $v,v'$
the exponent in the product Weil pairing is therefore

$$
E(v,v')=\sum_{i=0}^3(-1)^i(a_i b'_i-b_i a'_i)\pmod4.
$$

For $x\in G$ and $y=Tq\in H$, use $\zeta^{E(x,q)}$.
[The code](scan.rs) checks $E(G,G)=0$ on all 65,536 pairs, so
this is independent of the lift. All 256 rows and all 256 columns
are distinct. This gives a perfect pairing with the character
group, as expected from the quotient $A[4]/G$ and its maximal
isotropic subgroup $G$. The computation also checks

$$
E(Fx,Fq)=11E(x,q)=-E(x,q)\pmod4.
$$

The untwisted identity fails on 28,672 of 65,536 pairs. The direct
action on the Jacobian classes is available independently of this test.

In dual coordinates $h=(p,q,r,s,t)$ the exponent paired with
$(a,b,c,d,e)$ is $ap+bq+cr+2ds+2et$. Obtain the five entries from
the pairings of a lift with the five generators, dividing the last
two even exponents by two. The code checks all 65,536 lifts against
the associated class. Solving the twisted identity for
$F_H(h)=(p',q',r',s',t')$ gives

$$
t'=t,\quad r'=-r-2t,\quad q'=-q-r',\quad
p'=-p-q',\quad s'=s+p'\bmod2.
$$

In particular the two fourth powers are

$$
F_G^4(a,b,c,d,e)=(a,b,c+2a,d,e),\qquad
F_H^4(p,q,r,s,t)=(p+2r,q,r,s,t).
$$

Thus the eighth powers are the identity. An odd first coordinate
on $G$ or odd third coordinate on $H$ forces degree eight. This
accounts for exactly half of each group.

### Cross-checks with the earlier studies

[The binary check](binary.rs) reconstructs the branch basis of
[#7945](https://github.com/isogeny-labs/crypto/blob/441926f4eee0a7f4c52243be99cb59902e6d646d/research/genus4_geometric_kernel_20261212/results.txt) in the odd chart, evaluates
the pushforward on each branch point and compares all binary
pullbacks, both Frobenius actions and the two sets of geometric doubles.
Over degrees 1, 2, 4, 8 the fixed counts in each two-torsion kernel
are 4, 8, 32, 32. Among the eight geometric doubles the counts
are 2, 4, 8, 8.

The rational trace tuples have IDs 0000, 2222, 8888, aaaa. Their
first coordinates are $O,(2990,0),(5394,0),(11930,0)$. The four
rational dual classes have the following pairs. They match
[#7941](https://github.com/isogeny-labs/crypto/blob/446120acb3d5e94f7150c0044a64b81b12e674f5/research/genus4_full_trace_20261212/results.txt) exactly.

~~~text
0000    [1]/[]
0011    [3,1]/[]
0085    [6,8,7,9,1]/[]
008c    [2,9,10,2,1]/[]
~~~

Direct subtraction of a point from its fourth Frobenius iterate
gives zero 128 times per kernel. The other 128 differences are
the tuple 8888 on $G$ and class 0011 on $H$. These are the unique
nonzero rational geometric doubles identified in #7945.

## Replay and evidence

Run from this directory. The native replay needs current stable Rust,
a POSIX shell, mktemp and diff. The optional proof replay uses
[Lean 4.35.0](lean-toolchain) and its bundled leanchecker on PATH.
Neither replay needs the network or any earlier checkout.

~~~sh
sh replay.sh
sh check-lean.sh
~~~

[The script](replay.sh) compiles [main.rs](main.rs) with overflow
checks, runs [eight negative controls](controls.rs) and compares the
two full TSV files plus [results.txt](results.txt) byte for byte.
The controls test false quartic descent, dropping the wrap
conjugation, a missing origin correction, a changed tuple digit,
a missing twist, uniform orientation on the conjugate factors,
an incorrect character and a wrong order-preserving dual image.

* [trace.tsv](trace.tsv) gives 256 product tuples. Columns E0 to E3
  use the packed coordinates above and O denotes the origin.
* [dual.tsv](dual.tsv) gives 256 reduced classes, their product lifts
  and the two coefficient lists, constant term first. The column
  named v is the Mumford ordinate polynomial $b$ in $t=b(s)$.
* In both tables id, F, double, orbit_min, lift where present, and
  code are hexadecimal. F and double refer to IDs in the same file.
  Order and degree are decimal. The two-digit code packs the five
  group coordinates as $a+4b+16c+64d+128e$ or the same expression
  in the dual coordinates. These codes are distinct from the IDs.

### Proof scope

[Orbits.lean](Orbits.lean) imports only Init. It uses kernel reduction
on the explicit formulas. [The transcript](lean-output.txt) records
the toolchain, axiom reports and a fresh replay. None of the three
declarations depends on any axioms.

| Declaration under Orbits | Checked statement |
|---|---|
| powers_checked | On the 256 codes each formula stays in range and has the displayed fourth power, whose square is the identity. |
| counts_checked | With orders in the stated product group, both formulas give the four displayed fixed-count rows. |
| cycle_counts | Subtraction and division give the cycle counts for the three order strata. |

The identification of the geometric kernels with these formulas uses
the written derivation, Rust and the actual tables. The Lean statements
do not formalize the curves or the Weil pairing. The toolchain follows
[crypto-lean at 74f8e913](https://github.com/aburan28/crypto-lean/blob/74f8e91395ec7dddc457f858b7aca9b34fe1a7a4/lean-toolchain).
No external Lean library is needed.

## Sources and limits

The [earlier construction](https://github.com/isogeny-labs/crypto/blob/47797bec97c42cd1ac715aa52b0dfd27df15d3d6/research/genus4_residue_20261212/README.md) follows
the common branch description in [Bruin and Kulkarni, Remark 3.3](https://arxiv.org/abs/2309.01959).
Finite field and divisor routines adapt the two earlier studies
linked above. [Cantor](https://doi.org/10.1090/S0025-5718-1987-0866101-0)
describes the reduction algorithm. The photographed
[Proposition 4](https://doi.org/10.1007/978-3-642-55220-5_3) concerns
faithful translation actions on a projective line. The maps here are
divisor pullbacks and pushforwards.

[Protocol commit](https://github.com/isogeny-labs/crypto/commit/6e8a71d7034a8adab5828adb5988b5da498dcec8) ·
[Source and table snapshot](https://github.com/isogeny-labs/crypto/commit/cf95e9a377b2acdef8eaa7bcb66e7773f2ed2a86) ·
[Editable report](reports/run-20261212T0836Z/report.typ).
Run rh1-bb1cde3ab7a93208 used rustc 1.100.1 and Lean 4.35.0 on shared
Linux. The research KB executable was unavailable. Comparisons use the
linked sources. These results concern one fixed example and make no
timing, novelty, density or discrete-log claim.
