# Why the F11 genus four trace has four rational kernel points

12 December 2026 · [PR #7945](https://github.com/isogeny-labs/crypto/pull/7945) · [Two-page PDF](reports/run-20261212T0808Z/report.pdf) · [Protocol](PROTOCOL.md) · [Exact output](results.txt) · [Lean checks](Kernel.lean)

The trace and its dual each have **256 geometric kernel points**.
As abstract groups over an algebraic closure, both kernels have type

$$
(\mathbf Z/4)^3 \times (\mathbf Z/2)^2.
$$

Of these points, 32 are killed by two and 224 have exact order four.
Exactly four are rational over $\mathbf F_{11}$, all killed by two.
This recovers both lists from [#7941](https://github.com/isogeny-labs/crypto/blob/446120acb3d5e94f7150c0044a64b81b12e674f5/research/genus4_full_trace_20261212/results.txt)
without importing its homomorphism tables. The calculation also
identifies the single nonzero rational point in each kernel with halves
in the geometric kernel. **None of those halves is rational.**
The geometric argument and the implementation await independent review.
[pcc:unverified]

## Fixed objects and conventions

Let $k=\mathbf F_{11}$, $K=k[z]/(z^4+4z^3+1)$ and $\sigma(c)=c^{11}$.
An integer with base-11 digits $c_i$ represents $\sum c_i z^i$ in $K$.
All coefficient lists start at the constant term. Use smooth projective
models, the canonical principal polarizations of the Jacobians and the
product polarization on the four elliptic factors. All torsion spaces
below use geometric points unless the field is specified.

* $C:Y^2=R(v)$ with coefficients $[5,4,0,1,10,10,3,9,0,5,6]$.
  Its ten distinct branch points give genus four.
* $E_0:y^2=e(X)$ with coefficients $[4394,5976,11894,1]$.
  Set $E_i=E_0^{\sigma^i}$ and $f_i=f_0^{\sigma^i}$ for $0\le i<4$.
  The [fixed model](model.rs) specifies $f_0=(N/J,Ym/l)$ from the
  [F11 witness of #7936](https://github.com/isogeny-labs/crypto/blob/47797bec97c42cd1ac715aa52b0dfd27df15d3d6/research/genus4_residue_20261212/witness-11.txt).
* Write $A=\operatorname{Res}_{K/k} E_0$ and $B=\operatorname{Jac}(C)$.
  Over $K$ the source is $\prod_i E_i$. On the product write
  $T=\sum_i f_i^*$ and $U=(f_{i*})_i$. Galois permutes the factors
  cyclically. These maps descend to $k$ and are dual by
  pullback–norm duality. In particular $A(k)=E_0(K)$, and the first
  coordinate determines a rational tuple.

## Why the full composites equal multiplication by four

A zero composite on two-torsion would not determine the degree. The
[cover checks](model.rs) use exact polynomial identities. The reduced
fractions satisfy $Rm^2 J^3=l^2 J^3 e(N/J)$, and $N/J$ has degree
four. Both hyperelliptic coordinates have degree two. Thus each $f_i$
has degree four, separable in characteristic 11.

**Opposite parity.** Put $a=-4$ and $c=11078$ in the packing above.
The code checks $c^2=a^5$, $c^\sigma=-c$ and

$$
v^{10}R(a/v)=c^2R(v),\qquad
(N/J)(a/v)=(N/J)(v),\qquad
c(m/l)(a/v)=v^5(m/l)(v).
$$

Hence $\tau(v,Y)=(a/v,cY/v^5)$ is an involution.
It fixes the projections with even index and negates those with odd
index. For indices of opposite parity, inserting $\tau$ in
$f_{j*} f_i^*$ shows that this homomorphism equals its negative.
The image of an elliptic curve is connected and lies in finite
étale two-torsion, so the homomorphism is zero.

**Equal parity, distinct indices.** The code checks $X_0=X_2$ and
$\deg\gcd(e_0,e_2)=2$. The two squarefree cubics differ by one
root each. Their square classes over $\bar k(X)$ are independent,
as seen at those two roots. Thus adjoining both ordinates gives a
degree-four biquadratic field over the common line. Its smooth curve
$D$ receives a degree-two map $h:C\to D$ since $X_0$ has degree eight
on $C$. Write $f_i=g_i h$ on this pair. Then
$f_{2*}f_0^*=2g_{2*}g_0^*$ by $h_*h^*=[2]$. Changing the sign of one
ordinate on $D$ kills the latter cross map by the same connectedness
argument. This works in reverse and conjugation handles indices 1,3.

The diagonal terms are $[4]$. Hence $UT=[4]_A$. As both varieties have
dimension four, $T$ is an isogeny and surjectivity gives $TU=[4]_B$.
Duality gives $\deg T=\deg U$, so each degree is $\sqrt{4^8}=256$.
Both kernels are killed by four and are étale because $11\nmid256$.
Thus the degree counts geometric points.

## How the two matrices are obtained

The ten roots of $R$ in increasing packed order are

~~~text
index    0  1    2     3     4     5     6     7     8      9
root     2  9  753  3438  4135  5456  7440  7797  8660  11976
sigma    0  1    7     2     6     3     9     5     4      8
~~~

Write $W_i$ for the corresponding Weierstrass points. For an even
subset $S$, use $\sum_{i\in S}[W_i-W_0]$. Symmetric difference adds
classes since twice any branch point is a hyperelliptic fibre $H$.
The full set gives zero by the divisor of $Y$ and $H\sim 2W_0$.
A proper nonempty relation can be complemented to have size two
or four. It would give an effective divisor of distinct branch points
in the linear system of $H$ or $2H$. These consist of whole fibres, as the
functions with poles bounded by $2H$ are polynomials of degree at most
two in $v$. This excludes such a relation. There are $2^8$ classes,
exhausting $B[2]$.

The basis is $b_i=[W_i-W_0]$ for $1\le i\le8$. An eight-bit word
selects these indices. Add index 0 for odd weight. This is the unique
even representative excluding index 9. The pairing exponent on two
even subsets is $|S\cap S'|\bmod 2$. Indeed, disjoint branch pairs
pair trivially by evaluating the ratios $(v-v_i)/(v-v_j)$ with divisor
$2(W_i-W_j)$. For a fixed pair all pairs sharing one point have the
same pairing by bilinearity, disjointness and alternation. That value
must be $-1$ by nondegeneracy, giving the formula.

For $A[2]$ use two bits per factor in index order. The basis $P_i,Q_i$
consists of the conjugates of $(2990,0),(5394,0)$, so their sum is
the conjugate of $(11930,0)$. On each factor the pairing exponent
is the binary determinant. Add these four exponents for the product.

### Pullback from fibres

For each projection and branch value $x$, factor the branch contribution
out of $N_i-xJ_i$ by taking its gcd with $R$. Use $J_i$ at the origin.
[The fibre check](branch.rs) requires a quartic with squarefree
branch part and a remaining square of a squarefree polynomial coprime
to $R$. Thus infinity contributes no missing root. Each simple branch
root contributes once and each doubled ordinary root contributes a
hyperelliptic pair, because the elliptic coordinate ramifies with
index two at the branch value. The pairs cancel relative to $2W_0$.

The table shows hexadecimal ten-bit branch subsets before subtraction
of the origin. Bit $j$ is $W_j$. XOR each finite column with the
origin column, then pass to the eight-bit quotient.

| Projection | Origin | $P_i$ | $Q_i$ | $P_i+Q_i$ |
|---|---|---|---|---|
| 0 | 003 | 0f0 | 000 | 30c |
| 1 | 003 | 268 | 000 | 194 |
| 2 | 003 | 30c | 000 | 0f0 |
| 3 | 003 | 194 | 000 | 268 |

For example $f_0^*(Q_0-O)$ is $b_1$ even though the finite fibre
has no branch contribution. Omitting the origin violates the relation
between the three nonzero elliptic points.

### Pushforward from branch values

Evaluate $N_i/J_i$ at every $W_j$. A pole gives the elliptic origin.
Every other value is a root of the corresponding cubic, hence determines
its unique elliptic point. This direct calculation gives the ten words
below. Since $W_0$ maps to zero, entries 1 through 8 give the columns
of $U$.

~~~text
branch images     00 00 5f d7 7d f5 f5 7d 5f d7
T                 79 01 ca 01 78 01 cb 01
U                 00 5f d7 7d f5 f5 7d 5f
Frobenius on A    04 08 10 20 40 80 01 02
Frobenius on B    01 40 02 20 04 ff 10 08
~~~

![Binary matrices with the elliptic and branch bases labelled](reports/run-20261212T0808Z/maps.svg)

[The audit](main.rs) checks the adjoint identity
$e_{2,B}(Tx,y)=e_{2,A}(x,Uy)$ and both Frobenius isometries on
65,536/65,536 pairs. It checks nondegeneracy, both composites on
two-torsion and both equivariance identities on all 256 inputs per
side. Complement independence is checked for all 256 classes.

## From rank to rational kernels

Both binary maps have eight distinct outputs, so each has rank three.
For example the trace columns are generated by 79, 01 and ca, which
are independent. For either geometric kernel $G$, the subgroup $G[2]$
therefore has order $2^{8-3}=32$. Write the group as $a$ copies of
$\mathbf Z/4$ and $b$ copies of $\mathbf Z/2$. Its order gives
$2a+b=8$ and its two-torsion gives $a+b=5$. Thus $a=3,b=2$.
This classifies the abstract groups. It leaves the full Frobenius
action on the order-four points open.

For $G=\ker T$, the group $2G$ equals $U(B[2])$ over $\bar k$.
If $x\in G$, choose $2y=x$. Then $Ty\in B[2]$ and $U(Ty)=2x$.
Conversely, write any $z\in B[2]$ as $Ty$. Then $2y\in G$ and
$Uz=2(2y)$. Exchange $T,U$ for the other kernel.

| Extension degree $d$ | Fixed in ambient two-torsion / 256 | Fixed in $G[2]$ / 32 | Fixed in $2G$ / 8 |
|---|---:|---:|---:|
| 1 | 4 | 4 | 2 |
| 2 | 16 | 8 | 4 |
| 4 | 256 | 32 | 8 |

![Numbers fixed by Frobenius and its powers on the two geometric subgroups](reports/run-20261212T0808Z/fixed.svg)

These counts hold in each direction. They also give the Jordan block
sizes of $\sigma$ on $G[2]$. Since $\sigma^4=1$ on this space in
characteristic two, $\sigma-1$ is nilpotent. The fixed dimensions for
$\sigma,\sigma^2$ are two and three. On a space of dimension five
this requires blocks of sizes four and one.

### Which rational elements occur

The fixed words on the two sides give the following full lists.
For $B$ use reduced Mumford pairs after moving $W_0$ to infinity by
$s=1/(v-2)$ and $t=Ys^5$. The notation $u/b$ means $u(s)=0,t=b(s)$
relative to $W_0$. Both complementary representatives give the same
class by [Cantor arithmetic](jacobian.rs).

| Word in $A[2]$ | First elliptic coordinate | Word in $B[2]$ | Mumford pair |
|---|---|---|---|
| 00 | $O$ | 00 | [1]/[] |
| 55 | (2990,0) | 01 | [3,1]/[] |
| aa | (5394,0) | 56 | [2,9,10,2,1]/[] |
| ff | (11930,0) | 57 | [6,8,7,9,1]/[] |

The columns list the two kernels separately. These fixed elements
match [the recorded kernels of #7941](https://github.com/isogeny-labs/crypto/blob/446120acb3d5e94f7150c0044a64b81b12e674f5/research/genus4_full_trace_20261212/results.txt).
The fixed doubles inside the geometric kernels are 00,aa for $T$ and
00,01 for $U$. Hence each of the two indicated nonzero points has 32
geometric halves in its own kernel.

### Why a fixed double has no fixed half in the kernel

This step needs information beyond the binary maps. The
[elliptic point count](elliptic.rs) includes the origin and all
ordinates at 14,641 abscissas. The [curve counts](model.rs) in
degrees 1 through 4 are 12, 122, 1,332 and 15,146 including infinity.
Newton identities on power sums $0,0,0,-504$ and the functional
equation give $L_C(t)=1+126t^4+14641t^8$. Both rational groups
have order $14768=16\cdot923$. Each has four points killed by two.
The [order-eight checks](main.rs) multiply these seeds by 923.

| Group | Seed | Result $x$ | $4x$ | $8x$ |
|---|---|---|---|---|
| $A(k)$ | (11,5850) | (1370,6934) | (5394,0) | $O$ |
| $B(k)$ | $[(3,1)-W_0]$ | [6,4,7,4,1]/[8,0,10,3] | [3,1]/[] | [1]/[] |

It follows that each rational two-primary group is
$\mathbf Z/8\times\mathbf Z/2$. Suppose an element of order four
belongs to the rational trace kernel. In these coordinates it equals
$2x+t$ for some rational $x$ of order eight and some rational
$t$ killed by two. Since $T$ kills all rational two-torsion,
$2T(x)=0$. Since $U$ kills all rational two-torsion on its side,
$4x=U(T(x))=0$. This contradicts the order of $x$. The same argument
interchanging the maps handles the dual. Consequently for either
kernel $2(G^\sigma)=0$ even though $(2G)^\sigma$ has order two.

## Reproduction and proof scope

Run the following in this directory. The native replay needs current
stable Rust, a POSIX shell, mktemp and diff. The separate proof replay
uses the [pinned Lean distribution](lean-toolchain) on PATH with its
bundled leanchecker. Neither replay needs a network or an earlier PR.

~~~sh
sh replay.sh
sh check-lean.sh
~~~

The [native replay](replay.sh) uses overflow checks and compares the
complete [output](results.txt). [Seven negative controls](controls.rs)
omit the origin, use an ordinary transpose, reverse a Frobenius shift,
change one branch image, perturb the numerator, try a different
exponent-four type of order 256 and remove the dual torsion condition.
For the last control $T=[4],U=1$ on $\mathbf Z/8\times\mathbf Z/2$
satisfy both composite identities yet leave order-four points in
the trace kernel. An eighth test matches the four Rust matrices to
the constants in [Kernel.lean](Kernel.lean).

| Lean declaration in namespace Carrier | Checked statement and boundary |
|---|---|
| onBases | The four supplied matrices satisfy adjunction on all basis pairs, commute with the specified Frobenius actions and compose to zero on the bases. |
| counts | Both matrices have 32 zero inputs among 256 words, with the displayed lists of fixed kernel words. |
| elementary | The two equations on nonnegative multiplicities imply $(a,b)=(3,2)$. Group classification and degree are inputs to those equations. |
| alternatives, noOrderFour | On the rational two-primary group in the stated coordinates, doubling, vanishing on the second factor, the reverse torsion condition and the composite imply every kernel point doubles to zero. |
| doubles | The geometric double-image identity follows from the existence of halves, surjectivity, compatibility with doubling and the composite. |

The [Lean transcript](lean-output.txt) records each axiom report and
the fresh replay. The module imports only Init and uses kernel reduction
for the finite matrix computations. The toolchain follows
[crypto-lean at 74f8e913](https://github.com/aburan28/crypto-lean/blob/74f8e91395ec7dddc457f858b7aca9b34fe1a7a4/lean-toolchain).
No library from that repository is imported. The curve identities,
geometric interpretation of the matrices, group classification and
point counts use the written argument and Rust. These parts have no
Lean formalization here.

## Context and provenance

* [#7932](https://github.com/isogeny-labs/crypto/pull/7932) and [#7936](https://github.com/isogeny-labs/crypto/blob/47797bec97c42cd1ac715aa52b0dfd27df15d3d6/research/genus4_residue_20261212/README.md)
  give the double-cover construction and sign argument.
  [Bruin and Kulkarni, Remark 3.3](https://arxiv.org/abs/2309.01959)
  discuss the common branch locus and conic. The arithmetic adapts
  [#7941](https://github.com/isogeny-labs/crypto/blob/446120acb3d5e94f7150c0044a64b81b12e674f5/research/genus4_full_trace_20261212/README.md) and follows
  [Cantor](https://doi.org/10.1090/S0025-5718-1987-0866101-0) for reduction.
  The [photographed Proposition 4](https://doi.org/10.1007/978-3-642-55220-5_3)
  concerns faithful translation actions on a projective line. The
  kernel here belongs to a sum of divisor pullbacks.
* [Protocol commit](https://github.com/isogeny-labs/crypto/commit/3898f2d09eebe247abec580683d1621e15f7ff4b) ·
  [Source snapshot](https://github.com/isogeny-labs/crypto/commit/0175250e8fd716a53e94e2dff7a7edf06ae4ce08) ·
  [Editable report](reports/run-20261212T0808Z/report.typ).
  Run rh1-bb1cde3ab7a93208 used rustc 1.100.1 and Lean 4.35.0 on shared
  Linux. The research KB executable was unavailable. Comparisons use
  the linked studies and sources. This is one deterministic finite
  example, with no speed, priority, general density or discrete-log claim.
