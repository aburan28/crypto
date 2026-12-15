# Which quartic targets can an isometry move to a square?

12 December 2026 · [PR #8008](https://github.com/isogeny-labs/crypto/pull/8008) · [Two-page report](reports/run-20261212T1357Z/report.pdf) · [Rank counts](ranks.tsv) · [Group orders](orders.tsv) · [Orbit sizes](shapes.tsv) · [Point examples](sample.tsv)

**16,576 of 425,984 targets can be moved to a compatible square.**
Of these, 10,240 already pass the tests in [#8004](https://github.com/isogeny-labs/crypto/blob/b9496bd53a50214e0c5e6116caf783dcb6c7b30b/research/genus4_square_criterion_20261212/README.md)
and **6,336** acquire a passing representative by conjugation.
The other 409,408 have no such representative. Requiring the change
to commute with the action of $F^2$ on the binary quotient leaves
only the original 10,240. [pcc:unverified]

The counts apply separately to each of the two fixed genus four
kernels over $\mathbf F_{11}$. There are 2,816 classes with a chosen
subgroup $L$ and chosen pairing $B$. A target includes its class in
the key. Throughout this study the Frobenius $F$, the subgroup and
the pairing stay fixed. We move **only the target** $A$ by
$A\mapsto gAg^{-1}$ with $g\in G=\operatorname{Isom}(M,B)_L$,
the setwise stabilizer of $L$. An additional reachable target
still has no compatible root in its original coordinates.

![The five ways an orbit meets the direct squares](reports/run-20261212T1357Z/shapes.svg)

Of 117,376 orbits, 109,312 contain no square, 6,432 consist entirely
of squares and 1,632 contain both kinds. The last group contributes

$$
736(3-1)+512(4-2)+384(12-2)=6{,}336.
$$

Each of the 8,064 successful orbits meets the direct squares in
**one orbit of the centralizer** of $P$ in the binary image of $G$.
This last statement is an exhaustive observation for the fixed data.
The [replay](orbits.rs) partitions every full orbit again under the
centralizer and checks the number of passing parts.

## Which binary maps lift?

Use additive exponents modulo four for the symmetric perfect pairing
$B$ of [#7956](https://github.com/isogeny-labs/crypto/blob/6ed2b99989da7eeb808c92d5b55d06e516fc900a/research/genus4_kernel_pairings_20261212/README.md). Here
$M=C_4^3\oplus C_2^2$, $L=L^\perp$, $Q=M/L$ and $L$ and $Q$
are both elementary of order 16 or both of type $(4,2,2)$.
The [cross pairing](https://github.com/isogeny-labs/crypto/blob/2a1f7efd2dab32c77b8008a46d616000e3e97510/research/genus4_pairing_extensions_20261212/README.md)
$C:L\times Q\to \mathbb Z/4$ is perfect.
Set

$$
V=Q/2Q,\qquad W=Q[2]/2Q\subseteq V .
$$

For $v\in V$ take a representative $x\in M$ and define

$$
\lambda(v)=B(x,x)\bmod 2,\qquad
q(v)=B(x,x)\bmod 4\quad (v\in W).
$$

Changing $x$ by $2y$ has no effect modulo four. Changing it by
$\ell\in L$ adds $2B(x,\ell)$, which is even and vanishes
modulo four when $2x\in L$. Thus both functions are well-defined.

**Lifting criterion.** The image $H$ of $G$ on $V$ consists exactly
of the invertible linear maps $R$ satisfying

$$
R(W)=W,\qquad \lambda\circ R=\lambda,\qquad
q\circ R|_W=q .
$$

Necessity follows from the definitions. For sufficiency, first
lift $R$ to $U\in\operatorname{Aut}(Q)$. In elementary type $W=V=Q$
and there is just one choice. In mixed type the two short generators
must map into $Q[2]$. The long generator must map outside $Q[2]$.
Each of the three images admits either value of the high bit of its
long coordinate. This gives eight lifts. Each is surjective since
the images span modulo $2Q$ and doubling their span gives $2Q$.
The following argument works for every such $U$.

### Respecting the relations in M

There is a unique automorphism $D$ of $L$ satisfying
$C(D\ell,Ua)=C(\ell,a)$ by perfectness. Take quotient generators
$a_i$ with lifts $x_i\in M$ and preliminary representatives $z_i$
of $Ua_i$. For short $a_i$ we need $2z_i=D(2x_i)$.
We may adjust $z_i$ by an element of $L$, so it suffices that the
difference belongs to $2L$.

The annihilator of $Q[2]$ in $L$ is $2L$, by inclusion and the
orders of the groups. For $b\in Q[2]$ with lift $y$, choose $w$
above $Ub$. Polarizing $q$ on $W$ gives

$$
C(2z_i,Ub)=2B(z_i,w)=2B(x_i,y)=C(D(2x_i),Ub).
$$

Thus $D(2x_i)-2z_i$ belongs to $2L$. Choose an element of $L$
whose double is this difference and add it to $z_i$.
A long generator requires only $4z_i=0$. The resulting images of
$L$ and the $x_i$ respect the presentation of $M$ and give an
automorphism because they induce automorphisms on $L$ and $Q$.

### Repairing the pairing

The remaining discrepancy is the symmetric matrix

$$
E_{ij}=B(x_i,x_j)-B(z_i,z_j).
$$

It factors through $Q$ because the cross pairing is already correct.
It is even whenever either index is short, with zero short diagonal
by $q$ and even long diagonal by $\lambda$. To correct it, take
$K$ with strict upper triangle from $E$, zero lower triangle,
zero short diagonal and long diagonal $E_{11}/2$ when present.
Then $K+K^t=E$ modulo four. Each row determines a unique $h_i\in L$
by $C(h_i,Ua_j)=K_{ij}$. For a short row $2h_i=0$ by perfectness.
Replacing $z_i$ by $z_i+h_i$ now preserves all relations and all
pairings since $B(L,L)=0$. This constructs the required $g$.

The [native solver](group.rs) also checks the converse computationally.
It tests the doubling relations and Gram correction on points for every
automorphism of $Q$, independently of the binary test, and compares
the decisions before reducing modulo two. There are 20,160 candidates
in elementary type and 192 in mixed type. Across the classes these
give $256\cdot20{,}160+2{,}560\cdot192=5{,}652{,}480$ checks.
The replay retains a point lift for each of the 15,232 pairs of a
class and a distinct image element. It checks bijectivity, additivity
on all generator steps, the quotient action, the pairing and closure
of the binary image.

## Conjugation with the quotient involution held fixed

For a target $A=T_t F^4$ use the binary form

$$
d_A(v,w)=B((A-I)x,y)/2,\qquad v=[x],\quad w=[y]\text{ in }V.
$$

In the packed words of [#7996](https://github.com/isogeny-labs/crypto/blob/96abad43011ea1907d46449a1e82b08dc7882333/research/genus4_correction_squares_20261212/README.md),
$2d_A$ is the target word XOR `00000002`. This accounts for $F^4$.
By [#8004](https://github.com/isogeny-labs/crypto/blob/b9496bd53a50214e0c5e6116caf783dcb6c7b30b/research/genus4_square_criterion_20261212/README.md) the operator is a direct
square exactly when $d_A(x,Px)=0$ for all $x$ and $d_A$ vanishes
on all pairs in $\ker(P-I)$, where $P$ is induced by $F^2$.
In each class $P\in H$ since a compatible corrected quadratic
operator is an isometry inducing $P$.

If $g$ induces $R$, the identity
$d_{g^{-1}Ag}(x,y)=d_A(Rx,Ry)$ follows from preservation of $B$.
The form determines the operator by the perfect cross pairing.
Thus we can partition targets by pulling forms back by $H$.
For the explicit forward conjugator, if $g_x A_x g_x^{-1}=A_{\min}$
and $g_y A_y g_y^{-1}=A_{\min}$ share the same orbit representative,
then $g_y^{-1}g_x$ takes $A_x$ to $A_y$. The representative here
is the least target word of its orbit.

Equivalently one can keep $d_A$ and apply the two tests with
$RPR^{-1}$ in place of $P$. This change of variables provides
a second count. Put $J=C_H(P)$. A pullback by $R\in J$ preserves
both tests, so the centralizer cannot acquire new hits. This concerns
commutation **on $V$**. We impose no commutation on the point lift.
Conjugating the target and involution together would preserve the
original answer for every change.

In an orbit of size $s$ with $a$ direct squares, the number of
distinct conjugates of $P$ passing for any given member is

$$
[H:J]\,a/s .
$$

Indeed each member occurs under $|H|/s$ group elements and each
conjugate of $P$ occurs $|J|$ times. The [census](orbits.rs)
evaluates both sides on every target. It also counts 160,768
centralizer orbits. Exactly 8,064 are entirely direct squares.

### Group sizes and gains

Write $n=\dim V$ and $r=\operatorname{rank}(1+P)$, the number of
swapped pairs in a permutation basis. Each line gives counts per
class with those image and centralizer orders. The last two columns
count additional reachable targets.

| $n$ | $r$ | Order of $H$ | Order of $J$ | Classes | Direct | New rank 2 | New rank 4 |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 3 | 0 | 2 | 2 | 512 | 1 | 0 | 0 |
| 3 | 0 | 4 | 4 | 512 | 1 | 0 | 0 |
| 3 | 1 | 2 | 2 | 256 | 4 | 0 | 0 |
| 3 | 1 | 4 | 4 | 1,280 | 4 | 0 | 0 |
| 4 | 1 | 6 | 2 | 64 | 8 | 14 | 0 |
| 4 | 1 | 16 | 8 | 32 | 8 | 4 | 0 |
| 4 | 1 | 48 | 8 | 32 | 8 | 26 | 0 |
| 4 | 2 | 16 | 8 | 64 | 16 | 4 | 8 |
| 4 | 2 | 48 | 8 | 64 | 16 | 18 | 40 |

The mixed images have order two or four, hence are abelian and
centralize $P$. All gains occur in the elementary classes.
The [full breakdown](ranks.tsv) separates rank and involution type.

| Displacement rank | Targets | Direct | New | Permanent misses |
|---:|---:|---:|---:|---:|
| 0 | 2,816 | 2,816 | 0 | 0 |
| 1 | 21,760 | 0 | 0 | 21,760 |
| 2 | 107,520 | 6,400 | 3,264 | 97,856 |
| 3 | 179,200 | 0 | 0 | 179,200 |
| 4 | 114,688 | 1,024 | 3,072 | 110,592 |
| Total | 425,984 | 10,240 | 6,336 | 409,408 |

Congruence preserves rank. Direct squares have even rank by the
alternating form $d(x,Py)$ in #8004. The 3,136 isometric conjugates
of $F^4$ from [#8000](https://github.com/isogeny-labs/crypto/blob/3adfb582027ede1bc29d508231f86ce651b3ee34/research/genus4_quartic_conjugacy_20261212/README.md) occur exactly
in the orbits of target word zero. The replay checks this equivalence
row by row. These all have rank one and remain misses.
The original 114,688 root orbits of #7996 count roots of direct
squares. We count them once, even when several new targets can
be moved to the same square.

## A point conjugator and a forbidden swap

Fix `E001`, cross code `8124`, class `4` and pairing `088110`.
The [original coordinates](https://github.com/isogeny-labs/crypto/blob/43040f7d74cd934a6c050abdfe2829728da57c9a/research/genus4_kernel_orbits_20261212/README.md) and
[matching](base/prior/baseline/source/prior/fixtures/matching.tsv)
give the following isometry. The columns name the five generators
in the trace chart and their corresponding points in the dual chart.

| Point system | $X$ | $Y$ | $Z$ | $R$ | $S$ |
|:---|:---|:---|:---|:---|:---|
| Trace input | `1157` | `0426` | `4e4e` | `020a` | `aaaa` |
| Trace under $g$ | `1157` | `0426` | `e4e4` | `20a0` | `aaaa` |
| Dual input | `001d` | `00a4` | `00a3` | `006c` | `008c` |
| Dual under $g$ | `001d` | `00a4` | `00b7` | `00f4` | `008c` |

The columns on $V$ are `01 02 0c 08` in the quotient basis
$X,Y,Z,S$. This map sends $Z$ to $Z+S$. It does not commute with
$P$ since $PX=X+Z$. The rank-two orbit splits into two centralizer
orbits. The two direct squares are `08008802` and `08008a0a`.
The other two are `0808a802` and `0808aa0a`.

For $A$ with word `0808a802`, $gAg^{-1}$ has word `08008802`
and the [constructed correction](base/construct.rs) is `88008820`.
On $Y$, $gA(Y)$ equals the square applied to $g(Y)$. The same
$g$ takes the rank-four `02082080` to `020a20a0` with correction
`22a20082`. The [sample](sample.tsv) gives both point systems.
Every reported conjugacy is checked on all 256 points of both.

![The conjugacy equation on Y](reports/run-20261212T1357Z/points.svg)

Rank two also occurs for `00000208`, a singleton miss, and
`00082002`, a miss in a two-member orbit. Swapping $X$ and $Z$
would take the latter to the direct square `0000020a`. This
swap preserves parity and the polarization of $q$, yet
$q(X)=0$ and $q(Z)=2$. Hence it has no isometric lift.
The [controls](controls.rs) also exhibit a mixed map fixing $W$
pointwise that changes $\lambda$ and a parity-preserving map that
fails to stabilize $W$.

## Offline replay and data

Use stable Rust and the [pinned Lean version](lean-toolchain) on PATH.
Run these commands from this directory. No sibling checkout or network
access is required.

~~~sh
sh replay.sh
sh check-lean.sh
sh replay.sh moves E001 8124 4 0808a802
sh replay.sh orbits E001 8124 4 08008802
sh replay.sh actions E001 8124 4
sh replay.sh moves > moves.tsv
~~~

The [driver](main.rs) reconstructs the classes from the 19
[pinned inputs](inputs.sha256) of [#8004](https://github.com/isogeny-labs/crypto/blob/b9496bd53a50214e0c5e6116caf783dcb6c7b30b/research/genus4_square_criterion_20261212/README.md).
The [script](replay.sh) runs eleven controls, then compares five earlier
digests and [three new ones](details.sha256) and checks
the four compact tables byte for byte. Previous digests enter
only after the outputs have been written.

* `actions` has 15,232 rows. Each gives the binary columns,
  the norm values in vector order, the group sizes, a lift on $Q$
  and its point images. Values 0 through 3 store $q$ on $W$.
  Values 4 and 5 mark the complement and give $4+\lambda$.
  Binary columns use dense bit masks. The mixed $Q$ chart uses
  generators with masks 1, 4 and 8 and a two-bit long coordinate.
* `orbits` has 117,376 rows with the least word, size, hit count,
  least hit and centralizer counts. [Orbit shapes](shapes.tsv)
  aggregate these by involution type and rank. [Orders](orders.tsv)
  give the class multiplicities and gains.
* `moves` has 425,984 rows. Each gives the full and centralizer
  representatives and the number of passing conjugates of $P$.
  Reachable rows give the least square in the orbit, a quadratic
  correction for that destination, and a forward conjugator on
  the binary and point coordinates. Dashes denote missing witnesses.
* The first three selector fields are subgroup ID, cross code and
  class. A fourth field selects a target in `moves`, a least word
  in `orbits`, a root in `roots` or a target in `decisions`,
  `targets` and `records`. Prior digests cover the
  [targets and roots](base/prior/baseline/details.sha256),
  [conjugacy records](base/prior/details.sha256) and
  [decisions and identity roots](base/details.sha256).
* [Lean](Transport.lean) checks transport of both tests, the
  centralizer consequence, polarization and diagonal arithmetic,
  composition through a representative and the final sums.
  See the [fresh log](lean-output.txt). The lifting argument above
  uses the finite pairing structure. Rust checks the enumeration
  and the single centralizer orbit assertion.

This concerns only the two fixed finite kernels. There is no
discrete-log solving or inference about ambient varieties.
The research KB executable was unavailable. Primary sources
are linked above.

[Protocol](https://github.com/isogeny-labs/crypto/commit/d2283d8ae23545ddc13c0f840c2475a3ce33dac3) ·
[Code and tables](https://github.com/isogeny-labs/crypto/commit/45a70c9308f40246487bcd1e51b2c984c2bb16fb) ·
[Editable report](reports/run-20261212T1357Z/report.typ).
Run rh1-bb1cde3ab7a93208 used rustc 1.100.1 and Lean 4.35.0
on shared Linux.
