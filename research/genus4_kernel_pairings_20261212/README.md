# Two isomorphic F11 kernels without a perfect symmetric pairing

12 December 2026 · [PR #7956](https://github.com/isogeny-labs/crypto/pull/7956) · [Two-page report](reports/run-20261212T0902Z/report.pdf) · [All 256 matches](matching.tsv) · [Protocol](PROTOCOL.md) · [Results](results.txt)

**The two kernels are isomorphic as Frobenius modules.** There are
512 equivariant isomorphisms among 1,024 equivariant homomorphisms.
Each isomorphism gives a perfect pairing into the fourth roots of
unity. None gives a symmetric, skew-symmetric or alternating pairing.
An obstruction on two generators explains why. These statements
concern the finite kernels of the fixed F11 genus four carrier
in [#7952](https://github.com/isogeny-labs/crypto/blob/43040f7d74cd934a6c050abdfe2829728da57c9a/research/genus4_kernel_orbits_20261212/README.md). They imply no
identification of the ambient abelian varieties. [pcc:unverified]

## An explicit answer

Let $G$ be the geometric kernel of the trace and $H$ the geometric
kernel of the dual. Use the ordered bases of #7952 to write both as

$$
M=(\mathbf Z/4)^3\oplus(\mathbf Z/2)^2.
$$

In every formula reduce the first three outputs modulo four and
the last two modulo two. One identification and its inverse are

$$
\begin{aligned}
\phi(a,b,c,d,e)&=(c-b+2e,\ b,\ a+2b+2d,\ b+e,\ d),\\
\phi^{-1}(p,q,r,s,t)&=(r+2q+2t,\ q,\ p+q+2(s+q),\ t,\ s+q).
\end{aligned}
$$

The inverse uses $2(s+q)$ in the third coordinate. Either lift
of $s+q\bmod 2$ gives the same value modulo four. Substitution
gives the identity in both orders. These maps respect addition.
[Lean](Identification.lean) checks these facts and equivariance
against the formulas below.

![A commuting square on two degree-eight points from the original tables](reports/run-20261212T0902Z/square.svg)

The diagram uses the hexadecimal point IDs in the two original
tables. The five-coordinate codes are listed separately. For example tuple 1157 is
the first basis element of $G$. It maps to class 001d. Applying
Frobenius before or after the identification gives class 0014.

## The Frobenius modules and their pairing

Write $F_G,F_H$ for arithmetic Frobenius. On the trace side,

$$
F_G(a,b,c,d,e)=(a+2d,\ b+a,\ c+b,\ d,\ e+c).
$$

On the dual side $F_H(p,q,r,s,t)=(p',q',r',s',t')$ is obtained by

$$
t'=t,\qquad r'=-r-2t,\qquad q'=-q-r',\qquad
p'=-p-q',\qquad s'=s+p'.
$$

The fixed perfect pairing $G\times H\to\mu_4$ has exponent

$$
L((a,b,c,d,e),(p,q,r,s,t))=ap+bq+cr+2ds+2et\pmod4
$$

relative to a primitive fourth root. It is nondegenerate by testing
the five coordinate vectors. Frobenius on the values raises roots
to power 11. Thus $L(F_Gx,F_Hh)=-L(x,h)$. This identity determines
the dual action uniquely. The sign matters for order-four values.

An additive map $f:G\to H$ induces the exponent
$B_f(x,y)=L(x,f(y))$. This correspondence is bijective between
homomorphisms and bilinear forms with these coefficients because
$H$ identifies with the full character group. In particular
$F_H f=f F_G$ is equivalent to $B_f(F_Gx,F_Gy)=-B_f(x,y)$.
Perfection is equivalent to bijectivity of $f$. These equivalences
apply also to pairings on $H$ by transporting along $\phi$.
The calculations use the full Galois action since Frobenius
generates the finite action over the finite base field.

## A complete criterion

Use $X,Y,Z,R,S$ for the five coordinate vectors in $G$ and let
$N=F_G-1$, $D=F_H-1$. The trace action gives

$$
NX=Y,\quad NY=Z,\quad NZ=S,\quad NR=2X,\quad NS=0.
$$

Hence an equivariant map is determined by $v=f(X)=(p,q,r,s,t)$
and $w=f(R)$. Its columns must be

$$
(v,\ Dv,\ D^2v,\ w,\ D^3v).
$$

Expanding the dual action gives

$$
\begin{aligned}
Dv &=(-2p+q-r-2t,\ -2q+r+2t,\ -2r-2t,\ p+q+r,\ 0),\\
D^2v &=(r,\ 2t,\ 0,\ q,\ 0),\\
D^3v &=(2r+2t,\ 0,\ 0,\ r,\ 0).
\end{aligned}
$$

In particular $2D^3v=D^4v=0$. The remaining conditions on $w$
are $2w=0$ and $Dw=2v$. Write $w=(2\alpha,2b,2c,\beta,e)$ with
all parameters binary. Then $Dw=(2(b+c+e),2(c+e),2e,0,0)$.
Solving successively for $e,c,b$ gives exactly

$$
w=(2\alpha,\ 2(p+q),\ 2(q+r),\ \beta,\ r\bmod2),
\qquad \alpha,\beta\in\mathbf F_2.
$$

Conversely these columns respect the orders of all five generators
and commute with the displayed action on each. Every choice therefore
defines a map, and the first and fourth columns distinguish choices.
This gives $256\cdot4=1024$ maps out of $256\cdot32=8192$ candidate
generator pairs. [The native scan](classification.rs) obtains the
same set by testing commutation and orders before testing the formula.

### Invertibility requires exactly one parity test

**The map is bijective if and only if $r$ is odd.** If $r$ is
even, $f(2Z)=2D^2v=(2r,0,0,0,0)=0$ although $2Z\ne0$.

If $r$ is odd, test the restriction to $G[2]$. A kernel element
killed by two has coordinates $(2i,2j,2k,h,l)$. The last coordinate
of its image forces $h=0$. The fourth now forces $l=0$. Reading
coordinates three, two and one successively gives $i=j=k=0$,
since each remaining pivot is $r$ modulo two. Any nonzero kernel
would contain an element of order two. This gives injectivity,
and equal finite orders give bijectivity. Exactly half of the
1,024 choices have odd $r$.

The example $\phi$ has $v=(0,0,1,0,0)$ and $\alpha=\beta=0$.
Its first column is a unit in the third coordinate.

## Why symmetry is impossible for a perfect pairing

Look at a single pair of entries. The column formulas give

$$
B_f(X,Y)=q-r-2p-2t,\qquad B_f(Y,X)=q.
$$

If the entries are equal or opposite modulo four, they agree modulo
two. This forces $r$ even. Thus $2Z$ maps to zero. For the explicit
identification these entries are 3 and 0. The
[Lean obstruction](Identification.lean) uses just additivity,
equivariance and injectivity to exclude both equalities for any
identification.

A pairing is alternating when its exponent vanishes on the diagonal.
Expanding $B_f(x+y,x+y)$ then gives skew symmetry. The converse
can fail modulo four since a diagonal value of 2 equals its negative.
Consequently no perfect alternating pairing exists either.

### Count the degenerate cases

With rows and columns in the order $X,Y,Z,R,S$, the exponent matrix is

$$
\begin{pmatrix}
p & q-r-2p-2t & r & 2\alpha & 2r+2t\\
q & r-2q+2t & 2t & 2(p+q) & 0\\
r & -2r-2t & 0 & 2(q+r) & 0\\
2s & 2(p+q+r) & 2q & 2\beta & 2r\\
2t & 0 & 0 & 2r & 0
\end{pmatrix}\pmod4.
$$

Comparing transposed entries gives the following complete tests.
Each row uses all 1,024 maps as its denominator.

| Condition | Exact parameter constraints | Count | Perfect |
|---|---|---:|---:|
| Symmetric | $\alpha=s$, $r=2(p+t)\bmod4$ | 128 | 0 |
| Skew-symmetric | $\alpha=s$, $p$ even, $r=2(q+t)\bmod4$ | 64 | 0 |
| Alternating | Skew-symmetric, $p=0$, $\beta=0$ | 16 | 0 |

For symmetry one binary parameter and the four-way choice of $r$
are fixed. Skew symmetry also restricts $p$ to two possibilities.
Under skew symmetry the second diagonal entry already vanishes,
so alternation further fixes $p$ and $\beta$. These are overlapping
sets. For example $p=2$ with all other free parameters zero is skew
with a nonzero diagonal. The [native controls](controls.rs) exercise
this case.

![Overlapping symmetry tests and counts of perfect forms](reports/run-20261212T0902Z/forms.svg)

## Check against the original points

The [trace](fixtures/trace.tsv) and [dual](fixtures/dual.tsv)
fixtures are the unchanged data of [PR #7952](https://github.com/isogeny-labs/crypto/pull/7952),
commit 43040f7d74cd934a6c050abdfe2829728da57c9a. Their
[SHA-256 digests](fixtures.sha256) are checked before compiling.
The [coordinate check](records.rs) reads 256 actual elliptic tuples
and 256 reduced Mumford classes.

* Over $K=\mathbf F_{11}[z]/(z^4+4z^3+1)$, the symbol 14 represents
  $3+z$. Use $K[w]/(w^2-14)$ and the original base-11 packing.
  [The field code](field.rs) checks the tower. Every point satisfies
  its curve equation or reduced-pair condition.
* Frobenius raises coordinates to the eleventh power and shifts the
  four elliptic factors. It acts coefficientwise on reduced pairs.
  The replay checks both permutations, doubles, orders, orbit minima
  and return times against the two fixtures.
* [Elliptic addition](elliptic.rs) and [Cantor addition](jacobian.rs)
  check 1,280 generator edges per group. A further 1,280 additions
  use the transported generators on the dual. All 256 matched rows
  commute with Frobenius, and the inverse recovers every source.
* For every pair of records the exponent from the trace tuple ID
  and the dual lift is the signed sum of four two-coordinate
  determinants modulo four. Digit $i$ of each word encodes $a_i+4b_i$
  with $a_i,b_i$ modulo four. Factor $i$ contributes
  $(-1)^i(a_i b'_i-b_i a'_i)$. The alternating sign comes from
  conjugating the primitive fourth root. All 65,536 values agree
  with $L$. See the [derivation in #7952](https://github.com/isogeny-labs/crypto/blob/43040f7d74cd934a6c050abdfe2829728da57c9a/research/genus4_kernel_orbits_20261212/README.md).

The [full matching](matching.tsv) lists both hexadecimal IDs, the
two codes, order, minimal extension degree and both successor IDs.
Each code packs $a+4b+16c+64d+128e$ in the relevant coordinates.
For this particular $\phi$ the rational rows give

| Trace ID | Elliptic first coordinate | Dual ID | Mumford pair |
|---|---|---|---|
| 0000 | $O$ | 0000 | [1]/[] |
| 8888 | (5394,0) | 0011 | [3,1]/[] |
| aaaa | (11930,0) | 008c | [2,9,10,2,1]/[] |
| 2222 | (2990,0) | 0085 | [6,8,7,9,1]/[] |

In particular the unique nonzero rational geometric double on each
side corresponds to the other, as predicted by [#7945](https://github.com/isogeny-labs/crypto/blob/441926f4eee0a7f4c52243be99cb59902e6d646d/research/genus4_geometric_kernel_20261212/README.md).

## Reproduce and audit

Run in this directory with stable Rust, a POSIX shell, sha256sum,
mktemp and diff. The second command uses the pinned Lean 4.35.0
distribution and its bundled leanchecker. Neither command needs
the network or a previous checkout.

~~~sh
sh replay.sh
sh check-lean.sh
~~~

[The native replay](replay.sh) uses overflow checks and compares
[results.txt](results.txt) and [matching.tsv](matching.tsv) byte
for byte. The [eight controls](controls.rs) include an identity
map that fails equivariance, a carry across moduli, an incorrect
inverse, a wrong generator relation, a lost order-two point, a
skew form with nonzero diagonal, an omitted twist and a changed lift.

### Proof map

[Identification.lean](Identification.lean) imports only Init. See
the [fresh replay and axiom reports](lean-output.txt) and
[toolchain pin](lean-toolchain). The listed results depend on
propositional extensionality and quotient soundness. The explicit
coordinates and actions are the interface between the algebraic proof
and the earlier geometric calculation.

| Identification declaration | Scope |
|---|---|
| inverse, additive, equivariant | The two formulas are mutual inverses, and the forward map preserves addition and intertwines the two actions. |
| columnRelations, secondGenerator | The second and third powers of the target difference operator, last-column constraints and exact order-two generator condition on the mixed residues. |
| cancel, obstruction | Difference cancels addition. Given the first two column relations, equality or opposition of the selected exponents forces the third column to be killed by two. |
| noSymmetricOrSkew | Every injective additive intertwiner fails both entry tests. |
| alternatingImpliesSkew | For any bilinear exponent, a zero diagonal implies skew symmetry. |

The sufficiency argument for odd $r$, counts of parameters, geometric
input and coordinate checks are in the written argument and Rust.
They are outside this Lean formalization. The toolchain follows
[crypto-lean at 74f8e913](https://github.com/aburan28/crypto-lean/blob/74f8e91395ec7dddc457f858b7aca9b34fe1a7a4/lean-toolchain)
without importing its library.

## Sources and limits

[The rational calculation](https://github.com/isogeny-labs/crypto/blob/446120acb3d5e94f7150c0044a64b81b12e674f5/research/genus4_full_trace_20261212/README.md),
[the geometric kernel calculation](https://github.com/isogeny-labs/crypto/blob/441926f4eee0a7f4c52243be99cb59902e6d646d/research/genus4_geometric_kernel_20261212/README.md)
and [the orbit calculation](https://github.com/isogeny-labs/crypto/blob/43040f7d74cd934a6c050abdfe2829728da57c9a/research/genus4_kernel_orbits_20261212/README.md)
supply the fixed example and the arithmetic adapted here.
[Cantor](https://doi.org/10.1090/S0025-5718-1987-0866101-0)
describes the underlying Jacobian arithmetic. The photographed
[Proposition 4](https://doi.org/10.1007/978-3-642-55220-5_3)
concerns faithful translation actions on a projective line.
Here the action is Frobenius on two finite kernels.

[Protocol](https://github.com/isogeny-labs/crypto/commit/87ce1d26cfe2916e3ea30b0531cf91461841e477) ·
[Source and output](https://github.com/isogeny-labs/crypto/commit/bf32c5d0b9a314e62eb3d0375f0b60172a290731) ·
[Editable report](reports/run-20261212T0902Z/report.typ).
Run rh1-bb1cde3ab7a93208 used rustc 1.100.1 and Lean 4.35.0 on shared
Linux. The research KB executable was unavailable. Comparisons use
the linked sources. There is no timing, novelty, discrete-log or
general density claim.
