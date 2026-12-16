# Seven quartic isometry classes become five over degree eight

12 December 2026 · [PR #7965](https://github.com/isogeny-labs/crypto/pull/7965) · [Two-page report](reports/run-20261212T0957Z/report.pdf) · [Orbit table](orbits.tsv) · [Isometries and inverses](extension.tsv) · [Protocol](PROTOCOL.md)

The 65,536 perfect symmetric pairings in degree four give **seven
isometry classes**. The 458,752 pairings in degree eight give **five**.
Every degree-eight class has a quartic representative. In the fixed
coordinates, exactly one seventh of the forms in each larger class
descend to degree four. [pcc:unverified]

The two pairs of quartic classes that become isometric are A01 with
A10 and A11 with A20. The coordinate swap of [#7960](https://github.com/isogeny-labs/crypto/blob/435e74764e52d61adf7067c35e3c7a3846da0b10/research/genus4_pairing_descent_20261212/README.md)
represents the quartic class N. Over degree eight it is isometric to
the diagonal form, which represents N there.

![Quartic classes, their images in degree eight and the number of forms in each class](reports/run-20261212T0957Z/extension.svg)

## Representatives and stabilizers

A row string lists the five rows of a symmetric exponent matrix modulo
four, separated by slashes. For instance, the first row 00100 pairs
the first generator with the third. All counts apply to either kernel
individually. The stabilizer is the group of self-isometries over
the indicated field.

| Degree | Class | Representative | Orbit size | Stabilizer order | Class over degree 8 |
|---:|---|---|---:|---:|---|
| 4 | N | `00100/01000/10000/00020/00002` | 49,152 | 2,048 | N |
| 4 | A00 | `20100/03000/10200/00002/00020` | 2,048 | 49,152 | A0 |
| 4 | A01 | `00100/01000/10200/00002/00020` | 2,048 | 49,152 | A1 |
| 4 | A10 | `00100/01000/10000/00002/00020` | 4,096 | 24,576 | A1 |
| 4 | A11 | `20100/03000/10000/00002/00020` | 4,096 | 24,576 | A2 |
| 4 | A20 | `00100/03000/10200/00002/00020` | 2,048 | 49,152 | A2 |
| 4 | A21 | `20100/01000/10200/00002/00020` | 2,048 | 49,152 | A3 |
| 8 | N | `10000/01000/00100/00020/00002` | 344,064 | 6,144 | N |
| 8 | A0 | `10000/01000/00100/00002/00020` | 14,336 | 147,456 | A0 |
| 8 | A1 | `30000/01000/00100/00002/00020` | 43,008 | 49,152 | A1 |
| 8 | A2 | `30000/03000/00100/00002/00020` | 43,008 | 49,152 | A2 |
| 8 | A3 | `30000/03000/00300/00002/00020` | 14,336 | 147,456 | A3 |

The letter describes the induced binary form on the two-dimensional
quotient of order-two points by doubles. N means nonalternating and
A means alternating on that quotient. All the original pairings
in this study are symmetric and perfect. In A classes the digits
count vectors of norm 3 as explained below. In degree four the two
digits refer to a pair and a single vector. In degree eight only
the sum matters.

## The action and the two groups

Use the trace coordinates of [#7952](https://github.com/isogeny-labs/crypto/blob/43040f7d74cd934a6c050abdfe2829728da57c9a/research/genus4_kernel_orbits_20261212/README.md).
The equivariant isomorphism from [#7956](https://github.com/isogeny-labs/crypto/blob/6ed2b99989da7eeb808c92d5b55d06e516fc900a/research/genus4_kernel_pairings_20261212/README.md)
transports the entire classification to the dual kernel by pullback
and conjugates the two automorphism groups. The basis $X,Y,Z,R,S$
identifies the trace kernel with

$$
M=(\mathbf Z/4)^3\oplus(\mathbf Z/2)^2.
$$

A pairing is written $\zeta^{x^t P y}$ using a fixed primitive fourth
root $\zeta$. In both extensions Frobenius acts trivially on the
values because $11^4$ and $11^8$ are 1 modulo four. Isometries fix
the values. For columns $x,y$, a change of basis $T$ gives $T^t P T$.
Use the full geometric group with its field action throughout.

Write the exponent matrix and a change of basis as

$$
P=\begin{pmatrix}A&2U\\2U^t&2V\end{pmatrix},
\qquad
T=\begin{pmatrix}L&2B\\C&D\end{pmatrix}.
$$

Here $A,L$ are three by three over $\mathbf Z/4$. The other blocks
are binary, and $A,V$ are symmetric. The upper right block of $T$
must be even since $R,S$ have order two. Evaluate the last two
coordinates of a map modulo two. Put $H=\bar A$ and $K=\bar L$
for the reductions modulo two.

On $M[2]$, write an input as $(2x,y)$ in binary coordinates.
The right radical equations are $Hx+Uy=0$ and $Vy=0$. Every
nonzero subgroup contains a nonzero point of order two. Therefore
perfection is equivalent to invertibility of $H,V$. The same argument
for the map $T$ gives invertibility precisely when $K,D$ are invertible.

### Frobenius and the binary blocks

On these coordinates $F^8=I$ and $F^4=I+2E_{31}$, where $E_{31}$
sends $X$ to $Z$ and kills the other generators. This follows from
the [power formulas](https://github.com/isogeny-labs/crypto/blob/435e74764e52d61adf7067c35e3c7a3846da0b10/research/genus4_pairing_descent_20261212/Descent.lean). Thus in
degree eight all automorphisms are allowed. In degree four the following two conditions apply.

* Expanding $(F^4)^t P F^4=P$ gives $H_{23}=H_{33}=0$.
  Perfection implies $H_{13}=H_{22}=1$. The first and second
  entries of the first row are free.
* Commutation of $T$ with $F^4$ reduces to $K E_{31}=E_{31} K$
  on the three-dimensional quotient. The last column of $K$
  must be $(0,0,1)^t$ and its first row $(1,0,0)$. Invertibility
  fixes the middle diagonal to 1. Thus $K$ is lower unitriangular,
  with three free bits. The rectangular blocks are unrestricted.

The homomorphism $T\mapsto(K,D)$ is surjective onto the indicated
binary groups. Its kernel consists of 21 independent binary choices
of entries, nine for $L=I+2W$ and six for each of $B,C$.
The orders of the two groups are consequently

$$
|G_4|=8\cdot6\cdot2^{21}=100663296,\qquad
|G_8|=168\cdot6\cdot2^{21}=2113929216.
$$

Here $168=7\cdot6\cdot4$ counts ordered binary bases in dimension
three and $6=3\cdot2$ in dimension two.

### Why the generators suffice

The [native traversal](group.rs) uses the following elementary maps.
Indices in this explanation start at one.

1. Include $I+2E_{ij}$ with $1\le i\le3$ and $1\le j\le5$.
   These give all nine lifts and all six upper shears.
2. Include $I+E_{ij}$ for $i=4,5$ and $j\ne i$.
   These give the six lower shears and both elementary changes of
   basis on the last two coordinates.
3. Among the first three coordinates include the three strictly
   lower transvections in degree four, or all six off-diagonal
   transvections in degree eight.

The binary projections generate by elimination, including swaps as
products of three row additions. The kernel is generated because
each of its elements factors as

$$
\begin{pmatrix}I&0\\ C&I\end{pmatrix}
\begin{pmatrix}I+2W&0\\0&I\end{pmatrix}
\begin{pmatrix}I&2B\\0&I\end{pmatrix}.
$$

All extra products vanish in the relevant row modulus. Each factor
is a product of its elementary entries. This gives the full groups
with 26 and 29 generators, respectively. The code also closes the
projections and obtains 48 and 1,008 elements.

## A classification independent of the orbit search

### Reducing the form

There are two intrinsic binary spaces. The pairing modulo two on
$M/M[2]$ gives $H$. Restricting the exponent to $M[2]$ and dividing
its even values by two gives $V$ on $M[2]/2M$. The mixed block
does not affect either. The invertible symmetric matrices $V$ consist
of a single alternating matrix with off-diagonal ones and three
nonalternating matrices. The latter are congruent to $I_2$.
Indeed a unit vector and the nonzero vector in its orthogonal line
form an orthonormal basis.

The following reductions use changes of basis in both groups.

* An upper shear fixes $A,V$ and changes $U$ to $U+HB$.
  Choosing $B=H^{-1}U$ clears the mixed block.
* A lift $I+2W$ in the upper block changes $A$ by
  $2(W^tH+HW)$, leaving the diagonal fixed. Since $H$ is invertible,
  $HW$ can have any prescribed upper triangle. This controls the
  three high off-diagonal bits independently.
* Starting with $U=0$, a lower shear changes $A$ by $2C^tVC$.
  Clear the new mixed block with an upper shear. When $V$ is
  nonalternating, each column of $C$ can independently have norm
  zero or one, so all three high diagonal bits can be changed.
  This explains the single N class once $H$ has been normalized.

### A canonical set of three vectors

In degree eight, the 28 invertible symmetric binary matrices $H$
form one orbit. To count them, write the upper entries in row order
as $a,b,c,u,e,f$. Then

$$
\det H=auf+ae+uc+fb.
$$

Each of the seven nonzero diagonals gives four invertible choices
of the off-diagonal bits. For $H=I_3$ the four unit vectors are
the three coordinate vectors and $(1,1,1)$. The latter is the
unique characteristic vector $w$, defined by
$H(w,x)=H(x,x)$ for all $x$. Hence its orthogonal group permutes
the other three vectors and is exactly $S_3$. Its orbit has
$168/6=28$ members, exhausting the list. Thus for any such $H$
the three noncharacteristic unit vectors are an intrinsic unordered
orthonormal basis.

In degree four the four possibilities are

$$
H=\begin{pmatrix}a&b&1\\b&1&0\\1&0&0\end{pmatrix}.
$$

Replacing $X$ by $X+pY+qZ$ and $Y$ by $Y+rZ$ changes
$(a,b)$ to $(a+p,b+p+r)$. This gives a single orbit with
two-element stabilizer. The vector $Z$ is fixed and is a nonzero
isotropic vector. In the intrinsic basis it is the sum of exactly
two basis vectors. Thus two vectors form a distinguished pair,
and the third is the unique one orthogonal to $Z$.
The nontrivial stabilizer exchanges the pair. For $a=b=0$
the pair is $X+Y,X+Y+Z$ and the singleton is $Y+Z$.
The change $X\mapsto X+Z$ exchanges those two vectors.

### The signs and the field extension

Suppose $V$ is alternating. The norm $q(\bar x)=x^t P x\bmod4$
is then well defined on $M/M[2]$. Adding $t\in M[2]$ changes
the exponent by $2x^t P t+t^t P t=0$. Each intrinsic basis vector
has norm 1 or 3. Assign a minus sign when the norm is 3.

These three signs give all the remaining information. After aligning
the binary blocks, the difference of two norms is twice a binary
linear function, since the cross terms agree modulo four.
Equality on a basis therefore forces equality on the whole quotient.
In coordinates this fixes the high diagonal bits. Conversely the
three bits give every possible choice of signs. The lifts above
adjust all remaining off-diagonal bits. Thus the orbit of the signs
under the binary stabilizer is a complete invariant.

* In degree four write A followed by $r,s$. Count $r$ minus signs
  among the pair and $s$ on the singleton. There are $3\cdot2=6$
  choices. Together with N this gives seven classes.
* Over degree eight the three vectors can be permuted arbitrarily.
  Only $k=r+s$ remains. There are four A classes and N.

This also explains why every larger class has a quartic model.
The two distinctions lost under extension are precisely which
vector has the exceptional sign when the total is one or two.

## Deriving the sizes

Fix $H,V$ and a sign assignment in the alternating case. There are
64 mixed blocks and eight choices of high off-diagonal bits.
The diagonal lifts are determined by the signs. Multiplying by the
number of allowed $H$ gives units of $4\cdot64\cdot8=2048$
and $28\cdot64\cdot8=14336$ forms respectively.

In the quartic A class with digits $r,s$ multiply its unit by
$\binom{2}{r}$. In degree eight multiply by $\binom{3}{k}$.
For N multiply by $3\cdot8$ for the three binary forms $V$ and
eight free diagonal lifts. The two totals are consequently

$$
\begin{aligned}
49152+4\cdot2048+2\cdot4096 &= 65536,\\
344064+2\cdot14336+2\cdot43008 &= 458752.
\end{aligned}
$$

Divide the relevant group order by each orbit size to recover
the stabilizer orders in the table. For each degree-eight class
the sign choices and lower block choices are the same when all
its quartic preimages are combined. The fraction of fixed
representatives is therefore $4/28=1/7$ in every case.
A class can admit a model over a smaller field even when an
individual matrix fails the field test.

## Explicit maps

For the swap form $P$ and the diagonal form $Q$ from #7960,
one isometry satisfies $P=T^t Q T$ with

$$
T=\begin{pmatrix}
3&1&1&2&0\\0&1&1&0&0\\1&3&0&0&0\\1&1&1&1&0\\0&0&0&0&1
\end{pmatrix},
\qquad
T^{-1}=\begin{pmatrix}
1&1&0&2&0\\1&1&3&2&0\\3&0&1&2&0\\1&0&0&1&0\\0&0&0&0&1
\end{pmatrix}.
$$

This map does not commute with $F^4$. In fact $Q$ fails the
quartic field condition. For the two pairs of quartic classes
the following matrices also satisfy $P=T^t Q T$, with the source
on the left and the target on the right.

$$
\begin{aligned}
\mathrm{A01}\to\mathrm{A10}\quad
T&=\begin{pmatrix}0&0&1\\0&1&2\\1&2&1\end{pmatrix}\oplus I_2,\\
\mathrm{A11}\to\mathrm{A20}\quad
T&=\begin{pmatrix}0&2&3\\2&3&2\\3&2&2\end{pmatrix}\oplus I_2.
\end{aligned}
$$

[All nine certificates](extension.tsv) give the seven maps to
degree-eight representatives and both direct identifications,
each with its inverse. The final column tests commutation with
quartic Frobenius. For a given pair of quartic classes the
invariants above exclude every possible quartic isometry between
distinct labels.

## Replay or look up a form

Use stable Rust, a POSIX shell, sha256sum, mktemp and diff.
The Lean check uses the pinned Lean 4.35.0 and its bundled leanchecker.
All commands run offline in this directory.

~~~sh
sh replay.sh
sh replay.sh 8 140110
sh check-lean.sh
~~~

The optional arguments are the degree (4 or 8) and the hexadecimal
code of a form. Use [the code column](orbits.tsv) for examples.
To encode another matrix, read the upper triangle in row order,
least significant bits first. Give each entry in the first three
columns two bits. For the remaining entries store the even value
divided by two in one bit. This is the [original 21-bit encoding](https://github.com/isogeny-labs/crypto/blob/435e74764e52d61adf7067c35e3c7a3846da0b10/research/genus4_pairing_descent_20261212/forms.rs).
The lookup prints the class, $T$ and its inverse for the input
$P=T^t P_{\mathrm{rep}} T$. For instance 140110 is the swap
and 144101 is the diagonal. A lookup of 144101 in degree four is
rejected.

### What is checked

* [The native replay](replay.sh) checks the digest of the
  [pinned totals](fixtures/degree-counts.txt) from [#7960](https://github.com/isogeny-labs/crypto/blob/435e74764e52d61adf7067c35e3c7a3846da0b10/research/genus4_pairing_descent_20261212/results.txt).
  It compares [the summary](results.txt) and both output tables
  byte for byte. There are no external Rust crates.
* [The traversal](main.rs) starts at each displayed representative
  and explores every generator edge. Each step is invertible
  on a finite set, so forward edges suffice. It rejects overlaps
  and stores a change of basis for every visited code. Direct
  [matrix multiplication](matrix.rs) checks each accumulated map,
  the field restriction and its pullback. The [norm test](classes.rs)
  agrees at every point. An independent pass over all $2^{21}$
  symmetric matrices checks membership in both partitions, both
  totals and the extension label for every quartic form.
* [Ten controls](controls.rs) include a map that violates the mixed
  orders, a noncommuting permutation, a lost diagonal term, a
  degenerate neighbor, an isometry used backwards and a pair
  indistinguishable by the total number of signs in degree four.
* [Lean](Isometry.lean) checks the domains of the examples, the
  nine concrete certificates in both directions, the centralizer
  equations for an invertible binary block and the orbit and
  stabilizer arithmetic. The [fresh replay](lean-output.txt)
  lists all twelve declarations. Only the binary centralizer
  declaration uses propositional extensionality. The general
  reduction and exhaustiveness argument are given above and
  checked computationally by the native scan.

## Scope and sources

This calculation uses the [kernel coordinates](https://github.com/isogeny-labs/crypto/blob/43040f7d74cd934a6c050abdfe2829728da57c9a/research/genus4_kernel_orbits_20261212/README.md),
the [equivariant identification](https://github.com/isogeny-labs/crypto/blob/6ed2b99989da7eeb808c92d5b55d06e516fc900a/research/genus4_kernel_pairings_20261212/README.md)
and the [descent conditions](https://github.com/isogeny-labs/crypto/blob/435e74764e52d61adf7067c35e3c7a3846da0b10/research/genus4_pairing_descent_20261212/README.md)
of this fixed genus four example over $\mathbf F_{11}$. It classifies
pairings on the finite kernels only. It makes no inference about
an isomorphism of ambient varieties and involves no discrete-log
solving. The research KB executable was unavailable, so the comparison
uses the pinned sources. No timing or novelty claim is made.

[Protocol commit](https://github.com/isogeny-labs/crypto/commit/ef0632f9f894611988adea47ef5750cf25640029) ·
[Code and certificates](https://github.com/isogeny-labs/crypto/commit/5b77aa052d025c9e57b4308a46de804441bebba7) ·
[Editable report](reports/run-20261212T0957Z/report.typ).
Run rh1-bb1cde3ab7a93208 used rustc 1.100.1 and Lean 4.35.0 on
shared Linux.
