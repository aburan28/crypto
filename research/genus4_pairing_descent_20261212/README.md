# Perfect symmetric pairings first appear in degree four

12 December 2026 · [PR #7960](https://github.com/isogeny-labs/crypto/pull/7960) · [Two-page PDF](reports/run-20261212T0931Z/report.pdf) · [Counts](results.txt) · [Point matching](witness.tsv) · [Protocol](PROTOCOL.md)

For **each** of the two finite kernels of the genus four carrier
over $\mathbf F_{11}$, a perfect symmetric $\mu_4$-valued pairing
exists over $\mathbf F_{11^m}$ exactly when $4\mid m$. No extension
admits a perfect skew-symmetric or alternating pairing. [pcc:unverified]

The first example is especially simple. Swap the first and third
coordinates between the two bases of [#7952](https://github.com/isogeny-labs/crypto/blob/43040f7d74cd934a6c050abdfe2829728da57c9a/research/genus4_kernel_orbits_20261212/README.md).
The inverse is the same swap. Over the quadratic field this fails
on 224 of 256 points. Over the quartic field it works on every point.

![Perfect symmetric forms by first field of definition](reports/run-20261212T0931Z/degrees.svg)

## What is being counted

A form here is a bilinear pairing on the full geometric group with
Galois action, including the action on its values. We count distinct
functions in fixed coordinates, before quotienting by changes of basis.
Taking just the rational points would give a different problem.
The counts are for either kernel individually. The two columns for
symmetric forms give the full set and its perfect subset.

| $d=\gcd(m,8)$ | Symmetric | Perfect symmetric | Skew-symmetric | Alternating |
|---:|---:|---:|---:|---:|
| 1 | 128 | 0 | 64 | 16 |
| 2 | 4,096 | 0 | 2,048 | 256 |
| 4 | 524,288 | 65,536 | 131,072 | 4,096 |
| 8 | 2,097,152 | 458,752 | 262,144 | 8,192 |

The last two columns have **zero perfect forms** in every row.
Alternation means zero diagonal in exponent notation. Expansion
at $x+y$ then gives skew symmetry. Skew symmetry permits diagonal
exponent two. Forms can also be both symmetric and skew-symmetric.

Here are the counts by *smallest* field. The difference of successive
rows above removes every form defined over a smaller field.

| Minimal degree | Symmetric | Perfect symmetric | Skew-symmetric | Alternating |
|---:|---:|---:|---:|---:|
| 1 | 128 | 0 | 64 | 16 |
| 2 | 3,968 | 0 | 1,984 | 240 |
| 4 | 520,192 | 65,536 | 129,024 | 3,840 |
| 8 | 1,572,864 | 393,216 | 131,072 | 4,096 |

## Why four cases suffice

Write $G$ for the trace kernel and $H$ for its dual. Both use

$$
M=(\mathbf Z/4)^3\oplus(\mathbf Z/2)^2
$$

with basis $X,Y,Z,R,S$ in that order. Use the coordinates of
[#7952](https://github.com/isogeny-labs/crypto/blob/43040f7d74cd934a6c050abdfe2829728da57c9a/research/genus4_kernel_orbits_20261212/README.md) and reduce the first three
coordinates modulo four and the last two modulo two. The perfect
pairing between $G$ and $H$ has exponent

$$
L((a,b,c,d,e),(p,q,r,s,t))=ap+bq+cr+2ds+2et\pmod4
$$

relative to a primitive fourth root of unity. The identification
$\phi$ in [#7956](https://github.com/isogeny-labs/crypto/blob/6ed2b99989da7eeb808c92d5b55d06e516fc900a/research/genus4_kernel_pairings_20261212/README.md) is already equivariant
over the base field. Pullback by $\phi$ gives a bijection on forms
preserving all three types, perfection and smallest field. Thus we
can count on $G$. The particular perfect pairing we construct below
also gives a direct witness on $H$.

On $G$, arithmetic Frobenius $F$ is

$$
F(a,b,c,d,e)=(a+2d,b+a,c+b,d,e+c).
$$

Writing $N=F-I$, the successive images of $X$ under $N$ are
$Y,Z,S,0$, and $NR=2X$. Thus $N^4=0$. In particular

$$
\begin{aligned}
F^2(a,b,c,d,e)&=(a,b+2a+2d,c+a+2b,d,e+b),\\
F^4(a,b,c,d,e)&=(a,b,c+2a,d,e),\qquad F^8=I.
\end{aligned}
$$

The fourth power moves $X$, so the action has order eight.
Frobenius on $\mu_4$ raises values to power 11. For an exponent
matrix $P$, the field condition is precisely

$$
(F^m)^t P F^m=11^m P=(-1)^m P\pmod4.
$$

The operation $P\mapsto -F^t P F$ has eighth power the identity.
In a cyclic action of order dividing eight, the powers with indices
$m$ and $\gcd(m,8)$ generate the same subgroup. This gives the
reduction and the nesting of the fixed sets, including odd $m$.
The least valid index among $1,2,4,8$ gives the field of definition
of an individual form.

## Classify all matrices by their entries

Use $\epsilon=1$ for symmetric and $\epsilon=-1$ for skew-symmetric.
In this section the letters in the matrix denote entries modulo four.
Every entry touching an order-two generator must be even. Consequently
these entries equal their negatives. The matrix is

$$
P=\begin{pmatrix}
a&b&c&g&h\\
\epsilon b&u&e&i&j\\
\epsilon c&\epsilon e&f&k&l\\
g&i&k&v&n\\
h&j&l&n&w
\end{pmatrix}.
$$

For skew symmetry require $a,u,f$ even. For alternation also set
$a=u=f=v=w=0$. The nine entries $g,h,i,j,k,l,v,n,w$ are each 0 or 2.
These are ordinary residues, including the factor of two.
Use the following tests in these coordinates.

### Degree eight

There are no further equations. The six upper entries of the first
block have two bits each, giving $12+9=21$ free bits for symmetry.
For skew symmetry the first three diagonal entries each lose one bit,
leaving 18. Setting the entire diagonal to zero leaves 13.

### Degree four

Only $X$ moves, to $X+2Z$. Pairing it with $Y,Z$ forces $e,f$ even.
The mixed entries are already even. The change to the diagonal at
$X$ is $2(1+\epsilon)c+4f=0\bmod4$. These tests suffice.
There are 19, 17 and 12 free bits in the three families.

### Degree two

The exact conditions are

$$
\begin{aligned}
f=l=w&=0,& k&=2b,&n&=2u,\\
e&=2u+2c+h,
\end{aligned}
$$

with $c$ even in the symmetric case. To see this, the only moving
generators have increments $2Y+Z,2Z+S,2Y$ for $X,Y,R$ respectively.
The following list expands the changed entries, using earlier rows
to simplify later ones. Each change must vanish modulo four.

| Entries | Consequence |
|---|---|
| $RZ$, $XZ$ | $2e=0$, $2e+f=0$ |
| $YZ$, $YS$ | $2f+l=0$, $w=0$ |
| $XR$, $YR$ | $k+2b=0$, $n+2u=0$ |
| $XY$ | $2u+\epsilon e+2c+h=0$ |
| $XX$ | $(1+\epsilon)c=0$ |

Here $XY$ denotes evaluation on the indicated ordered pair.
All other changes vanish after these substitutions. In particular
the mixed term $l$ in $XS$ is zero. Since $e$ is even the sign on
$e$ is immaterial. In the symmetric case the free entries are
$a,b,u$, even $c$, and $g,h,i,j,v$. This gives 12 bits.
Skew symmetry leaves $a,u$ even and frees both bits of $c$, giving
11. Alternation fixes $a,u,v$ to zero, leaving 8.

### Degree one

The equations with the negative sign on values reduce to

$$
\begin{aligned}
u &=
\begin{cases}
2(a+b) &\text{for symmetry},\\
0 &\text{for skew symmetry},
\end{cases}\\
c&=2b+u+h,\qquad e=h,\qquad i=2(a+b),\qquad k=2b,\\
f&=j=l=n=w=0.
\end{aligned}
$$

For a direct derivation, start with the degree-two conditions.
The signed $XS$ and $XR$ equations give $j=0$ and $i=2(a+b)$.
The $XX$ equation is $2a+(1+\epsilon)b+u=0$, so $u$ is even
and $n=0$. The $YR$ equation gives $k=2(b+c)$, hence $c$ even.
Now $XZ$ gives $e=h$ and $XY$ gives $2b+c+u+e=0$.
Substitution satisfies every signed equation. Free choices are
$a,b,g,h,v$ with 7 bits for symmetry, 6 for skew symmetry, and 4
for alternation. The [native check](main.rs) also constructs the
sets using the two-generator formulas of #7956 and compares the
matrices themselves.

## Which forms are perfect?

Write the matrix in blocks as

$$
P=\begin{pmatrix}A&2U\\2U^t&2V\end{pmatrix},
\qquad V=\begin{pmatrix}v/2&n/2\\n/2&w/2\end{pmatrix}
\quad\text{over }\mathbf F_2\text{ for }V.
$$

A nontrivial radical contains an element of order two. On inputs
$(2x,y)$ with $x\in\mathbf F_2^3$ and $y\in\mathbf F_2^2$ the right
radical equations, after dividing the even values by two, are

$$
\bar A x+Uy=0,\qquad Vy=0.
$$

The coefficient matrix is block triangular. **Perfection is
equivalent to invertibility of both $\bar A$ and $V$ over
$\mathbf F_2$.** The two kernels have size 256 and the character
group has this same size, so injectivity suffices.

* For a skew-symmetric form, $\bar A$ is alternating of odd size.
  If any off-diagonal bit is nonzero, $(e,c,b)\bmod 2$ is a nonzero
  null vector. Otherwise use $(1,0,0)$. Doubling this vector in the
  first three coordinates gives a nonzero radical point in $M$.
  This holds even over the full splitting field.
* For a symmetric form fixed by $F^2$, the entries $c,e,f$ are even,
  so $2Z$ belongs to its radical. This excludes perfection over
  degrees one and two. The three equations on $RZ,XZ,XX$ alone
  force this conclusion.
* At degree four the determinant of $\bar A$ is $uc\bmod 2$
  because $e,f$ are even. Exactly four choices of the six bits
  survive, with $c,u$ odd, $e,f$ even and $a,b$ arbitrary modulo two.
  For $V$, each choice of the two diagonal bits determines exactly
  one off-diagonal bit for invertibility. Each of the six upper
  entries of $\bar A$ has two lifts and $U$ has six free bits.
  Hence the count is $4\cdot4\cdot2^6\cdot2^6=65536$.
* At degree eight, $\det\bar A=auf+ae+uc+fb$ over $\mathbf F_2$.
  The all-zero diagonal contributes no invertible matrices. For
  each of the seven nonzero diagonals this is a nonconstant affine
  function of the three off-diagonal bits. Four choices give one.
  Thus there are $28\cdot4\cdot2^6\cdot2^6=458752$ perfect forms.

## The first witness and its inverse

Let $J:G\to H$ and $J^{-1}:H\to G$ be given by

$$
J(a,b,c,d,e)=(c,b,a,d,e),\qquad
J^{-1}(p,q,r,s,t)=(r,q,p,s,t).
$$

The dual action has fourth power
$(p,q,r,s,t)\mapsto(p+2r,q,r,s,t)$. This follows either by
the pairing $L$ or by squaring the [dual formula](Descent.lean)
twice. Thus $J F_G^4=F_H^4 J$. The two pairings
$L(x,Jy)$ on $G$ and $L(J^{-1}x,y)$ on $H$ share the same symmetric
exponent in their respective coordinates,

$$
ar+bq+cp+2ds+2et.
$$

This pairs $X$ with $Z$, $Y$ with itself and the two order-two
generators with themselves. It is perfect since the associated maps
are inverse isomorphisms. At degree two the value on $(X,X)$
changes from exponent 0 to 2. The diagonal identification between
the bases, with inverse itself, gives a further perfect symmetric
example of **exact degree eight**. There $F^4$ changes its exponent
on $(X,Z)$ from 0 to 2.

![Fourth Frobenius power on a matched pair of points](reports/run-20261212T0931Z/swap.svg)

The hexadecimal IDs refer to actual elliptic tuples and reduced
Jacobian classes. For example, at trace tuple 1157 the two routes
in the diagram both reach 00a2. The new [256-row table](witness.tsv)
lists each source and image with both fourth-power successors.
The swap differs from the base-field identification of #7956.
Order is preserved, but the individual points can have different
minimal fields over the base. For example, tuple 020a has degree
four and its image 0085 is rational over the base.

## Checks on the original kernels

The [four fixture digests](fixtures.sha256) pin the
[trace table](https://github.com/isogeny-labs/crypto/blob/43040f7d74cd934a6c050abdfe2829728da57c9a/research/genus4_kernel_orbits_20261212/trace.tsv) and
[dual table](https://github.com/isogeny-labs/crypto/blob/43040f7d74cd934a6c050abdfe2829728da57c9a/research/genus4_kernel_orbits_20261212/dual.tsv) of #7952, plus the
[matching](https://github.com/isogeny-labs/crypto/blob/6ed2b99989da7eeb808c92d5b55d06e516fc900a/research/genus4_kernel_pairings_20261212/matching.tsv) and
[counts](https://github.com/isogeny-labs/crypto/blob/6ed2b99989da7eeb808c92d5b55d06e516fc900a/research/genus4_kernel_pairings_20261212/results.txt) of #7956. The native replay
uses the recorded point IDs, coordinates, successors and dual lifts.
It checks all 512 distinct records in their respective tables, every
step through the eighth power, and the prior 256 matches. The
[previous coordinate check](https://github.com/isogeny-labs/crypto/blob/6ed2b99989da7eeb808c92d5b55d06e516fc900a/research/genus4_kernel_pairings_20261212/records.rs) checks
the underlying curve and divisor arithmetic. We reuse that result
here.

For each pair of IDs the [table checker](tables.rs) computes the
signed sum of the four elliptic determinants from the trace word
and the recorded dual lift, as in [#7952](https://github.com/isogeny-labs/crypto/blob/43040f7d74cd934a6c050abdfe2829728da57c9a/research/genus4_kernel_orbits_20261212/README.md).
It compares the result to the exponent matrix for the swap on both
sides and then compares the Frobenius translates.

| Test of $J$ or its pairing | Degree 1 failures | Degree 2 | Degree 4 | Degree 8 |
|---|---:|---:|---:|---:|
| Map on 256 records | 252 | 224 | 0 | 0 |
| Trace form on 65,536 ordered pairs | 40,448 | 28,672 | 0 | 0 |
| Dual form on 65,536 ordered pairs | 40,448 | 28,672 | 0 | 0 |

These failures measure the specific witness. The universal exclusions
above come from the radical equations.

## Reproduce offline

From this directory, with stable Rust, a POSIX shell, sha256sum,
mktemp, diff and the pinned Lean distribution on the path, run

~~~sh
sh replay.sh
sh check-lean.sh
~~~

* [Native replay](replay.sh) builds with overflow checks, checks
  fixture hashes and compares [results](results.txt) and the witness
  table byte for byte. [The scan](main.rs) uses every upper triangle
  once within each sign, counting alternating inside skew. It
  compares direct congruence under each power with the
  [entry formulas](forms.rs) for every matrix. The independent
  radical test tries the 31 nonzero binary vectors until it finds
  a radical point or exhausts the list.
* [Nine controls](controls.rs) cover the sign on values, a failed
  quadratic descent, a nonunit replacement in the swap, the skew
  diagonal, the degree-eight example, the smaller binary block,
  mixed residues, lift signs and canonical representatives.
* [Lean source](Descent.lean) and [fresh replay](lean-output.txt)
  check additivity, inversion, symmetry, both squared actions,
  fourth-power equivariance, the quadratic counterexample, the
  three-equation implication for symmetric forms, the odd-block
  null vector and the binary determinant counts. The reports show
  standard Lean dependencies, including classical choice in the
  arithmetic implication. The field reduction, full system of
  entry equations and interpretation of the tables are justified
  in this report and the native calculation.

## Sources and scope

The [F11 geometric kernel](https://github.com/isogeny-labs/crypto/blob/441926f4eee0a7f4c52243be99cb59902e6d646d/research/genus4_geometric_kernel_20261212/README.md),
[orbit calculation](https://github.com/isogeny-labs/crypto/blob/43040f7d74cd934a6c050abdfe2829728da57c9a/research/genus4_kernel_orbits_20261212/README.md) and
[base-field comparison](https://github.com/isogeny-labs/crypto/blob/6ed2b99989da7eeb808c92d5b55d06e516fc900a/research/genus4_kernel_pairings_20261212/README.md) supply the
geometric input. Everything above concerns these two finite kernels
of one fixed carrier. It gives no isomorphism claim about the ambient
varieties and uses no discrete-log solving. There is no timing or
novelty claim. The research KB executable was unavailable.

[Protocol commit](https://github.com/isogeny-labs/crypto/commit/9c9600a343f3ef61316e8ae5ab3f6674b1a13864) ·
[Calculation and output](https://github.com/isogeny-labs/crypto/commit/984d3b3b3d48a2c628f4e2e5c1dbaaed0749de8b) ·
[Editable report](reports/run-20261212T0931Z/report.typ).
Run rh1-bb1cde3ab7a93208 used rustc 1.100.1 and Lean 4.35.0 on shared
Linux.
