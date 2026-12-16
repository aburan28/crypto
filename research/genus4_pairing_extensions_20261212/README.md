# Extending pairings from a subgroup and its quotient

12 December 2026 · [PR #7980](https://github.com/isogeny-labs/crypto/pull/7980) · [Two-page report](reports/run-20261212T1120Z/report.pdf) · [All 872 cases](groups.tsv) · [Profiles](profiles.tsv) · [Witnesses](examples.tsv)

For each of the 507 subgroups $L$ in [#7974](https://github.com/isogeny-labs/crypto/blob/6be9c9b8bc0268993ba1e03fb65af7c572e5db37/research/genus4_subgroup_fields_20261212/README.md),
put $Q=M/L$ in the fixed genus four kernel $M$ over $\mathbf F_{11}$.
A **cross pairing** here is a perfect pairing $C:L\times Q\to\mu_4$.
A **lift** is a perfect symmetric pairing $B$ on $M$ such that
$B(l,x)=C(l,[x])$ for all $l\in L$ and $x\in M$. We write both
pairings as exponents modulo four relative to a fixed primitive
fourth root. A lift makes $L$ self-dual. [pcc:unverified]

**The geometric obstruction is a symmetry test on $Q[2]$.** Even
when that test passes, the field can obstruct lifting. Of 83,520
quartic cross pairings, 8,352 extend over some field and only
1,632 extend over the quartic field itself.

![Two steps in the quartic count](reports/run-20261212T1120Z/quartic.svg)

## Results by extension degree

| Degree | Stable subgroups | Equivariant cross pairings | Never lift | Wait for 4 | Wait for 8 | Lift here | Lifts here |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 1 | 7 | 96 | 48 | 48 | 0 | 0 | 0 |
| 2 | 43 | 1,088 | 592 | 496 | 0 | 0 | 0 |
| 4 | 315 | 83,520 | 75,168 | 0 | 6,720 | 1,632 | 294,912 |
| 8 | 507 | 157,248 | 124,320 | 0 | 0 | 32,928 | 4,816,896 |

These [totals](totals.tsv) count each pair $(L,C)$ once per
indicated field and per kernel. The two columns headed “Wait”
record the least larger degree giving a lift. “Lift here” counts
the choices of $(L,C)$ admitting a lift over the current field.
The last column counts all choices of $(L,B)$ there. An individual
extendible $C$ has **1,024 lifts in elementary type E** and
**128 in mixed type M** over the field in question. All other
entries have zero lifts over that field.

The [individual table](groups.tsv) includes stable subgroups with
zero equivariant perfect cross pairings. This happens for 20
subgroups in degree two and 192 in degree four. A missing row means
the subgroup is unstable. These distinctions use the setwise field
of $L$. Its points need not be individually rational.

## A single entry separates the two outcomes

Take M267 with $L=\langle Z,2Y,S\rangle$ in the trace basis
$X,Y,Z,R,S$ of [#7952](https://github.com/isogeny-labs/crypto/blob/43040f7d74cd934a6c050abdfe2829728da57c9a/research/genus4_kernel_orbits_20261212/README.md).
For $Q$ use the classes of $X,Y,R$. The original point IDs are
matched under [#7956](https://github.com/isogeny-labs/crypto/blob/6ed2b99989da7eeb808c92d5b55d06e516fc900a/research/genus4_kernel_pairings_20261212/README.md).

| Basis | Trace IDs | Dual IDs |
|:---|:---|:---|
| Rows $Z,2Y,S$ | `4e4e 0808 aaaa` | `00a3 0021 008c` |
| Columns $X,Y,R$ modulo $L$ | `1157 0426 020a` | `001d 00a4 006c` |

![Two perfect base-field pairings differing in one entry](reports/run-20261212T1120Z/matrices.svg)

Both matrices are perfect and defined over the base field.
In these bases Frobenius sends $(a,b,c)$ on $L$ to $(a+2b,b,c+a)$
and $(p,y,r)$ on $Q$ to $(p+2r,y+p,r)$, reducing in $C_4,C_2,C_2$.
For either matrix the exponent at $(Z,[X])$ is one. After Frobenius
it is three, as required by $11\bmod 4$. Forgetting the twist would
reject both examples.

For symmetry we must have $C(2Y,[R])=C(2R,[Y])=0$.
Code `0265` fails here. Code `0225` passes and has 128 lifts over
degree four, including `080910` in the ambient encoding of
[#7960](https://github.com/isogeny-labs/crypto/blob/435e74764e52d61adf7067c35e3c7a3846da0b10/research/genus4_pairing_descent_20261212/README.md). None descend to degrees
one or two. See the [pointwise checks](controls.rs).

For a different obstruction, use E001 with row generators
$2X,2Y,2Z,R$ and column representatives $X,Y,Z,S$.

| Basis | Trace IDs | Dual IDs |
|:---|:---|:---|
| Rows | `22aa 0808 8888 020a` | `0028 0021 0011 006c` |
| Columns | `1157 0426 4e4e aaaa` | `001d 00a4 00a3 008c` |

Code `8241` has rows `2000/0020/0200/0002`. It is quartic and
extends geometrically, yet $C(2Z,[Y])=2$ prevents a quartic lift.
Its 1,024 lifts first occur in degree eight, including `080401`.
By contrast, `8124` with rows `0020/0200/2000/0002` already
descends as a cross pairing to degree two and has 1,024 quartic
lifts, including `080110`.

### Two counts by hand

For M267 we can recover the whole base-field row. Write the matrix
in the bases above with $u$ odd modulo four and all other parameters
binary.

$$
C=\begin{pmatrix}
u&2b&2c\\
2d&2e&2f\\
2g&2h&2i
\end{pmatrix}.
$$

Comparing the nine generator products under the two displayed
actions gives $h=0$ from $(Z,[Y])$, $i=1$ from $(Z,[R])$,
$e=1$ from $(2Y,[X])$, and $b+g+h=1$ modulo two from $(Z,[X])$.
The other products add no conditions. The lower block divided by
two is automatically invertible. The two choices for $u$ and four
free bits $b,c,d,f$ give **32** equivariant perfect pairings.
Exactly **16** have $f=0$, the doubling test. All 16 satisfy
the quartic row condition since $C(2Z,-)$ has row $(2,0,0)$.

For M007 the result in degree four is **zero** even before testing
extensions. Its subgroup generators $X,2Z,R$ have trace IDs
`1157 8888 020a` and dual IDs `001d 0011 006c`. Frobenius to the
fourth power sends $X$ to $X+2Z$ inside $L$ and acts trivially on
$Q$. Equivariance would force $C(2Z,q)=0$ for every $q$, contrary
to perfection.

## The extension criterion

The same argument works for either kernel under the fixed
equivariant identification. We have $M=C_4^3\oplus C_2^2$, where
$C_n$ denotes a cyclic group of order $n$. The subgroup and quotient
are both $C_2^4$ in type E and both $C_4\oplus C_2^2$ in type M.
Indeed, [#7974](https://github.com/isogeny-labs/crypto/blob/6be9c9b8bc0268993ba1e03fb65af7c572e5db37/research/genus4_subgroup_fields_20261212/README.md) gives
$|L\cap 2M|=8$ or $4$ respectively. Hence $2Q$ has order one or
two, which determines the type of this order-16 group of exponent
dividing four.

For $q=[x]\in Q[2]$, define $\delta q=2x\bmod 2L$ in $L/2L$.
Changing $x$ by an element of $L$ changes $2x$ by a double, and
$C(2l,q')=C(l,2q')=0$ for $q'\in Q[2]$. Thus the following test is
independent of representatives.

$$
\boxed{C(\delta q,q')=C(\delta q',q)\quad(q,q'\in Q[2]).}
$$

**Necessity.** A symmetric lift gives
$C(2x,[y])=2B(x,y)=2B(y,x)=C(2y,[x])$.

**Sufficiency.** Choose cyclic generators $q_i$ of $Q$ of orders
$n_i$ and representatives $x_i$ in $M$. Put $k_i=n_i x_i\in L$.
Together with the relations of $L$, the relations $n_i x_i=k_i$
present $M$. Indeed, they reduce any expression to an element of
$L$ and one reduced coefficient for each $q_i$, uniquely by
projection. Prescribe the pairing on $L\times M$ by $C$, on
$M\times L$ by symmetry, and write $b_{ij}=B(x_i,x_j)=b_{ji}$.
For each $i\le j$ solve in $\mathbf Z/4$

$$
n_i b_{ij}=C(k_i,q_j),\qquad n_j b_{ij}=C(k_j,q_i).
$$

These are all the conditions, since pairing a relation against
$L$ already gives zero. A long generator has $n_i=4$ and $k_i=0$.
A short generator has $n_i=2$, so $2k_i=0$ and its right side is
even. Two long generators give four choices. A short and a long
give two choices. Two short generators give two choices if the
right sides agree, and none otherwise. This last agreement is
exactly the displayed symmetry test on the short generators.
The remaining generator of $Q[2]$ in mixed type is twice the
long one. Its double under $\delta$ vanishes and pairing it against
any $k_i$ also gives zero. This exhausts $Q[2]$ by bilinearity.

Each result is perfect. An element in its radical first maps to
zero in $Q$ by pairing with $L$, then vanishes in $L$ by pairing
with all of $M$. The same first argument gives $L^\perp=L$.
Moreover, the difference of any two lifts is a symmetric pairing
factoring through $Q\times Q$. Adding any such form gives another
lift. Equivalently the independent upper-triangular choices give
$2^{10}=1,024$ lifts for E and $4\cdot 2^5=128$ for M.

### The geometric counts

The image of $\delta$ is $(L\cap 2M)/2L$. For E its rank is three.
Choose bases so the first three columns of $\delta$ are the first
three basis vectors and the fourth is zero. All cross entries
are even. After dividing by two, a perfect cross matrix is an
invertible binary matrix of size four. There are
$15\cdot14\cdot12\cdot8=20,160$. The symmetry test forces the
upper-left $3\times3$ block to be symmetric and the first three
entries of the last column to vanish. The block must be invertible
and the bottom-right entry one. There are 28 such blocks by
[the binary count](https://github.com/isogeny-labs/crypto/blob/6be9c9b8bc0268993ba1e03fb65af7c572e5db37/research/genus4_subgroup_fields_20261212/Incidence.lean), giving
$28\cdot8=224$ extendible choices.

For M the rank of $\delta$ is one. The matrix has one odd entry
at the two long generators. All other entries are even. Perfection
also requires the lower $2\times2$ block divided by two to be
invertible. These conditions suffice by reduction of the induced
map to the character group modulo doubles, where it is triangular
by blocks. Thus $2\cdot 2^4\cdot6=192$ choices are perfect.
Choose short quotient generators with images $u,0$ under $\delta$,
where $u$ is the first short basis vector of $L$ modulo $2L$.
This is possible since the nonzero image is represented by an
element of $L[2]$ outside $2L$. Symmetry sets the upper-right
entry of the small block to zero. Two invertible small blocks
remain, giving $2\cdot 2^4\cdot2=64$ extendible choices.

## When a lift descends

The field test on a stable subgroup in degree $d$ is

$$
C(F^d l,F^d q)=11^d C(l,q)\pmod4.
$$

The multiplier is three at degree one and one at degrees two,
four and eight. Apply the same rule to $B$. The
[point permutations](points.rs) have eighth power one. In trace
coordinates $x=(a,b,c,d,e)$ the first three factors have order
four and the last two have order two. They satisfy

$$
F(x)=(a+2d,b+a,c+b,d,e+c),\qquad F^4(x)=x+2aZ.
$$

**Degrees one and two.** An invariant lift over either field
would satisfy invariance under $F^2$. Here $F^2X=X+2Y+Z$,
$F^2Y=Y+2Z+S$ and $F^2Z=Z$. Expanding the $X,Y$ identity
modulo two gives $B(Y,Z)$ even. The $X,Z$ equality then gives
$B(Z,Z)=0$ modulo four. The $X,X$ equality forces $B(X,Z)$
even as well. Thus $2Z$ pairs trivially against all five
generators, contradicting perfection.

**Degree four.** Assume $L$ stable and $C$ equivariant. If
$2Z\notin L$, stability forces $a$ even on $L$, so $F^4$ fixes
$L$ pointwise but moves $[X]$ in $Q$. Perfection of $C$ rules
this out. Therefore $2Z\in L$, $F^4$ fixes $Q$ and it must also
fix $L$. For any geometric lift the remaining criterion is

$$
\boxed{C(2Z,[x])=2a\pmod4\quad\text{for all } x=(a,b,c,d,e).}
$$

Indeed, pairing $F^4X$ against $Y,Z,R,S$ forces $B(2Z,-)$ to
vanish on those generators. Perfection forces its value on $X$
to be two. Conversely the change in $B(x,y)$ is the sum of two
terms $2a_x a_y$ and $2a_y a_x$, which cancel, since
$B(2Z,2Z)=0$. This condition depends only on $C$, so either every
geometric lift descends or none do.

**Degree eight.** All actions are trivial. Symmetry of the
doubling test is the only obstruction. It follows that any
geometrically extendible pairing over the smaller fields first
lifts in degree four or eight. The [counts](profiles.tsv) show
that every geometrically extendible degree-one or degree-two
choice in this example first lifts in degree four.

## Independent counts and agreement with #7974

For each stable subgroup, take the basis from the [input
table](fixtures/subgroups.tsv). To choose [quotient generators](bases.tsv),
first select the smallest packed trace point with the required order
in $Q$ outside the span already chosen. Repeat in order of decreasing
generator order. The replay checks that the representatives translate
$L$ into exactly 16 disjoint cosets. It uses the original successor
IDs on **both** kernels, checks the maps on every point and coset,
and compares the resulting actions in the matched bases.

1. [Direct enumeration](cross.rs) scans all $2^{16}$ elementary
   and $2^{10}$ mixed matrix codes. A nonzero left kernel disqualifies
   the matrix. The two groups have the same order, so injectivity
   suffices for perfection. Test equivariance on all generator pairs
   and check symmetry on every pair in $Q[2]$.
2. [Binary elimination](rank.rs) counts the same solutions without
   listing cross matrices. Write each entry as twice a binary
   variable, adding one at the long-long entry in mixed type.
   Each equation then has constant parity. Odd residuals are
   inconsistent. Divide an even residual by two to obtain a binary
   affine equation. For a subspace $U$ of dimension $r$ in the
   four-dimensional binary row space for E or the two-dimensional
   short row space for M, impose that $U$ annihilates the corresponding
   binary block. With $m=16$ or $9$ variables and rank $s$, count
   zero for inconsistency and $2^{m-s}$ otherwise. Weight this count
   by $(-1)^r 2^{r(r-1)/2}$ and sum over all 67 or five subspaces.
   This counts zero kernels exactly. Indeed the weights
   $1,-1,2,-8,64$ sum to zero over the subspaces of each nonzero
   kernel of dimension at most four, using subspace counts
   $(1,1)$, $(1,3,1)$, $(1,7,7,1)$ and $(1,15,35,15,1)$.
   Repeat with the doubling equations and the quartic constraint.
3. [Ambient search](ambient.rs) independently enumerates all
   $2^{21}$ symmetric matrices on $M$. A radical, if nontrivial,
   contains an element of order two. Testing its five binary rows
   on $M[2]$ against the ambient generators therefore detects
   perfection. Check all 458,752 perfect forms for equivariance by
   the Frobenius images of the five generators. None pass over
   degrees one or two and 65,536 pass in degree four. For each $L$
   discard nonzero restrictions to $L\times L$ and count the
   remaining forms by their entire matrix on the rows of $L$ and
   representatives of $Q$. Splitting the code into low ten and high
   eleven bits speeds evaluation. Each two-bit residue adds modulo
   four with its own carry. The keys retain every matrix entry.

[The replay](main.rs) compares the counts on all 872 rows, checks
every cross matrix against its restriction count, and requires no
unmatched restriction. It compares the sum for each subgroup to
the original [#7974 table](https://github.com/isogeny-labs/crypto/blob/6be9c9b8bc0268993ba1e03fb65af7c572e5db37/research/genus4_subgroup_fields_20261212/subgroups.tsv).
In degree four each of three elementary groups has 32 extendible
choices and 24 mixed groups have 64 each. In degree eight all
three elementary and all 504 mixed groups contribute. Thus

$$
\begin{aligned}
3\cdot32\cdot1{,}024+24\cdot64\cdot128&=294{,}912,\\
3\cdot224\cdot1{,}024+504\cdot64\cdot128&=4{,}816{,}896.
\end{aligned}
$$

## Reproduce or inspect an individual pairing

From this directory, run the two scripts offline with a stable
Rust compiler and [Lean 4.35.0](lean-toolchain). The optional
argument to the first script emits a detailed TSV for a single
subgroup or for all 241,952 equivariant choices across the fields.

~~~sh
sh replay.sh
sh check-lean.sh
sh replay.sh M267 > M267.tsv
sh replay.sh all > detail.tsv
~~~

* [Hashes](fixtures.sha256) pin the [subgroups](https://github.com/isogeny-labs/crypto/blob/6be9c9b8bc0268993ba1e03fb65af7c572e5db37/research/genus4_subgroup_fields_20261212/subgroups.tsv),
  [trace](https://github.com/isogeny-labs/crypto/blob/6be9c9b8bc0268993ba1e03fb65af7c572e5db37/research/genus4_subgroup_fields_20261212/fixtures/trace.tsv) and
  [dual](https://github.com/isogeny-labs/crypto/blob/6be9c9b8bc0268993ba1e03fb65af7c572e5db37/research/genus4_subgroup_fields_20261212/fixtures/dual.tsv) points and
  [matching](https://github.com/isogeny-labs/crypto/blob/6be9c9b8bc0268993ba1e03fb65af7c572e5db37/research/genus4_subgroup_fields_20261212/fixtures/matching.tsv).
  The [native script](replay.sh) checks these and compares five
  output tables byte for byte. [Eleven tests](controls.rs)
  cover missing twist, singularity, the two obstructions, unstable
  sets, changing representatives, carries and direct evaluation
  on every point and coset of four examples.
* Read a hexadecimal cross code from the low end in row order.
  The long-long entry occupies two bits. Every other entry occupies
  one bit, doubled. In the matrix column a slash separates rows.
  The [samples](examples.tsv) give the first encountered example
  per type, degree and first lift degree. A zero first degree
  means no geometric lift. A dash indicates an absent witness.
* A failed doubling comparison lists two hexadecimal quotient
  coordinates. For E the generator weights are $1,2,4,8$. For M
  they are $1,4,8$, with the two low bits giving the coefficient
  modulo four. For M267, `4,8` therefore means $[Y],[R]$.
  The last two witness columns are ambient matrix codes over
  degrees four and eight, including smaller fields. A quartic
  ambient matrix can occur even when $L$ only descends in degree
  eight, as for M001. The first lift degree requires $L$ to descend.
* [Lean](Extension.lean) checks the entrywise lift counts, the
  representative change, factorization of differences, the quadratic
  obstruction and quartic cancellation, both twisted M267 matrices,
  their separating entry and the total arithmetic. The [fresh
  replay](lean-output.txt) records the dependencies of all nine
  declarations. The general argument is given above. Rust handles
  the exhaustive subgroup and matrix calculations.

This calculation is confined to the finite kernels of one genus
four carrier. It makes no inference about the ambient varieties
and uses no discrete-log solving. The research KB executable was
unavailable. The direct sources are linked above.

[Protocol](https://github.com/isogeny-labs/crypto/commit/a13b835de49d18be45eaf350a31998d1fe442f43) ·
[Source and outputs](https://github.com/isogeny-labs/crypto/commit/e0c5c53a4e09d379c37c9209072f7cff8b655412) ·
[Editable report](reports/run-20261212T1120Z/report.typ).
Run rh1-bb1cde3ab7a93208 used rustc 1.100.1 and Lean 4.35.0 on shared Linux.
