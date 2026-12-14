# Self-dual subgroups of the genus four kernel pairings

12 December 2026 · [PR #7969](https://github.com/isogeny-labs/crypto/pull/7969) · [Two-page report](reports/run-20261212T1023Z/report.pdf) · [Orbit table](classes.tsv) · [Every subgroup](subgroups.tsv) · [Extension maps](transfers.tsv)

For each of the twelve perfect symmetric pairing representatives
of [#7965](https://github.com/isogeny-labs/crypto/blob/4e4bc67f8996b2a1ffbaf549670ed242c3752aae/research/genus4_pairing_isometry_20261212/README.md), **the group type determines
the orbit** of a stable subgroup $L=L^\perp$. The possibilities are
$C_2^4$ and $C_4\oplus C_2^2$. Both occur for three representatives
over each field. The other representatives have only the first type.
Here $C_n$ denotes a cyclic group of order $n$. [pcc:unverified]

| Extension degree | Pairing representatives | Stable subgroups summed over representatives | Orbits | Pairs in fixed coordinates |
|---:|---:|---:|---:|---:|
| 4 | 7 | 45 | 10 | 294,912 |
| 8 | 5 | 67 | 8 | 4,816,896 |

Each orbit is taken under the self-isometries of its particular
pairing that commute with the field action. A subgroup is counted
once for each representative with which it occurs. The last column
counts all choices of a form and a stable self-dual subgroup in the
original bases, weighting each row by the form orbit size of #7965.

![Subgroups of the two possible types by field and form](reports/run-20261212T1023Z/counts.svg)

## Orbit representatives

The form labels and exponent matrices come from the
[pinned table](fixtures/orbits.tsv). The prefix is the field degree.
For each row, orbit size times stabilizer order gives the full
self-isometry group order. The last column gives the image pairing
over degree eight, with the same subgroup type.

The generators are hexadecimal bytes in the trace basis $X,Y,Z,R,S$
of [#7952](https://github.com/isogeny-labs/crypto/blob/43040f7d74cd934a6c050abdfe2829728da57c9a/research/genus4_kernel_orbits_20261212/README.md). Coordinates $(a,b,c,d,e)$
are packed as $a+4b+16c+64d+128e$. For a mixed subgroup the first
generator has order four and the other two have order two.

| Form | Type | Generators | Orbit | Stabilizer | Self-isometries | Over degree 8 |
|---|---|---|---:|---:|---:|---|
| 4-N | $C_2^4$ | `02 08 20 c0` | 1 | 2,048 | 2,048 | 8-N |
| 4-N | $C_4\oplus C_2^2$ | `10 08 c0` | 2 | 1,024 | 2,048 | 8-N |
| 4-A00 | $C_2^4$ | `02 08 20 40` | 3 | 16,384 | 49,152 | 8-A0 |
| 4-A01 | $C_2^4$ | `02 08 20 40` | 3 | 16,384 | 49,152 | 8-A1 |
| 4-A10 | $C_2^4$ | `02 08 20 40` | 3 | 8,192 | 24,576 | 8-A1 |
| 4-A10 | $C_4\oplus C_2^2$ | `10 08 40` | 12 | 2,048 | 24,576 | 8-A1 |
| 4-A11 | $C_2^4$ | `02 08 20 40` | 3 | 8,192 | 24,576 | 8-A2 |
| 4-A11 | $C_4\oplus C_2^2$ | `10 08 40` | 12 | 2,048 | 24,576 | 8-A2 |
| 4-A20 | $C_2^4$ | `02 08 20 40` | 3 | 16,384 | 49,152 | 8-A2 |
| 4-A21 | $C_2^4$ | `02 08 20 40` | 3 | 16,384 | 49,152 | 8-A3 |
| 8-N | $C_2^4$ | `02 08 20 c0` | 1 | 6,144 | 6,144 | 8-N |
| 8-N | $C_4\oplus C_2^2$ | `54 02 c8` | 6 | 1,024 | 6,144 | 8-N |
| 8-A0 | $C_2^4$ | `02 08 20 40` | 3 | 49,152 | 147,456 | 8-A0 |
| 8-A1 | $C_2^4$ | `02 08 20 40` | 3 | 16,384 | 49,152 | 8-A1 |
| 8-A1 | $C_4\oplus C_2^2$ | `05 20 40` | 24 | 2,048 | 49,152 | 8-A1 |
| 8-A2 | $C_2^4$ | `02 08 20 40` | 3 | 16,384 | 49,152 | 8-A2 |
| 8-A2 | $C_4\oplus C_2^2$ | `14 02 40` | 24 | 2,048 | 49,152 | 8-A2 |
| 8-A3 | $C_2^4$ | `02 08 20 40` | 3 | 49,152 | 147,456 | 8-A3 |

[All orbit representatives](classes.tsv) include their 16 members.
The [complete table](subgroups.tsv) also contains the geometric
subgroups that fail the field condition. For every stable row the
last five bytes are columns of a self-isometry taking the chosen
representative to that row. A dash marks an unstable subgroup.

## Why these are all the subgroups

Work with the full geometric trace kernel
$M=C_4^3\oplus C_2^2$. The isomorphism of [#7956](https://github.com/isogeny-labs/crypto/blob/6ed2b99989da7eeb808c92d5b55d06e516fc900a/research/genus4_kernel_pairings_20261212/README.md)
transports the classification to the dual kernel. The exponent
$B$ of the pairing is relative to a fixed primitive fourth root
of unity. Orthogonality means exponent zero modulo four.
Perfection gives $|L|\cdot|L^\perp|=256$ by finite character duality.
Thus $L=L^\perp$ is equivalent to total isotropy and size 16.

All chosen matrices are block diagonal,

$$
B((x,t),(y,s))=x^t A y+2t^t V s\pmod4.
$$

Here $A$ is symmetric over $\mathbf Z/4$, $H=A\bmod2$ is invertible
and $V$ is binary and invertible. For N, $V=I_2$. For A labels,
$V$ has zero diagonal and off-diagonal entries one. The A labels
refer to this small block. The full form is symmetric in every case.

### The binary restrictions

Let $I$ be the image of $L$ in $M/M[2]$ and $r=\dim I$.
It is totally isotropic for $H$. Since $I\subseteq I^\perp$
in a nondegenerate space of dimension three, $2r\le3$.
Thus $r=0$ or $1$. Doubling identifies $I$ with $2L$ and
$L[2]$ has dimension $4-r$. This gives exactly the two group types.

For a double $(2u,0)$ membership in $L=L^\perp$ is equivalent
to $u\in I^\perp$. Hence $L\cap2M$ has dimension $3-r$.
Projecting $L[2]$ to $M[2]/2M$ gives a one-dimensional isotropic
line $D$ for $V$. For N there is just the line spanned by $(1,1)$.
For the A forms all three binary lines work.

If $r=0$, then $L=2M\oplus D$. This gives one or three elementary
subgroups, respectively. Both Frobenius powers fix these points.

### Lifting an order-four generator

If $r=1$, take a nonzero binary generator $v$ of $I$ and choose
an order-four lift $z=(v+2h,t)$ with $h$ binary. The necessary
and sufficient norm condition is

$$
v^t A v+2t^t V t=0\pmod4.
$$

For each allowed $v,t,D$ the entire order-two part is forced,

$$
K=\{(2u,d): d\in D,\quad v^t H u+t^t V d=0\}.
$$

The equation has four choices of $u$ for each $d$, so $|K|=8$.
It is isotropic, contains $2z$ and is orthogonal to $z$.
Consequently $\langle z\rangle+K$ is self-dual. Conversely, in any
such $L$, the order-two part lies in $K$ and has size eight,
so this construction recovers $L$. For each $t$ there are eight
choices of $h$. Each resulting subgroup is counted by its eight
order-four generators in the nonzero coset of $K$. Those two
factors cancel after summing over the allowed $t$.

In orthonormal coordinates for $H$ from #7965, there are three
nonzero isotropic vectors, each the sum of two basis vectors.

* For N, exactly two small-block choices $t$ have the required
  parity for each $v$. One line $D$ gives $3\cdot2=6$ mixed
  subgroups over the splitting field.
* For A forms all four $t$ work if the norm of $v$ vanishes, and
  none work otherwise. The two orthonormal vectors must have
  opposite norms 1 and 3 modulo four. If $k$ of the three vectors
  have norm 3, there are $k(3-k)$ eligible sums. Hence there are
  $3\cdot4\cdot k(3-k)$ mixed subgroups, either 0 or 24.

### Which subgroups are defined over the quartic field?

On trace coordinates $F^8$ is the identity and
$F^4 x=x+2aZ$ for $x=(a,b,c,d,e)$, by the
[power formulas](https://github.com/isogeny-labs/crypto/blob/435e74764e52d61adf7067c35e3c7a3846da0b10/research/genus4_pairing_descent_20261212/Descent.lean). For the seven
quartic representatives, the last column of $H$ is $(1,0,0)^t$.
Thus

$$
B(x,F^4x)-B(x,x)=2a^2=2a\pmod4.
$$

If $L$ is isotropic and stable, the left side vanishes for every
$x\in L$. All first coordinates are even. Conversely this condition
makes $F^4$ the identity on the subgroup. In particular, **stability
implies pointwise fixation here**. Restrict this argument to the
quartic pairing representatives. The degree-eight matrices need
not satisfy the column condition.

For a mixed subgroup the reduction $v$ must now be $Z$.
Indeed its first component vanishes, and isotropy forces the second
component to vanish because $H_{22}=1$ and $H_{33}=0$.
For N the two choices of $t$ give two mixed subgroups.
For each quartic A label the first digit counts norms of 3 in the
pair of binary orthonormal vectors summing to $Z$. Their norms are
opposite exactly for A10 and A11. Each of those gives
$3\cdot4=12$ stable mixed subgroups.

## Completeness of the orbit calculation

The [native search](subgroups.rs) obtains the sets and the group
orders without using the preceding formulas as stopping rules.

1. Start from zero. Adjoin $x$ outside the current subgroup $K$
   when $2x\in K$, the norm of $x$ is zero and $x$ is orthogonal to
   $K$. This produces precisely the isotropic index-two extensions.
   Sort each set and deduplicate after each of the four steps.
   Every order-16 subgroup has an index-two chain, and all terms
   of the chain are isotropic when the final subgroup is.
   The program computes the full perpendicular of every final set
   among all 256 points and compares it to the set itself.
2. For each of the five ordered generators, try every image having
   the required order and norm. Match the pairings with the earlier
   columns and retain precisely the maps commuting with the relevant
   power of Frobenius. The mixed orders ensure a well-defined
   homomorphism. Its Gram matrix agrees with the original form,
   so its kernel lies in the zero radical. It is therefore invertible.
   Every self-isometry occurs once because its columns determine it.
3. Take one stable subgroup per type and apply every retained map.
   The image set equals the independently constructed list of that
   type. This gives transitivity and the explicit witnesses in
   [subgroups.tsv](subgroups.tsv). Count the maps yielding each image.
   Each count equals the representative stabilizer order and its
   product with the orbit size recovers the independently listed
   self-isometry order from [#7965](https://github.com/isogeny-labs/crypto/blob/4e4bc67f8996b2a1ffbaf549670ed242c3752aae/research/genus4_pairing_isometry_20261212/orbits.tsv).

The totals can also be read directly. In degree four there are
$1+6\cdot3=19$ elementary subgroups and $2+2\cdot12=26$ mixed.
In degree eight there are $1+4\cdot3=13$ elementary and
$6+2\cdot24=54$ mixed. There is one elementary orbit per form
and three mixed orbits per field.

The [weighted check](main.rs) sums the size of each form orbit
times its stable subgroup count. It also divides the full change
of basis group order, 100,663,296 or 2,113,929,216, by each pair
stabilizer and sums. Both calculations give the last column in
the opening table.

## The extension of each orbit

[The nine isometries](fixtures/extension.tsv) from #7965 use the
convention $P=T^t Q T$. Apply $T$ to send a subgroup for $P$ to one
for $Q$. The [transfer table](transfers.tsv) records the counts
and the image of the first stable subgroup of each type when present.
All geometric subgroups, including those that fail quartic stability,
are carried bijectively to the target sets. The inverse is checked
on every subgroup.

* In elementary type, 4-A01 and 4-A10 both map to 8-A1.
  Likewise 4-A11 and 4-A20 both map to 8-A2. The other three
  elementary classes map separately to 8-N, 8-A0 and 8-A3.
* The mixed classes of 4-N, 4-A10 and 4-A11 map respectively to
  8-N, 8-A1 and 8-A2. Their sizes grow from 2 to 6, 12 to 24 and
  12 to 24. Thus each degree-eight subgroup orbit has a quartic
  model, although a particular quartic form may have no stable
  mixed subgroup.
* The direct map from 4-A11 to 4-A20 is defined over degree eight.
  It takes all 12 quartic-stable mixed subgroups to self-dual
  subgroups that fail quartic stability. The map does not
  commute with $F^4$.
  The same loss occurs in the reverse direction from 4-A10 to 4-A01.

## A subgroup in the original point tables

For the quartic swap form the exponent is
$B((a,b,c,d,e),(p,q,r,s,t))=ar+bq+cp+2ds+2et$.
An explicit mixed subgroup is

$$
L=\langle Z,2Y,R+S\rangle
 =\{(0,2j,c,d,d): j,d\in\mathbf F_2,\ c\in\mathbf Z/4\}.
$$

Testing against the three generators gives the simultaneous equations
$a=0$, $2b=0$ and $2(d+e)=0$ modulo four. They describe exactly
$L$, and $F^4$ fixes every member.

![Generators of the swap example in the original tables](reports/run-20261212T1023Z/generators.svg)

For example, the trace point of code 10 and tuple ID 4e4e has the
four elliptic coordinates

~~~text
(7529,3854)  (8551,13149)  (6076,11064)  (1342,1769)
~~~

The swap sends it to code 01 and class ID 00a3, with reduced
Mumford pair in ascending coefficient order

~~~text
u = [5024, 11081, 9891, 6209, 1]
v = [3838, 8709, 11077, 8710]
~~~

The [16 matched rows](example.tsv) use the field encoding of
[#7952](https://github.com/isogeny-labs/crypto/blob/43040f7d74cd934a6c050abdfe2829728da57c9a/research/genus4_kernel_orbits_20261212/README.md). The [coordinate check](examples.rs)
reads the original [trace tuples](fixtures/trace.tsv) and
[dual classes](fixtures/dual.tsv). It checks fourth-power successors
on both sides and evaluates the signed determinants from the
recorded lifts. Testing every ambient kernel point against all 16
members gives 4,096 values on each side and recovers both annihilators.
The earlier [coordinate replay](https://github.com/isogeny-labs/crypto/blob/6ed2b99989da7eeb808c92d5b55d06e516fc900a/research/genus4_kernel_pairings_20261212/records.rs)
supplies the underlying curve and divisor arithmetic.

## Replay and proof scope

Use a POSIX shell, sha256sum, mktemp, diff, stable Rust and the pinned
Lean 4.35.0 with leanchecker. From this directory, run offline

~~~sh
sh replay.sh
sh check-lean.sh
~~~

* [The native replay](replay.sh) checks the [four digests](fixtures.sha256),
  builds with overflow checks and compares [the counts](results.txt)
  and four TSV outputs byte for byte. The four layer counts in
  each summary row refer to sizes 2, 4, 8 and 16 before imposing
  the field condition. The two fixed counts give elementary and
  mixed subgroups, in that order.
* [Ten controls](controls.rs) include missing coordinate carries,
  an isotropic subgroup of insufficient size, a wrong mixed lift,
  a noncommuting geometric isometry, a reversed transport and a
  case where the parity shortcut fails outside its hypotheses.
* [Lean](SelfDual.lean) checks the shear criterion given its scalar
  identity, the binary line restriction in orthonormal coordinates,
  the two small-block line tests, the swap example and the total
  arithmetic. The [fresh replay](lean-output.txt) lists dependencies
  for seven declarations including standard classical choice in
  the swap calculation. The group search, membership lists and
  transfer comparisons are checked by Rust. The general counting
  proof is given above.

This is a finite calculation on the two kernels of a single
genus four carrier over $\mathbf F_{11}$. No conclusion about the
ambient varieties is inferred. The calculation involves no discrete-log
solving, timing comparison or novelty claim. The research KB executable
was unavailable. The geometric and algebraic inputs are pinned above.

[Protocol commit](https://github.com/isogeny-labs/crypto/commit/7ab5956d039d7bf071ac15599ff3f030574dd8ae) ·
[Source and outputs](https://github.com/isogeny-labs/crypto/commit/6c95af5ef633b1453af90540e49d761bca97b50c) ·
[Editable report](reports/run-20261212T1023Z/report.typ).
Run rh1-bb1cde3ab7a93208 used rustc 1.100.1 and Lean 4.35.0 on shared Linux.
