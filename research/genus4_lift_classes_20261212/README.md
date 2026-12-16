# Frobenius on symmetric lifts of the genus four pairings

12 December 2026 · [PR #7988](https://github.com/isogeny-labs/crypto/pull/7988) · [Two-page report](reports/run-20261212T1150Z/report.pdf) · [Actions](actions.tsv) · [Fields](fields.tsv) · [Point witnesses](examples.tsv)

A class of pairings can be defined over a field even though **no
representative is defined there**. On each of the two fixed
$\mathbf F_{11}$ kernels of [#7980](https://github.com/isogeny-labs/crypto/blob/2a1f7efd2dab32c77b8008a46d616000e3e97510/research/genus4_pairing_extensions_20261212/README.md),
this happens for all 2,816 classes fixed over degree two and for
58,368 of the 72,192 classes fixed over degree four. [pcc:unverified]

Put $Q=M/L$ with $M=C_4^3\oplus C_2^2$ and $C_n$ cyclic of order
$n$. Fix one of the 507 eligible subgroups $L$ and a perfect pairing
$C:L\times Q\to\mu_4$ that extends geometrically. A lift is a
perfect symmetric pairing $B$ on $M$ with
$B(l,x)=C(l,[x])$. We use exponents modulo four for all pairings.
Two lifts are equivalent when an automorphism of $M$ inducing
the identity on $L$ and $Q$ takes one to the other by pullback.
We take these geometric classes separately for each $(L,C)$.

![Fixed classes and the existence of a representative](reports/run-20261212T1150Z/fixed.svg)

| Degree over $\mathbf F_{11}$ | Choices of $(L,C)$ | Classes above them | Fixed classes | Classes with a lift over this field | Individual lifts over this field |
|---:|---:|---:|---:|---:|---:|
| 1 | 48 | 384 | 0 | 0 | 0 |
| 2 | 496 | 4,352 | 2,816 | 0 | 0 |
| 4 | 8,352 | 72,192 | 72,192 | 13,824 | 294,912 |
| 8 | 32,928 | 268,800 | 268,800 | 268,800 | 4,816,896 |

Each row includes smaller fields. The first count requires $L$
and $C$ to descend and excludes the permanent obstructions in
[#7980](https://github.com/isogeny-labs/crypto/blob/2a1f7efd2dab32c77b8008a46d616000e3e97510/research/genus4_pairing_extensions_20261212/totals.tsv). The next column counts
all geometric classes above those choices, including classes that
Frobenius moves. The [per-subgroup table](subgroups.tsv) retains
every stable subgroup, even when it contributes zero.

## A complete invariant

Write $\pi:M\to Q$ for the quotient. An automorphism fixing the
subgroup pointwise and inducing the identity on the quotient is
uniquely of the form

$$
T_h(x)=x+h(\pi x),\qquad h\in\operatorname{Hom}(Q,L).
$$

Indeed its difference from the identity has image in $L$ and
vanishes on $L$. Conversely $T_{-h}$ inverts $T_h$. These maps,
called shears here, compose by addition. The lift is zero on
$L\times L$, so

$$
(T_h^* B-B)(x,y)=K([x],[y])+K([y],[x]),\qquad
K(u,v)=C(h(u),v).
$$

Perfection of $C$ identifies $L$ with the character group of $Q$.
Thus $K$ ranges once over all bilinear forms on $Q$. The difference
of any two lifts factors through $Q\times Q$ by symmetry. Adding any
symmetric form on $Q$ preserves the restriction and perfection,
since orthogonality against $L$ forces a radical element into $L$
and the perfect cross pairing then forces it to vanish.

Choose the lift $B_0$ of smallest ambient code in each fiber and
write $D=B-B_0$ on $Q$. Use the ordered [quotient bases](bases.tsv)
from #7980. Give each cyclic generator $q_i$ one label bit

$$
t_i=\begin{cases}
D(q_i,q_i)/2\bmod 2 & \text{if }q_i\text{ has order }2,\\
D(q_i,q_i)\bmod 2 & \text{if }q_i\text{ has order }4 .
\end{cases}
$$

Compute $D$ as the **difference** of the two values at the same
representative of $q_i$. The difference is independent of that
representative. Either individual value at a representative of a
short generator can be odd. The label integer is $\sum_i2^i t_i$,
with the first generator indexed zero. Changing $B_0$ translates the
labels and leaves the classes unchanged.

The label is complete. Off the diagonal, a symmetrization $K+K^t$
attains any allowed entry by placing it in one triangle and zero
in the other. At a short generator every diagonal value of $K$ is
even, so the symmetrization has zero there. On a long generator
the symmetrized diagonal can be zero or two. This describes exactly
the kernel of the label map on symmetric differences, and every
label occurs by choosing diagonal entries.

| Type of $L$ and $Q$ | Shears | Stabilizer | Lifts per class | Classes per $C$ | Lifts per $C$ |
|:---|---:|---:|---:|---:|---:|
| E, $C_2^4$ | 65,536 | 1,024 | 64 | 16 | 1,024 |
| M, $C_4\oplus C_2^2$ | 1,024 | 64 | 16 | 8 | 128 |

The stabilizer corresponds to $K+K^t=0$. In both types an
off-diagonal pair has two choices because there is at most one
long generator. Each diagonal also has two choices. This gives
$2^{6+4}$ stabilizers in E and $2^{3+3}$ in M. Dividing the group
orders by these stabilizer sizes gives the [orbit sizes](orbits.tsv).

## Frobenius action and least fields

Let $b$ be the first degree defining the pair $(L,C)$. It is the
least positive degree preserving $L$ and satisfying
$C(F^b l,F^b q)=11^b C(l,q)$ for every pair of generators. The
eighth power is the identity on both point tables, and the twist
has order two, so testing $1,2,4,8$ suffices. Every degree defining
the pair is a multiple of $b$. At such a degree $d$ use the left
action

$$
(\sigma_d B)(x,y)=11^d B(F^{-d}x,F^{-d}y)\pmod4 .
$$

Conjugating a shear by $F^d$ is again a shear. The action therefore
permutes geometric classes. To determine it without scanning all
lifts, compute the label $u_d$ of $\sigma_d B_0$ in the same fiber.
For each short $q_i$, write the short coordinates of $F^{-d}q_i$
as $p_{ji}$ in the chosen quotient basis. The permutation is affine
over $\mathbf F_2$.

$$
t'_i=(u_d)_i+
\begin{cases}
\sum_{j\ \mathrm{short}}p_{ji}t_j & i\ \mathrm{short},\\
t_i & i\ \mathrm{long}.
\end{cases}
$$

Indeed the cross terms in a difference of norms come with a
factor of two and are already even. A short generator can only
acquire an even long coordinate, whose square vanishes modulo
four. A long generator has odd long coefficient, so its norm
parity is unchanged. The odd multiplier preserves the label of a
difference. **It still acts on the anchor**. Omitting the twist
can put the purported conjugate outside the prescribed fiber.

For an explicit lookup, [actions.tsv](actions.tsv) has one row
per subgroup and least degree $b$ that occurs. With the stated
choice of anchor the replay finds the same permutation for all
pairings in each such row and checks this for all 32,928 choices.
The digits of `perm` list images of labels in increasing hexadecimal
order, starting at zero. The last two columns count the choices of
$C$ whose lifts first occur over degrees four and eight.

For a label $t$, its **least class degree** is $b$ times its cycle
length under this permutation. The degree-$d$ action is its
$(d/b)$-th power. Equivalently the number of fixed classes is the
number of binary solutions of $(I-P_d)t=u_d$, where $P_d$ denotes
the linear part above. This number is zero for inconsistent
equations and $2^{n-r}$ for rank $r$ on $n$ bits otherwise.
The [independent rank calculation](fixed.rs) uses forward point
images and the original norms.

The **least degree of a representative** is constant in a fiber.
By [#7980](https://github.com/isogeny-labs/crypto/blob/2a1f7efd2dab32c77b8008a46d616000e3e97510/research/genus4_pairing_extensions_20261212/README.md) it is four exactly when
$b\mid 4$ and

$$
C(2Z,[x])=2a\pmod4\quad\text{for every }x=(a,b',c,d',e)
$$

in the trace basis $X,Y,Z,R,S$. It is eight otherwise. Here
$F^4x=x+2aZ$. Whenever the pair is quartic, $2Z$ must belong to
$L$. Otherwise $F^4$ would fix $L$ pointwise by stability but
move $[X]$ in $Q$, contradicting perfection of $C$. Thus $F^4$
fixes $Q$ and hence also $L$ pointwise. It is itself a shear.
This explains why all classes above a quartic pair are fixed in
degree four even when the row condition fails. Over degrees four
and eight defining the pair, all shears are field-defined too.

### Complete distribution

Each row counts pairings with the given least pair degree, least
lift degree and distribution of the least fields of their classes.
The four middle counts apply to **one** pairing in that row.

| Type | Pair degree | Lift degree | Classes first at 1 | At 2 | At 4 | At 8 | Pairings |
|:---|---:|---:|---:|---:|---:|---:|---:|
| E | 2 | 4 | 0 | 4 | 12 | 0 | 32 |
| E | 2 | 4 | 0 | 8 | 8 | 0 | 16 |
| E | 4 | 4 | 0 | 0 | 16 | 0 | 48 |
| E | 4 | 8 | 0 | 0 | 16 | 0 | 576 |
| M | 1 | 4 | 0 | 8 | 0 | 0 | 48 |
| M | 2 | 4 | 0 | 4 | 4 | 0 | 256 |
| M | 2 | 4 | 0 | 8 | 0 | 0 | 144 |
| M | 4 | 4 | 0 | 0 | 8 | 0 | 1,088 |
| M | 4 | 8 | 0 | 0 | 8 | 0 | 6,144 |
| M | 8 | 8 | 0 | 0 | 0 | 8 | 24,576 |

See [profiles](profiles.tsv) and [class counts by least
degrees](fields.tsv). In particular, 2,816 classes first occur
in degree two, 69,376 in degree four and 196,608 in degree eight.
The classes without representatives in degree four consist of
$576\cdot16+6{,}144\cdot8=58{,}368$ classes.

## Examples in original coordinates

The generators below use the original [trace](https://github.com/isogeny-labs/crypto/blob/43040f7d74cd934a6c050abdfe2829728da57c9a/research/genus4_kernel_orbits_20261212/trace.tsv)
and [dual](https://github.com/isogeny-labs/crypto/blob/43040f7d74cd934a6c050abdfe2829728da57c9a/research/genus4_kernel_orbits_20261212/dual.tsv) IDs in corresponding order
under [the fixed isomorphism](https://github.com/isogeny-labs/crypto/blob/6ed2b99989da7eeb808c92d5b55d06e516fc900a/research/genus4_kernel_pairings_20261212/matching.tsv).
Quotient columns give representatives in $M$.

| Subgroup | Generators | Trace IDs | Dual IDs |
|:---|:---|:---|:---|
| M267 | $L$ from $Z,2Y,S$ | `4e4e 0808 aaaa` | `00a3 0021 008c` |
| M267 | $Q$ from $X,Y,R$ | `1157 0426 020a` | `001d 00a4 006c` |
| E001 | $L$ from $2X,2Y,2Z,R$ | `22aa 0808 8888 020a` | `0028 0021 0011 006c` |
| E001 | $Q$ from $X,Y,Z,S$ | `1157 0426 4e4e aaaa` | `001d 00a4 00a3 008c` |

**A base pairing with no base class.** For M267 and $C=$ `0225`,
the action is `32107654`. It toggles the first two bits and
interchanges four pairs of labels. The eight classes first descend
in degree two and their representatives in degree four. For label
zero, $\sigma_2$ takes `080910` to `08091a`. The shear with
$h([X])=Z$ and all other basis values zero carries one form to
the other. Its nonzero image has IDs `4e4e` and `00a3`.

**Different class fields for the same pairing.** On E001 the
quadratic pairing `8124` has permutation `10324567ba98efcd`.
The square of Frobenius acts on labels by
$(t_0,t_1,t_2,t_3)\mapsto(t_0+t_2+1,t_1+t_3,t_2,t_3)$.
Its fixed labels are exactly $4,5,6,7$. Label zero moves to one.
For label four the representative `088110` changes to `088130`,
realized by $h([X])=2X$ with IDs `22aa` and `0028` and all other
basis values zero. Both labels first have a representative in
degree four.

![Fixed labels and two-cycles on E001](reports/run-20261212T1150Z/cycles.svg)

**A quartic class without a quartic representative.** On E001,
$C=$ `8241` has $C(2Z,[Y])=2$, so all 16 classes need degree eight
for a representative. In degree four each class is fixed. On label
zero the conjugate of `080401` is `080409`. The shear is given by
$h([X])=2Z$ with IDs `8888` and `0011`, zero on the other columns.

The [witness table](examples.tsv) gives a representative, its
conjugate at the least class degree and the values of one such
$h$ on the quotient generators in both ID systems.

## Reconciliation and replay

At degree four, 96 elementary and 1,536 mixed pairings admit
actual representatives. At degree eight the counts become 672
and 32,256. Multiplying by classes per pairing and then by lifts
per class gives exactly the [#7980 totals](https://github.com/isogeny-labs/crypto/blob/2a1f7efd2dab32c77b8008a46d616000e3e97510/research/genus4_pairing_extensions_20261212/totals.tsv)

$$
\begin{aligned}
96\cdot16\cdot64+1{,}536\cdot8\cdot16&=294{,}912,\\
672\cdot16\cdot64+32{,}256\cdot8\cdot16&=4{,}816{,}896.
\end{aligned}
$$

Using all fixed classes in the first line would overcount.
The [native replay](replay.sh) compares the weighted totals on each
of the [872 stable subgroup and field combinations](groups.tsv)
as well as the [four field totals](counts.tsv). Each count is per
kernel. The equivariant matching identifies all the calculations,
including the actions on the classes.

Run from this directory with stable Rust and the [pinned Lean
distribution](lean-toolchain). All inputs are local.

~~~sh
sh replay.sh
sh check-lean.sh
sh replay.sh E001 > E001.tsv
sh replay.sh all > detail.tsv
~~~

The optional detailed output has one row per $(L,C)$. It lists
the matrix, the least pair degree, the permutation at that degree,
the least degrees of the individual classes as consecutive digits,
the common least lift degree and an ambient code per class in
increasing label order. For example the `8124` row for E001 has
`class_degrees` equal to `4444222244444444`. All codes are in
the original trace coordinates. Read `C` from the low end in row
order, two bits for the long-long entry, one bit doubled elsewhere.
Read `B` in upper-triangular row order with two bits in the leading
$3\times3$ block and one bit doubled elsewhere. The matching
transports a form to the dual by applying the inverse identification
to both arguments.

* [Input hashes](inputs.sha256) cover nine files from
  [#7980](https://github.com/isogeny-labs/crypto/blob/2a1f7efd2dab32c77b8008a46d616000e3e97510/research/genus4_pairing_extensions_20261212/README.md). The [point code](points.rs)
  reads both successor permutations and the matching, builds the
  actual quotient coordinates and checks the action on every coset.
  [Cross matrices](cross.rs) use the earlier doubling criterion.
  [Ambient enumeration](ambient.rs) retains the code of every lift
  of each cross matrix, in addition to the earlier restriction counts.
* [Shear enumeration](shear.rs) runs through every bilinear matrix
  on each quotient type, checks the image and all multiplicities
  of symmetrization, and compares the zero label with that image.
  Within each fiber [the action code](action.rs) checks that each
  label realizes every shift exactly once. For every ambient lift
  it looks up the conjugate in the same fiber and checks the
  predicted label, class return time and representative return time.
  [The driver](main.rs) also checks the linear systems for each
  applicable degree.
* The replay compares seven compact outputs byte for byte and
  checks the [digest](detail.sha256) of the 32,928-row detail file.
  [Eleven controls](controls.rs) detect incorrect diagonal quotients,
  omitted twists, unstable subgroups and false inferences from fixed
  classes. Three examples check the shear identity on all 65,536
  ordered point pairs using the dual successors as well.
* [Lean](Lifts.lean) checks the scalar symmetrization counts,
  shear expansion, norm and twist identities, the two displayed
  nonidentity permutations and arithmetic. The [fresh checker
  log](lean-output.txt) lists dependencies for nine declarations.
  The classification argument is above. The full enumeration and
  identification of the permutations from the points run in Rust.

This is finite geometry for the two fixed kernels. It uses no
discrete-log solving and makes no inference about ambient varieties.
The research KB executable was unavailable. The direct inputs are
linked above.

[Original protocol](https://github.com/isogeny-labs/crypto/commit/8d5de415177e777fc7da36aa263ffb0afd186f2d) ·
[Source and outputs](https://github.com/isogeny-labs/crypto/commit/92f8668c1aef977a309ad53c1f944c224e98a4fc) ·
[Editable report](reports/run-20261212T1150Z/report.typ).
Run rh1-bb1cde3ab7a93208 used rustc 1.100.1 and Lean 4.35.0 on shared Linux.
