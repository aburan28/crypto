# Can a change of coordinates recover the original fourth power?

12 December 2026 · [PR #8000](https://github.com/isogeny-labs/crypto/pull/8000) · [Two-page report](reports/run-20261212T1309Z/report.pdf) · [Totals](counts.tsv) · [Point examples](examples.tsv)

**No attained square is conjugate to $F^4$, even by an arbitrary
automorphism of the finite group.** This rules out all 10,240 attained
targets, accounting for all 114,688 quadratic root orbits of
[#7996](https://github.com/isogeny-labs/crypto/blob/96abad43011ea1907d46449a1e82b08dc7882333/research/genus4_correction_squares_20261212/README.md). The reason is the size of the
image of $A-I$. That size excludes every attained square, but is
insufficient to recognize a conjugate among the other targets.
[pcc:unverified]

![All attained squares lie outside the two-element image case](reports/run-20261212T1309Z/image.svg)

We keep the same 2,816 quadratic classes with the same lifts as
[#7996](https://github.com/isogeny-labs/crypto/blob/96abad43011ea1907d46449a1e82b08dc7882333/research/genus4_correction_squares_20261212/README.md). A target is counted once per
class. Results apply separately to each of the two fixed genus four
kernels over $\mathbf F_{11}$. The [original correspondence](https://github.com/isogeny-labs/crypto/blob/6ed2b99989da7eeb808c92d5b55d06e516fc900a/research/genus4_kernel_pairings_20261212/README.md)
identifies the point systems. Throughout, $F$ denotes the given
Frobenius permutation on the finite module.

| Allowed change of coordinates | Conjugate targets out of 425,984 | Attained among them | Quadratic root orbits |
|:---|---:|---:|---:|
| Any group automorphism of $M$ | 3,328 | 0 | 0 |
| Isometry of $B$ carrying $L$ onto itself | 3,136 | 0 | 0 |

Both counts include 2,816 copies of $F^4$ itself. Of the 512 further
targets passing the group test, 320 pass the isometry test and 192
fail it.

## Why no square works

Write $M=C_4^3\oplus C_2^2$ in the ordered trace basis $X,Y,Z,R,S_0$,
and $L$ for a subgroup of order 16. The two types of $L$ and $Q=M/L$
are E, with both isomorphic to $C_2^4$, and M, with both isomorphic
to $C_4\oplus C_2^2$. We use the [cross pairing](https://github.com/isogeny-labs/crypto/blob/2a1f7efd2dab32c77b8008a46d616000e3e97510/research/genus4_pairing_extensions_20261212/README.md)
$C$ of $L$ with $Q$ and the chosen [symmetric lift](https://github.com/isogeny-labs/crypto/blob/7fc24fb342f9acecfed53cb72812ca9df73dbff4/research/genus4_lift_classes_20261212/README.md)
$B$ on $M$. Pairing values are exponents modulo four. Both pairings
are perfect, $B(l,x)=C(l,[x])$ and $B$ vanishes on $L\times L$.

Let $T_h x=x+h([x])$ for $h:Q\to L$. Write $S$ for the stabilizer
of $B$ among these shears. By [#7992](https://github.com/isogeny-labs/crypto/blob/c239beebd4d2172f4171e0a34b4850925cb24b7d/research/genus4_descent_obstructions_20261212/README.md),
$K_h(a,b)=C(h(a),b)$ identifies $S$ with the forms satisfying
$K_h+K_h^t=0$. Every entry is even, since the only possibly odd entry
in mixed type is diagonal. Thus $K_h/2$ is a symmetric binary form on
$Q/2Q$, and every such form occurs.

In [the original coordinates](https://github.com/isogeny-labs/crypto/blob/43040f7d74cd934a6c050abdfe2829728da57c9a/research/genus4_kernel_orbits_20261212/README.md),
$F^4 x=x+2aZ$ for $x=aX+bY+cZ+eR+fS_0$. Here $F^4=T_u$ belongs to
$S$ and the word of $u$ is `00000002`. A quartic target with
correction $t\in S$ is $A=T_t F^4=T_{t+u}$. It is the form
$d=K_{t+u}/2$ of the **operator** that gives

$$
|\operatorname{im}(A-I)|=2^{\operatorname{rank} d}.
$$

Indeed the map $L[2]\to (Q/2Q)^*$ induced by $C/2$ is an
isomorphism. Thus the displacement map $x\mapsto(A-I)x$
and the row map of $d$ have the same image size.

By [the square criterion](https://github.com/isogeny-labs/crypto/blob/96abad43011ea1907d46449a1e82b08dc7882333/research/genus4_correction_squares_20261212/README.md), attained
operators are exactly the shears in $(1+\alpha)S$, where $\alpha$
is conjugation by $F^2$. Let $P$ be the induced involution on
$Q/2Q$. The degree-two multiplier is $11^2=1\bmod 4$. Consequently
an attained operator has

$$
d(x,y)=s(x,y)+s(Px,Py)
$$

for a symmetric binary form $s$. This gives $d(Px,Py)=d(x,y)$ and
$d(x,Px)=0$. A nonzero symmetric rank-one binary form would be
$d(x,y)=\ell(x)\ell(y)$ for a nonzero linear functional $\ell$.
The diagonal then gives $\ell(Px)=\ell(x)$, so $d(x,Px)=\ell(x)$,
a contradiction. This exclusion uses no choice of coordinates.

For every group automorphism $g$, the image of $gAg^{-1}-I$ is
$g(\operatorname{im}(A-I))$. The image for $F^4-I$ is
$\{0,2Z\}$, so the rank-one exclusion settles both intersections.

| Image size | Targets | Attained | Raw quadratic roots | Root orbits |
|---:|---:|---:|---:|---:|
| 1 | 2,816 | 2,816 | 114,688 | 74,240 |
| 2 | 21,760 | 0 | 0 | 0 |
| 4 | 107,520 | 6,400 | 245,760 | 36,352 |
| 8 | 179,200 | 0 | 0 | 0 |
| 16 | 114,688 | 1,024 | 65,536 | 4,096 |
| All | 425,984 | 10,240 | 425,984 | 114,688 |

The [split by type](by_image.tsv) also records the two conjugacy
decisions. The 2,816 identity targets, including the 512 identity
roots of [#7996](https://github.com/isogeny-labs/crypto/blob/96abad43011ea1907d46449a1e82b08dc7882333/research/genus4_correction_squares_20261212/orders.tsv), have displacement
image size one.

## Recognizing the conjugates among all targets

Suppose the displacement image is $\{0,v\}$ with $v\ne0$.
Then $v\in L[2]$. The rank-one description above yields

$$
A x=x+\big(B(v,x)/2\big)v.
$$

In fact write $(A-I)x=\ell([x])v$. The symmetry of
$\ell([x])B(v,y)/2$ in $x,y$ forces the two nonzero binary
functionals to coincide. Thus the direction $v$ determines the
operator for this $B$. Conversely every nonzero $v\in L[2]$
gives such a target. This yields 15 directions per elementary
class and 7 per mixed class.

For an order-two direction define its set of half norms by

$$
H_B(v)=\{B(x,x)\bmod 4:2x=v\}.
$$

It is empty off $2M$. All halves have the same norm parity
because adding an element of $M[2]$ changes the norm by an even
number. Their norms can still differ by two.

### Arbitrary automorphisms

**Criterion.** The image must have size two and $H_B(v)$ must
contain an even value.

The subgroup $2M$ is characteristic. The reference direction
$v_0=2Z$ belongs to it, so a conjugate requires $v\in2M$. In that
case $A-I$ kills $M[2]$ and maps into $2M$. Doubling identifies
$V=M/M[2]$ with $2M$, equivariantly for all group automorphisms.
After this identification the displacement becomes a rank-one
endomorphism of the three-dimensional binary space $V$,

$$
N(\bar y)=b(\bar x,\bar y)\bar x,\qquad
2x=v,\qquad b=B\bmod 2 .
$$

The form $b$ is well defined and nonsingular. If $B(x,-)$ is
everywhere even, then $B(2x,-)=0$, hence $2x=0$ by perfection.
The reference endomorphism sends $\bar X$ to $\bar Z$ and kills
$\bar Y,\bar Z$. Its square is zero. For $N$ this is equivalent
to $b(\bar x,\bar x)=0$, the even-norm condition above. The
square here is taken **after identifying $2M$ with $V$**.
Squaring the displacement directly on $M$ would always give zero.

Conversely, every rank-one endomorphism of $V$ with square zero
has a basis consisting of a preimage of its direction, a second
kernel vector and its direction. This realizes the reference
matrix. Lift that basis on the three long coordinates modulo four
and fix the two short generators. The long determinant is odd,
so the lift is a group automorphism. Both displacement maps factor
through $V$ into $2M$, making this a conjugator on all of $M$.

### Isometries preserving the subgroup

**Criterion.** In the size-two case, $H_B(v)$ must intersect
$H_B(v_0)$. This automatically implies the group test.

Any isometry carrying $v_0$ to $v$ bijects the halves and preserves
all their norms, so necessity follows. For sufficiency, the
following argument also explains the count per class.

The nonzero isotropic vectors of $b$ are the three nonzero vectors
of a plane. Indeed the diagonal of $b$ is linear and nonzero, since
an alternating form in dimension three is singular. Two distinct
nonzero vectors of this plane pair to one. Otherwise they span
a totally isotropic plane in a nonsingular space of dimension three.

* In mixed type, the reduction of $L$ in $V$ is a line generated by
  the class of a long generator $l$. It is isotropic. For $2x\in L$
  we have $B(l,2x)=0$, giving $b(\bar l,\bar x)=0$. The only
  nonzero isotropic possibility is $\bar x=\bar l$. Thus the
  reference direction is the only group candidate. The identity
  is a conjugator.
* In elementary type, $2M\subset L\subset M[2]$. For $v\ne v_0$
  choose $2x=v_0$ and $2y=v$ with equal norm. Both norms are even
  and $B(x,y)$ is odd. Put $z=x+y$. Then $B(z,z)=2$ modulo four,
  and the map
  $g(p)=p+B(p,z)z$ is an isometry. Expanding the pairing adds
  $(2+B(z,z))B(p,z)B(q,z)=0$. Perfection gives invertibility.
  For $p\in L$, $B(p,z)$ is even, so the added term belongs
  to $2M\subset L$. Finally $B(v_0,z)=2$, giving $g(v_0)=v$.
  The direction formula now gives $gF^4g^{-1}=A$.

All 2,560 mixed classes contribute one target to each test.
The 256 elementary classes contribute three each to the group
test. Of those classes, 96 admit only the original isometric
target and 160 admit all three. These last frequencies come
from the [class enumeration](by_action.tsv).

| Decision for a size-two image | Targets |
|:---|---:|
| Direction outside $2M$ | 12,288 |
| Doubled direction with odd half norms | 6,144 |
| Automorphism exists, half norms disjoint | 192 |
| An isometry preserving $L$ exists | 3,136 |

## Witnesses in the original point IDs

Use `E001`, pairing `8124`. The [ordered trace basis and its dual
images](baseline/source/prior/fixtures/matching.tsv) have IDs
`1157 0426 4e4e 020a aaaa` and `001d 00a4 00a3 006c 008c`.
Here $L$ is generated by $2X,2Y,2Z,R$.

![The same target distinguishes classes 4 and 5](reports/run-20261212T1309Z/halves.svg)

The target `00200002` sends $Z$ to $Z+2X$, with output IDs
`6ce4` / `001c`, and fixes the other generators. Swapping $X$
and $Z$ conjugates $F^4$ to this target. In class 4 this swap
cannot preserve the form. Nor can any other conjugator, since
halves of $2X$ have norm zero and halves of $2Z$ have norm two.
In class 5 the [explicit isometry](examples.tsv) sends the ordered
basis to `c6c6 0426 33fd 020a aaaa` in trace IDs, corresponding to
`00b3 00a4 00cf 006c 008c` in dual IDs.

Other examples in class 4 show why the tests are separate.

| Correction word | Image size | Nonzero direction in trace / dual IDs | Outcome |
|:---|---:|:---|:---|
| `00000000` | 2 | `8888` / `0011` | Original fourth power |
| `80000002` | 2 | `020a` / `006c` | $R$ is outside $2M$ |
| `00000802` | 2 | `0808` / `0021` | Halves of $2Y$ have odd norm |
| `00200002` | 2 | `22aa` / `0028` | Group conjugate only |
| `0000020a` | 4 | Multiple | Attained with 64 roots in four orbits |

For `E002` with the same cross code and label `c`, lift `0c8110`,
the halves of both $2X$ and $2Z$ attain norms zero and two.
Checking only the chosen halves $X$ and $Z$ gives different norms
and would wrongly reject the isometry.

## Offline replay and record layout

Use stable Rust and the [pinned Lean distribution](lean-toolchain)
from this directory. No sibling checkout or network is required.

~~~sh
sh replay.sh
sh check-lean.sh
sh replay.sh records E001 8124 4 00200002
sh replay.sh changes E001 8124 5 00200002
sh replay.sh summary > summary.tsv
sh replay.sh records > records.tsv
sh replay.sh changes > changes.tsv
~~~

1. The [replay](replay.sh) compares hashes for [20 files](inputs.sha256)
   pinned from [#7996](https://github.com/isogeny-labs/crypto/blob/96abad43011ea1907d46449a1e82b08dc7882333/research/genus4_correction_squares_20261212/README.md), reruns its
   [native driver](baseline/main.rs) and checks both [#7992
   digests](baseline/source/details.sha256) and the [three #7996
   digests](baseline/details.sha256). This restores all previous
   targets and root orbits before applying the new tests. [pcc:unverified]
2. The [new driver](main.rs) joins every target to its root
   records. The [point check](operator.rs) constructs the
   operator in both systems, compares on all 256 points, checks
   the image cardinality against binary rank and verifies the
   direction formula in every size-two case. Every attained
   form is checked for invariance and vanishing on $(x,Px)$.
3. The [conjugacy checker](conjugacy.rs) compares the intrinsic
   tests against the 168 binary basis changes and the reflections
   obtained from all 256 vectors, plus the identity. The proofs
   above establish why those families suffice here. For each
   positive check, the program verifies bijectivity, additivity
   and $Ag=gF^4$ on both point tables. For isometries it also
   checks subgroup membership and the Gram matrix.
4. [Eleven controls](controls.rs) include a corrupted dual image,
   the distinction between operator and correction, the two
   size-two failures of the group test and the choice of halves.
   [Lean](Conjugacy.lean) checks the abstract binary rank-one
   exclusion, transport of two-element images, scalar congruences
   and arithmetic. The [fresh log](lean-output.txt) lists axiom
   dependencies. The conjugator constructions are justified
   above and verified on the finite data by Rust.
5. The script compares four compact tables and verifies [digests](details.sha256)
   for 2,816 summary rows, 425,984 target records and 3,328
   conjugators. Join on `id C class` and, where present, `target`.
   The target word is the correction $t$ in the
   [#7996 convention](https://github.com/isogeny-labs/crypto/blob/96abad43011ea1907d46449a1e82b08dc7882333/research/genus4_correction_squares_20261212/README.md).
   `half_values` and `ref_values` concatenate the residues in
   increasing order, so `02` denotes the set containing 0 and 2.
   A dash means empty or inapplicable. The change table gives
   an isometry whenever one exists. Its columns are the original
   point IDs of the images of the five basis vectors in order.
   In [by_action.tsv](by_action.tsv), the first three numeric
   columns are per class. In [by_image.tsv](by_image.tsv), `hits`
   counts attained targets, `roots` counts individual quadratic
   corrections and `orbits` counts their stabilizer orbits.

The scope is finite geometry on the two fixed kernels. No discrete-log
solving or inference about ambient varieties is involved. The research
KB executable was unavailable. Primary sources are linked above.

[Protocol](https://github.com/isogeny-labs/crypto/commit/73628e2c4a631482ac8999f3dd94d9aa4f48d118) ·
[Source and tables](https://github.com/isogeny-labs/crypto/commit/4f924bfdf48b3cc89679fd040ca43786ddccdb87) ·
[Editable report](reports/run-20261212T1309Z/report.typ).
Run rh1-bb1cde3ab7a93208 used rustc 1.100.1 and Lean 4.35.0 on shared Linux.
