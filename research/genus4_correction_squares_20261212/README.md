# Which quartic corrections have a quadratic square root?

12 December 2026 · [PR #7996](https://github.com/isogeny-labs/crypto/pull/7996) · [Two-page report](reports/run-20261212T1240Z/report.pdf) · [Summary](counts.tsv) · [Orders](orders.tsv) · [All action cases](actions.tsv)

On the two fixed genus four kernels over $\mathbf F_{11}$, **10,240 of
425,984 quartic targets** have a compatible root. Every one of the
2,816 quadratic classes reaches the identity. **None reaches the
original $F^4$**. Here compatibility requires preserving the chosen lift
at degree two. Of course $F^2$ itself squares to $F^4$, but it moves
every lift in these classes. [pcc:unverified]

![Two successive tests on the quartic targets](reports/run-20261212T1240Z/targets.svg)

We use the 2,816 quadratic fixed classes of
[#7992](https://github.com/isogeny-labs/crypto/blob/c239beebd4d2172f4171e0a34b4850925cb24b7d/research/genus4_descent_obstructions_20261212/README.md), with one representative per class.
Each target is counted together with its class, separately for either
kernel. The same operator can occur for different classes. We keep the
subgroup, cross pairing and representative unchanged at degree four.
This selects 2,816 of the 13,824 quartic classes with representatives.
The other 11,008 such classes and all 58,368 obstructed quartic
classes are outside this comparison.

## The restriction map

Use the [point coordinates](https://github.com/isogeny-labs/crypto/blob/43040f7d74cd934a6c050abdfe2829728da57c9a/research/genus4_kernel_orbits_20261212/README.md),
[equivariant identification](https://github.com/isogeny-labs/crypto/blob/6ed2b99989da7eeb808c92d5b55d06e516fc900a/research/genus4_kernel_pairings_20261212/README.md)
and [class labels](https://github.com/isogeny-labs/crypto/blob/7fc24fb342f9acecfed53cb72812ca9df73dbff4/research/genus4_lift_classes_20261212/README.md) from the previous steps.
Let $M=C_4^3\oplus C_2^2$ with Frobenius $F$, and let $L$ have order
16. Write $Q=M/L$ and fix a perfect cross pairing $C$ of $L$ with
$Q$ and a symmetric lift $B$ as in [#7980](https://github.com/isogeny-labs/crypto/blob/2a1f7efd2dab32c77b8008a46d616000e3e97510/research/genus4_pairing_extensions_20261212/README.md).
Pairing values are exponents modulo four. Both multipliers $11^2$
and $11^4$ are 1 modulo four.

For $h\in H=\operatorname{Hom}(Q,L)$ put $T_h(x)=x+h([x])$.
Identify $h$ with $K(u,v)=C(h(u),v)$. Thus $T_h^*B=B+s(h)$
with $s(h)=K+K^t$, pulled back from $Q$. Let $S=\ker s$ be the
shears preserving the lift. It has exponent two. In mixed type the
only possibly odd entry of $K$ is the first diagonal entry, which
is even in $S$. We retain mod-four addition on **all** of $H$.

Set $G=F^2$ and let $P$ be its quotient action. Conjugation by
$G$ acts on shears by $\alpha h=G h P^{-1}$. Its matrix action is

$$
(\alpha K)(u,v)=11^2 K(P^{-1}u,P^{-1}v)\pmod 4.
$$

In every case here $F^4$ fixes both factors and is itself a shear
$T_u$ of order two. In particular $\alpha^2=1$. Every chosen $B$
is fixed in degree four. These properties follow from
[#7992](https://github.com/isogeny-labs/crypto/blob/c239beebd4d2172f4171e0a34b4850925cb24b7d/research/genus4_descent_obstructions_20261212/README.md) and are checked again on the point data.
Thus $u\in S$. The quartic corrections are all $t\in S$ and each
is its own orbit under stabilizing shears. The target operator is
$T_tF^4$. Its correction word is zero for $F^4$ and $u$ for the
identity. In the ordered bases here $u$ always has word `00000002`.

The degree-two defect is
$D(x,y)=11^2 B(G^{-1}x,G^{-1}y)-B(x,y)$.
For each class pick one solution $h_0$ to $s(h_0)=D$.
The valid quadratic corrections form $h_0+S$ by
[#7992](https://github.com/isogeny-labs/crypto/blob/c239beebd4d2172f4171e0a34b4850925cb24b7d/research/genus4_descent_obstructions_20261212/README.md). They satisfy $(T_hG)^4=1$.
Conjugating by $T_a$ for $a\in S$ changes $h$ by
$(1-\alpha)a$. Write $W=(1-\alpha)S=(1+\alpha)S$ and $w=|W|$.
The second equality holds because $2S=0$. Direct composition gives

$$
(T_hG)^2=T_{h+\alpha h}F^4,\qquad
(1+\alpha)(1-\alpha)=0.
$$

Consequently the target depends only on the quadratic orbit.
Changing the chosen lift by any shear conjugates the source
solutions and commutes with $F^4$ and every target. The resulting
image and fiber sizes are independent of that choice.

### A necessary and sufficient test

Put $t_0=h_0+\alpha h_0$. As $h_0$ varies by an element of $S$,
$t_0$ varies by exactly $W$. A quartic target $T_tF^4$ has
a compatible quadratic root precisely when $t-t_0\in W$.
Indeed, if $t-t_0=(1+\alpha)a$ with $a\in S$, then $h_0+a$
is such a root correction. The converse follows by subtraction.

For these data we can always take $t_0=u$. The [29 rows](actions.tsv)
give an explicit `identity_root` for each observed pair $(P,D)$.
For each listed word $K$, the [checker](restriction.rs) tests
$K+K^t=D$ and $K+\alpha K=u$. Thus the test simplifies to

$$
\boxed{\quad T_t F^4\text{ has a compatible root}\iff t-u\in W.\quad}
$$

Equivalently the target **operator** is a shear with parameter
in $W$. The last distinction matters when using the tables, whose
`target` column encodes the **correction** $t$.

There are $w$ attained targets. Every nonempty fiber before
conjugacy is a coset of $S^\alpha$, of size $|S|/w$ by
the kernel-image formula. Since $W\subseteq S^\alpha$, quotienting
by $W$ leaves $|S|/w^2$ root orbits per hit. Every other target
has zero roots. The test $\alpha t=t$ is necessary, but misses
104,448 failures across all classes.

### Why the original fourth power never occurs

Here is a short certificate using only the first row of a matrix.
Let $e_i$ be the ordered quotient generators. For all eleven
quadratic actions in [actions.tsv](actions.tsv), $P^{-1}=P$.
Either $Pe_1=\pm e_1$, or $Pe_1=e_1+e_3$ and $Pe_3=e_3$.
For the first case put $\lambda(A)=A_{11}$ and for the second put
$\lambda(A)=A_{11}+A_{13}$ modulo four. Then

$$
\lambda(K+\alpha K)=\lambda(K+K^t)=\lambda(D).
$$

In the signed case both sides are $2K_{11}$. In the second case
the $(1,1)$ entry of the norm is
$2K_{11}+K_{13}+K_{31}+K_{33}$. Its $(1,3)$ entry is
$2K_{13}+K_{33}$. The third generator is short, so $2K_{13}$
and $2K_{33}$ vanish. This gives the claimed equality.
Every listed defect has $\lambda(D)=2$. Hence the zero correction
cannot be the square correction. This only excludes targets.
The full coset test decides membership.

## Counts per class

The four rows group actions with the same fiber sizes. The last
two columns apply to each attained target, including the identity.

| Type and action | Classes | Quartic targets each | Attained | Missed | Raw roots per hit | Root orbits per hit |
|:---|---:|---:|---:|---:|---:|---:|
| E, `E2-5a48` | 128 | 1,024 | 16 | 1,008 | 64 | 4 |
| E, `E2-5248` | 128 | 1,024 | 8 | 1,016 | 128 | 16 |
| M, `M2-148` or `M2-348` | 1,024 | 64 | 1 | 63 | 64 | 64 |
| M, seven other actions | 1,536 | 64 | 4 | 60 | 16 | 4 |

For example $128\cdot16+128\cdot8+1{,}024+1{,}536\cdot4=10{,}240$.
The 114,688 quadratic orbits of [#7992](https://github.com/isogeny-labs/crypto/blob/c239beebd4d2172f4171e0a34b4850925cb24b7d/research/genus4_descent_obstructions_20261212/counts.tsv)
have the following distribution.

| Target operator | Targets tested | Attained | Raw roots | Root orbits |
|:---|---:|---:|---:|---:|
| $F^4$ | 2,816 | 0 | 0 | 0 |
| Identity | 2,816 | 2,816 | 114,688 | 74,240 |
| Other order-two operators | 420,352 | 7,424 | 311,296 | 40,448 |
| Total | 425,984 | 10,240 | 425,984 | 114,688 |

Each quartic target is its own orbit. Of these, 2,816 have order
one and 423,168 have order two. Every root of a nonidentity target
has order four. A root of the identity may itself be the identity.
This happens precisely when $G$ fixes both $L$ and $Q$ pointwise,
since then $G$ is a shear and its inverse cancels it. Only
`M2-148` satisfies this condition. Each of its 512 classes gives
one such root. In `M2-348` the induced action on $H$ is also trivial,
but $G$ negates the long quotient generator.

| Exact order of quadratic operator | Operators | Orbits |
|---:|---:|---:|
| 1 | 512 | 512 |
| 2 | 114,176 | 73,728 |
| 4 | 311,296 | 40,448 |

See [group totals](profiles.tsv) and [order counts](orders.tsv).
The 425,984 targets above the matched classes are a subset of
the 2,359,296 quartic corrections in the 13,824 controls of
[#7992](https://github.com/isogeny-labs/crypto/blob/c239beebd4d2172f4171e0a34b4850925cb24b7d/research/genus4_descent_obstructions_20261212/README.md). Across all 72,192 quartic classes
that earlier calculation gave 14,942,208 corrections.

## Examples using original point IDs

![An attained target and a fixed miss](reports/run-20261212T1240Z/example.svg)

Use `E001`, cross code `8124`, label `4` and lift `088110`. The
[trace and dual point IDs](source/prior/fixtures/matching.tsv) below
are in corresponding coordinates. The ambient basis is $X,Y,Z,R,S$
in trace order. The quotient generators are represented by $X,Y,Z,S$.
Here $u$ is the shear sending $[X]$ to $2Z$ and the other generators
to zero. Its image has trace ID `8888` and dual ID `0011`.

The [basis of $W$](actions.tsv) is `00000208`, `00020022`,
`02082080`, `08008800`. The sixteen attainable quartic
parameters are `00000002` plus the
binary span of those four words.

| Correction $t$ | Operator on $X$ in trace / dual IDs | Root orbits | One root $K$ | Root on $X$ in trace / dual IDs |
|:---|:---|---:|:---|:---|
| `00000000` | `99df` / `00a2` | 0 | — | — |
| `00000002` | `1157` / `001d` | 4 | `00000020` | `7533` / `00d7` |
| `0000020a` | `195f` / `00bf` | 4 | `00082020` | `7d3b` / `008d` |
| `00000802` | `1157` / `001d` | 0 | — | — |

For `0000020a` the difference from $u$ is the first basis word,
`00000208`. The root sends $X$ to `7d3b` and then to `195f`.
For `00000802` the difference `00000800` is outside the span.
The only basis vector with its `00000800` bit set also has a
`08000000` bit that no other vector can cancel. This target
passes both the fixedness and first-row tests. It agrees with
the identity on $X$ but sends $Y$ to `0c2e` / `0099`.
One generator does not suffice to distinguish the operators.

For `M267`, `0221`, label `0` and lift `080110`, the only attained
target is the identity. Correction `0000888b` at degree two is
itself the identity operator. Its shear images on the three
quotient generators have trace IDs `cece 2222 0808` and dual
IDs `009e 0085 0021`. Correction `00000001` has order two
as a corrected operator and sends $X$ to `91d7` / `0019`.
The other 62 roots also have order two. The
[examples](examples.tsv) give images on the full basis and both
sets of shear images.

## Offline replay and table keys

Use stable Rust and the [pinned Lean distribution](lean-toolchain)
from this directory. No network or sibling checkout is required.

~~~sh
sh replay.sh
sh check-lean.sh
sh replay.sh labels E001 8124 4
sh replay.sh targets E001 8124 4 00000802
sh replay.sh roots M267 0221 0 0000888b
sh replay.sh labels > labels.tsv
sh replay.sh targets > targets.tsv
sh replay.sh roots > roots.tsv
~~~

* The [native driver](main.rs) uses [14 pinned files](inputs.sha256)
  from [#7992](https://github.com/isogeny-labs/crypto/blob/c239beebd4d2172f4171e0a34b4850925cb24b7d/research/genus4_descent_obstructions_20261212/README.md). It regenerates all
  75,008 class records and 5,696 shared correction records, checked
  against the [earlier digests](source/details.sha256). The
  [script](replay.sh) compares five compact tables byte for byte
  and checks [three new digests](details.sha256).
* Join the 2,816 labels, 425,984 targets and 114,688 root orbits
  on `id C class`, then use `target` to match a target to its roots.
  A root row lists the least word in its orbit. Add every element
  of $W$ to recover the actual corrections. `orbit_size` is $w$.
  Counts in [actions.tsv](actions.tsv) apply to each label in
  the row. In [profiles.tsv](profiles.tsv), `F4_each` and
  `identity_each` count root orbits per label. Columns from
  `classes` onward are sums.
* Codes use the [#7992 convention](https://github.com/isogeny-labs/crypto/blob/c239beebd4d2172f4171e0a34b4850925cb24b7d/research/genus4_descent_obstructions_20261212/README.md).
  A correction word stores two bits per entry in row order,
  starting at the low end. For an action the hexadecimal suffix
  gives images of the quotient generators in order, with weights
  $1,2,4,8$ in elementary type or $1,4,8$ in mixed type. The mixed
  long coefficient uses two bits. A dash in `boundary_basis` means
  a zero-dimensional span. A dash in `first_root` means no root.
* [Point composition](points_check.rs) builds every target in
  the two point systems. It identifies each square by its five
  generator images and checks equality on all 256 points in
  both systems. It tests preservation on generator pairs, checks
  exact orders and compares every result with the [matrix calculation](restriction.rs).
  [Selected witnesses](source/witness.rs) additionally check the
  pairing on all 65,536 ordered pairs using the equivariant matching.
* The [eleven controls](controls.rs) include dropping the offset,
  replacing the norm by doubling, dropping a mixed carry, accepting a
  fixed miss and using the wrong multiplier. [Lean](Squares.lean)
  checks the abstract binary criterion, equality of fibers,
  descent to orbits, mod-four identities and arithmetic.
  The [fresh replay log](lean-output.txt) records dependencies.
  Rust checks the data and enumeration.

This is finite geometry on two fixed kernels. No discrete-log solving
or inference about ambient varieties is involved. The research KB
executable was unavailable. Primary sources are linked above.

[Protocol](https://github.com/isogeny-labs/crypto/commit/6c7d2be2697eed1a54968e5d5963012958975166) ·
[Source and tables](https://github.com/isogeny-labs/crypto/commit/9628a02c2fe1ec84166d069f4e116cf6cf1da5a5) ·
[Editable report](reports/run-20261212T1240Z/report.typ).
Run rh1-bb1cde3ab7a93208 used rustc 1.100.1 and Lean 4.35.0 on shared Linux.
