# Recognizing a square directly from the quotient action

12 December 2026 · [PR #8004](https://github.com/isogeny-labs/crypto/pull/8004) · [Two-page report](reports/run-20261212T1332Z/report.pdf) · [Counts](counts.tsv) · [Involution types](types.tsv) · [Point examples](examples.tsv)

Two vanishing tests identify exactly **10,240 compatible squares
among 425,984 quartic targets** on each of the two fixed genus four
kernels over $\mathbf F_{11}$. The input is a binary form $d$ obtained
from the operator and an involution $P$ on the quotient. There is no
root search or precomputed basis of attainable differences. The
construction recovers all **114,688 quadratic root orbits** of
[#7996](https://github.com/isogeny-labs/crypto/blob/96abad43011ea1907d46449a1e82b08dc7882333/research/genus4_correction_squares_20261212/README.md). [pcc:unverified]

Let $V=Q/2Q$ and $U=\ker(P-I)$. For every target in this family, the
following conditions together are necessary and sufficient.

1. **Twisted test** — $d(x,Px)=0$ for every $x\in V$.
2. **Fixed-pair test** — $d(a,b)=0$ for all $a,b\in U$.

The second test includes *distinct* fixed vectors. Testing only
$d(a,a)$ for fixed vectors adds nothing to the first condition.

![The two tests on all quartic records](reports/run-20261212T1332Z/tests.svg)

The twisted test accepts 18,432 targets. The fixed-pair test accepts
31,744. Even adding invariance to the fixed-pair test leaves 23,552
targets. The proof below explains both tests and gives a direct root.

## From point permutations to binary forms

Use the 2,816 classes of [#7996](https://github.com/isogeny-labs/crypto/blob/96abad43011ea1907d46449a1e82b08dc7882333/research/genus4_correction_squares_20261212/README.md) with
the same subgroup $L$, cross pairing $C:L\times Q\to\mu_4$ and
chosen lift $B$ in each degree. Here $M=C_4^3\oplus C_2^2$ and
$Q=M/L$. The [point coordinates](https://github.com/isogeny-labs/crypto/blob/43040f7d74cd934a6c050abdfe2829728da57c9a/research/genus4_kernel_orbits_20261212/README.md)
and [equivariant matching](https://github.com/isogeny-labs/crypto/blob/6ed2b99989da7eeb808c92d5b55d06e516fc900a/research/genus4_kernel_pairings_20261212/README.md) identify
the two copies of this calculation. Values are exponents modulo four.
Counts are per kernel and include the class in the key.

Write $T_h x=x+h([x])$ for a shear. Use the
[#7992 convention](https://github.com/isogeny-labs/crypto/blob/c239beebd4d2172f4171e0a34b4850925cb24b7d/research/genus4_descent_obstructions_20261212/README.md)
$K_h(a,b)=C(h(a),b)$. A stabilizing shear has $K_h+K_h^t=0$.
Its entries are even, including the long diagonal of the mixed
type. Dividing by two identifies this stabilizer with the space
$S$ of symmetric binary forms on $V$. Let $P$ be induced by $F^2$
on $V$. It squares to the identity. The scalar multiplier
$11^2$ is 1 modulo four.

A target is $A=T_t F^4$, where $F^4=T_u$ has correction parameter
$u$ with word `00000002` in these charts. Compute the **displacement**
of the operator using lifts $\tilde x,\tilde y$ of elements of $V$,

$$
d(x,y)=B((A-I)\tilde x,\tilde y)/2\quad\text{in }\mathbf F_2.
$$

Indeed $2d=K_t+K_u$ factors through $Q$ and is even, so the formula
does not depend on the lifts. Its rank gives the base-two logarithm
of the size of the displacement image by
[#8000](https://github.com/isogeny-labs/crypto/blob/3adfb582027ede1bc29d508231f86ce651b3ee34/research/genus4_quartic_conjugacy_20261212/README.md). Using $K_t/2$ alone would
interchange the roles of $F^4$ and the identity.

On $S$ put $(\alpha s)(x,y)=s(Px,Py)$ and $N=1+\alpha$.
The square law of [#7996](https://github.com/isogeny-labs/crypto/blob/96abad43011ea1907d46449a1e82b08dc7882333/research/genus4_correction_squares_20261212/README.md) gives
$(T_h F^2)^2=T_{h+\alpha h}F^4$, with the full action on shears
before division by two. Once one valid quadratic correction
squares to the identity, all valid corrections differ from it by
a stabilizing shear. Thus $A$ is a compatible square exactly when
$d=Ns$ for some $s\in S$. We construct that first correction below.

## Why the two tests suffice

This binary statement holds in any finite dimension. Necessity
follows by expanding $Ns$. On $(x,Px)$ its two terms cancel by
symmetry. On a pair of fixed vectors the two terms are identical.

For sufficiency, polarize the twisted test at $x+y$. This gives
$d(x,Py)=d(y,Px)$. Substituting $Py$ for $y$ yields
$d(x,y)=d(Px,Py)$. In particular invariance follows from the first test.

Write $n=\dim V$, $r=\operatorname{rank}(1+P)$ and $f=n-2r$.
Since $(1+P)^2=0$, the image of $1+P$ lies in $U$. Pick $x_i$
whose $e_i=x_i+Px_i$ form a basis of that image. Extend the $e_i$
by $f$ fixed vectors $z_j$ to a basis of $U$. The $x_i$ are independent
modulo $U$, so we obtain the following basis of $V$,

$$
x_1,Px_1,\ldots,x_r,Px_r,z_1,\ldots,z_f .
$$

Now $P$ permutes unordered matrix positions, including diagonals.
Invariance gives equal entries on every two-position orbit. The
fixed positions are precisely the pairs $\{x_i,Px_i\}$ and the
pairs $\{z_j,z_k\}$ allowing $j=k$. The two tests make each fixed
entry zero. On each two-position orbit place the common value in the
first position of $s$ and zero in the other. Put zero on the fixed
positions, impose symmetry, then return to the original basis.
This constructs $Ns=d$. The choice of basis affects the constructed
root, while the tests are intrinsic.

![A preimage and its transform in the permutation basis](reports/run-20261212T1332Z/matrix.svg)

## Constructing a quadratic correction

For the chosen $B$ compute, in exponents modulo four,

$$
D(x,y)=11^2 B(F^{-2}x,F^{-2}y)-B(x,y).
$$

This factors through $Q$. By [#7992](https://github.com/isogeny-labs/crypto/blob/c239beebd4d2172f4171e0a34b4850925cb24b7d/research/genus4_descent_obstructions_20261212/README.md) a
quadratic correction matrix must satisfy $K+K^t=D$. Start with
the strict upper triangle of $D$ and zeros elsewhere. In mixed type
set the long diagonal to $D_{11}/2$. The other diagonal entries
of $D$ vanish. Call the resulting matrix $K_*$. Its square operator
has binary displacement $e$ given by

$$
2e=K_*+\alpha K_*+K_u .
$$

Here $\alpha$ uses the actual $F^2$ action on **all of $Q$**.
Do the addition modulo four before dividing by two. For example,
in `M267` the long entry $1+1$ contributes 2.

For every class the [construction](construct.rs) checks both
tests on $e$ and constructs a binary preimage $s_e$. Hence
$K_0=K_*+2s_e$ squares to the identity as a corrected operator.
This is also consistent with the explicit examples of
[#7996](https://github.com/isogeny-labs/crypto/blob/96abad43011ea1907d46449a1e82b08dc7882333/research/genus4_correction_squares_20261212/actions.tsv). No earlier solution words are read.
For any passing target construct $s$ as above and return

$$
\boxed{K=K_0+2s.}
$$

The added matrix is a stabilizer. The corrected operator still
preserves $B$, has square $A$ and has fourth power one.
Recover the shear images uniquely from $C(h(a),b)=K(a,b)$.
The [native check](construct.rs) composes the corrected maps on
all 256 points of both kernels.

## Counts from the involution type

Set $m=n(n+1)/2$. The permutation on the $m$ unordered positions
has $c=r+f(f+1)/2$ fixed positions and $p=(m-c)/2=r(n-r)$
two-position orbits. Each of the latter gives one free image bit.
Thus there are $2^p$ squares per class. Within a nonempty fiber
the $p$ pairs each have one free bit and the $c$ singles are
arbitrary. Conjugation by stabilizing shears changes the two
entries of each pair together. It leaves the fixed positions
unchanged. Consequently there are $2^{p+c}$ individual roots
and $2^c$ root orbits per square.

The twisted test alone permits $\binom f2$ additional bits.
After invariance, pairing $(1+P)x$ with any fixed vector gives
zero. The untested restriction on $U$ is therefore an alternating
form on $U/(1+P)V$. Conversely any such form extends by zero
on the swapped coordinates and passes the twisted test. This
explains why the fixed-pair test is redundant exactly when $f<2$.

### Rank distribution

Use the basis ordered by $x_i,e_i,z_j$ this time. Every attained
matrix has the block form

$$
\begin{pmatrix}
A & C' & Z \\
C' & 0 & 0 \\
Z^t & 0 & 0
\end{pmatrix},
\qquad A=A^t,\quad C'=(C')^t,\quad
\operatorname{diag} A=\operatorname{diag} C'.
$$

The lower-right block vanishes by the fixed-pair test. Invariance
gives the symmetry of $C'$ and the twisted test ties the diagonals.
Conversely these constraints give both tests, with $Z$ arbitrary.
All ranks are even since $d(x,Py)$ is alternating and $P$ is invertible.

* If $r=0$, only the zero matrix occurs.
* If $r=1$, the row $[C'\ Z]$ determines everything. The zero row
  gives rank zero. Each of the $2^{1+f}-1$ other rows gives rank two.
* The remaining case is $r=2,f=0$. There are eight symmetric
  binary $2\times2$ matrices $C'$. Four are invertible, three have
  rank one and one is zero. Each permits two choices of $A$.
  Invertible $C'$ gives rank four. Rank-one $C'$ gives a nonzero
  kernel vector in the lower block, so the total rank is two
  by evenness. For $C'=0$, $A$ is alternating, giving one matrix
  of rank zero and one of rank two.

| $n$ | $r$ | $f$ | Classes | Rank 0 each | Rank 2 each | Rank 4 each | Root orbits per hit |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 3 | 0 | 3 | 1,024 | 1 | 0 | 0 | 64 |
| 3 | 1 | 1 | 1,536 | 1 | 3 | 0 | 4 |
| 4 | 1 | 2 | 128 | 1 | 7 | 0 | 16 |
| 4 | 2 | 0 | 128 | 1 | 7 | 8 | 4 |

Multiplying by the class counts gives 2,816, 6,400 and 1,024
squares at ranks 0, 2 and 4. Weighting each hit by the final
column gives $65{,}536+24{,}576+16{,}384+8{,}192=114{,}688$
orbits. These are the [full totals](types.tsv) and explain
the missing image sizes 2 and 8 of [#8000](https://github.com/isogeny-labs/crypto/blob/3adfb582027ede1bc29d508231f86ce651b3ee34/research/genus4_quartic_conjugacy_20261212/by_image.tsv).

## Examples in the original IDs

Use cross code `8124`, label `4` and lift `088110` throughout.
The [trace and corresponding dual point IDs](prior/baseline/source/prior/fixtures/matching.tsv)
of $X,Y,Z,R,S_0$ are `1157 0426 4e4e 020a aaaa` and
`001d 00a4 00a3 006c 008c`. The figure abbreviates $S_0$ to $S$.

**Direct construction.** For `E001` and target `0000020a`, the
word of $2d$ is `00000208`. In the figure the basis is
$X,X+Z,Y,Y+S_0$ modulo $L$. The two nonzero entries selected
above the diagonal of $s$ are at positions $(1,3)$ and $(1,4)$.
Returning to the original coordinates gives `00082208` for $2s$.
The identity root is `00000020`. The resulting correction
`00082228` sends $X$ under the corrected operator to `7533` and
then to `195f`. The corresponding dual chain is
`001d` to `00d7` to `00bf`. Reduction by stabilizer conjugation
gives `00082020`, the earlier least word in this orbit.

**Fixed pairs and invariance do not suffice.** In `E001` the nearby
target `00000208` has the same displacement rank two. Its binary
form is invariant and vanishes on fixed pairs, but $d(X,PX)=1$.
The target sends $X$ to `91d7` / `0019`. It has no root.

**Twisted vanishing does not suffice.** In `E002` the quotient
basis is $X,Y,Z,R$. For target `08008002` the displacement is
again rank two. The twisted test passes, but $Y$ and $R$ are
both fixed in the binary quotient and $d(Y,R)=1$.
The target sends $Y$ to `ae8c` / `00ca` and $R$ to `0a02` /
`00fb`. This case shows why the restriction to the entire fixed
subspace matters. The [witness table](examples.tsv) gives both
point systems for the five generators.

## Offline replay

Use stable Rust and the [pinned Lean distribution](lean-toolchain).
No network, sibling checkout or precomputed target list is needed.

~~~sh
sh replay.sh
sh check-lean.sh
sh replay.sh decisions E001 8124 4 0000020a
sh replay.sh decisions E002 8124 4 08008002
sh replay.sh anchors > anchors.tsv
sh replay.sh decisions > decisions.tsv
sh replay.sh roots > roots.tsv
~~~

* The [driver](main.rs) reconstructs the labels from the ambient
  forms using [15 pinned files](inputs.sha256) from
  [#8000](https://github.com/isogeny-labs/crypto/blob/3adfb582027ede1bc29d508231f86ce651b3ee34/research/genus4_quartic_conjugacy_20261212/README.md). It takes the least ambient
  code per diagonal label over each cross pairing and selects labels
  fixed by $F^2$. It generates all symmetric binary correction words.
  The [point operator](prior/operator.rs) checks the actual images,
  displacement matrix and rank.
* The [binary test](binary.rs) uses all quotient vectors and all
  pairs of fixed vectors. The separate permutation construction must
  agree on every target. No stored boundary basis or solution appears
  in either input. For a hit, the [root construction](construct.rs)
  checks the result on both point systems before the [audit](tables.rs)
  generates one representative per orbit. Fixed positions generate
  these representatives directly. Binary elimination using the
  two-position sums selects the least word in each orbit.
* The [script](replay.sh) checks the generated `targets.tsv` and
  `roots.tsv` against [#7996 digests](prior/baseline/details.sha256)
  and `records.tsv` against the [#8000 digest](prior/details.sha256).
  This compares all 425,984 target decisions and conjugacy records
  and all 114,688 root orbits. There are [new digests](details.sha256)
  for 425,984 decisions and 2,816 identity-root records. Three compact
  tables are checked byte for byte.
* The selector `decisions` accepts the ordered prefix
  `id C class target`. The word columns `d_twice` and
  `preimage_twice` store $2d$ and $2s$ in the row-major, low-end-first
  two-bit lanes of [#7996](https://github.com/isogeny-labs/crypto/blob/96abad43011ea1907d46449a1e82b08dc7882333/research/genus4_correction_squares_20261212/README.md). The column
  `root` is the directly constructed correction. Failure columns
  give a vector or pair in dense binary masks, with weights
  $1,2,4,8$ in elementary type and $1,2,4$ in mixed type. A dash
  indicates no failure or no solution as appropriate. `anchors`
  gives the ordered permutation basis and identity root. Selectors
  `targets` and `records` use a target as the fourth key. The
  fourth key for `roots` is the root word.
* [Eleven controls](controls.rs) exercise both weaker tests, an
  invalid involution, the mixed carry and the distinction between
  correction and displacement. [Lean](Criterion.lean) checks
  necessity, polarization, the construction on permuted positions
  and counting identities. See the [fresh log](lean-output.txt).
  The argument above supplies the basis and rank analysis.
  Rust checks the actual data.

This is finite geometry on the two fixed kernels. No discrete-log
solving or inference about ambient varieties is involved. The research
KB executable was unavailable. Direct sources are linked above.

[Protocol](https://github.com/isogeny-labs/crypto/commit/2503ae2cc4852e1389325a168f1181d98011db7b) ·
[Source and tables](https://github.com/isogeny-labs/crypto/commit/90a80484e1877eec6b4459db7abfc153912cc52c) ·
[Editable report](reports/run-20261212T1332Z/report.typ).
Run rh1-bb1cde3ab7a93208 used rustc 1.100.1 and Lean 4.35.0 on shared Linux.
