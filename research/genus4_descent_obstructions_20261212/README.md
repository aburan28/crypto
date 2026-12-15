# Why a fixed class can lack a fixed representative

12 December 2026 · [PR #7992](https://github.com/isogeny-labs/crypto/pull/7992) · [Two-page report](reports/run-20261212T1216Z/report.pdf) · [Obstruction values](obstructions.tsv) · [Corrections](defects.tsv) · [Point examples](examples.tsv)

For the two fixed genus four kernels over $\mathbf F_{11}$ from
[#7988](https://github.com/isogeny-labs/crypto/blob/7fc24fb342f9acecfed53cb72812ca9df73dbff4/research/genus4_lift_classes_20261212/README.md), the obstruction is the change
of a lift under Frobenius, taken modulo all changes that can be
removed by switching representatives. It is nonzero for **all
2,816 quadratic classes** and **58,368 of the 72,192 quartic
classes** fixed by Frobenius. The other 13,824 quartic classes
give zero. These counts apply separately to either kernel.
[pcc:unverified]

![Classes with and without a representative](reports/run-20261212T1216Z/classes.svg)

Every fixed class admits a correction of Frobenius preserving a
chosen lift and satisfying the degree-eight power relation. **This
need not give a representative for the original action.** None of
the corrections for a nonzero obstruction is conjugate to the
original Frobenius by a shear.

| Degree | Fixed classes | Corrections | Orbits under stabilizing shears | Orbits conjugate to the original by any shear | Other orbits |
|---:|---:|---:|---:|---:|---:|
| 2 | 2,816 | 425,984 | 114,688 | 0 | 114,688 |
| 4 | 72,192 | 14,942,208 | 14,942,208 | 13,824 | 14,928,384 |

We count corrections for **one representative per class**. The
same numbers hold for any choice within a class. Each row uses
its own field, so a class can contribute at both degrees. An
“other orbit” changes the action up to the specified shear
conjugacy. We make no assertion about conjugacy under larger
automorphism groups.

## Notation and the two conjugacy tests

Let $M=C_4^3\oplus C_2^2$, where $C_n$ is cyclic of order $n$.
Take a subgroup $L$ of order 16, the quotient $Q=M/L$ and a perfect
pairing $C:L\times Q\to\mu_4$ as in
[#7980](https://github.com/isogeny-labs/crypto/blob/2a1f7efd2dab32c77b8008a46d616000e3e97510/research/genus4_pairing_extensions_20261212/README.md). We use exponents modulo four.
A lift is a perfect symmetric pairing $B$ on $M$ inducing
$B(l,x)=C(l,[x])$. We fix a degree $d=2$ or $4$ defining both
$L$ and $C$. Write $G=F^d$, $P$ for its quotient action, $m=8/d$
and $\mu=11^d\bmod 4$. Thus $\mu=1$ for both degrees. The
underlying point permutation satisfies $G^m=1$.

The automorphisms fixing $L$ pointwise and inducing the identity
on $Q$ are the shears $T_h x=x+h([x])$ for
$h\in H=\operatorname{Hom}(Q,L)$. Their composition is addition.
Identify $h$ with the bilinear matrix $K(u,v)=C(h(u),v)$.
Perfection of $C$ makes this an identification with all
bilinear forms on $Q$. Write

$$
s(h)=K+K^t,\qquad S=\ker s,\qquad R=\operatorname{im}s .
$$

When convenient, a form on $Q$ denotes its pullback to $M$.
Expanding the pairings gives $T_h^* B=B+s(h)$, since the term
on $L\times L$ vanishes. Thus $S$ is the stabilizer of any chosen
lift above $C$ and its class under all shears is $B+R$.
The following sizes were derived in [#7988](https://github.com/isogeny-labs/crypto/blob/7fc24fb342f9acecfed53cb72812ca9df73dbff4/research/genus4_lift_classes_20261212/orbits.tsv).

| Type of $L$ and $Q$ | Shears $H$ | Stabilizer $S$ | Differences $R$ |
|:---|---:|---:|---:|
| E, $C_2^4$ | 65,536 | 1,024 | 64 |
| M, $C_4\oplus C_2^2$ | 1,024 | 64 | 16 |

Both $S$ and $R$ are elementary abelian. In mixed type only
the long-long entry of $K$ can be odd. It is even on $S$, and
every entry of $K+K^t$ is even.

1. For a **chosen lift** we identify corrections conjugate by
   $T_a$ with $a\in S$. Such conjugation preserves that lift.
2. Separately we ask which corrected operators are conjugate to
   $G$ by some $T_a$ with $a\in H$. These can be accounted for
   by a change of coordinates preserving the subgroup and quotient.

## Computing the obstruction

Frobenius acts by $\alpha h=G h P^{-1}$ on $H$, using the restriction
of $G$ to $L$. In matrix coordinates this becomes
$\alpha K(u,v)=\mu K(P^{-1}u,P^{-1}v)$ by equivariance of $C$.
This formula also defines the action on $R$ and commutes with
symmetrization. Write $\partial=1-\alpha$ and
$N=1+\alpha+\cdots+\alpha^{m-1}$. The action on lifts and its
defect are

$$
\sigma B(x,y)=\mu B(G^{-1}x,G^{-1}y),\qquad D_B=\sigma B-B.
$$

The difference factors through $Q$ because both lifts induce $C$.
A class is fixed exactly when $D_B\in R$. In that case
$N D_B=0$ by telescoping. Replacing $B$ by $B+r$ for $r\in R$
changes the defect to $D_B-\partial r$. Hence

$$
\boxed{\quad o(B)=[D_B]\in\ker(N:R\to R)/\partial R\quad}
$$

depends only on the class and is zero **if and only if** the class
has a representative fixed by the original action. Indeed $B+r$
is fixed precisely for $\partial r=D_B$. In particular a nonzero
raw defect alone is insufficient to decide this question in general.
All solutions for $r$, when present, form one coset of $R^\alpha$.

### Power relation

By [#7980](https://github.com/isogeny-labs/crypto/blob/2a1f7efd2dab32c77b8008a46d616000e3e97510/research/genus4_pairing_extensions_20261212/README.md), whenever the pair is defined
in degree four, $F^4$ fixes $L$ and $Q$ pointwise. Briefly,
$F^4 x=x+2aZ$ for $x=(a,b,c,e,f)$ in the trace basis $X,Y,Z,R,S$.
If $2Z$ were outside $L$, stability would force $a$ even on $L$.
Then $F^4$ would fix $L$ but move $[X]$ in $Q$, contradicting
perfection of $C$. Thus $2Z$ belongs to $L$, the quotient is fixed,
and perfection forces the action on $L$ to be trivial. This applies
also after extending quadratic pairs to degree four.

Consequently $\alpha^2=1$ at degree two, and $\alpha=1$ at degree
four. The norm on $R$ is zero in both cases since $2R=0$. The
obstruction group is therefore exactly $R/\partial R$.

For a corrected operator $G_h=T_hG$ the necessary and sufficient
conditions are

$$
B(G_hx,G_hy)=\mu B(x,y)\ \Longleftrightarrow\ s(h)=D_B,\qquad
G_h^m=1\ \Longleftrightarrow\ Nh=0.
$$

For the first, substitute $G^{-1}x,G^{-1}y$ into the pairing
identity. The second follows from $GT_hG^{-1}=T_{\alpha h}$ and
$G^m=1$. The order is allowed to divide $m$.

* At degree two, $N=2(1+\alpha)$ kills all of $H$. For type E
  this is immediate. For type M, the subgroup $2H$ has order two,
  so $\alpha$ acts identically on $2H$. Hence
  $2h+2\alpha h=4h=0$.
* At degree four, $N=2$. This kills $H$ for E and exactly half of
  $H$ for M. But $F^4$ is itself a shear $T_u$ with $2u=0$.
  Taking $h=-u$ gives the identity operator and satisfies both
  equations. Every other solution of $s(h)=D_B$ differs from
  this one by an element of $S$, which is killed by two.

Thus all observed fixed classes have exactly $|S|$ valid
corrections per chosen lift. For a nonfixed class the first
equation alone is impossible.

### Conjugacy

Conjugating $T_hG$ by $T_a$ changes $h$ to $h+\partial a$.
The solution set modulo stabilizing shears is therefore a coset
of $S/\partial S$. The orbit size is $|\partial S|$, and the
number of orbits is $|S|/|\partial S|$. Changing the chosen lift by
a shear transports the entire solution set by conjugation, including
the stabilizer action.

A particular correction is conjugate to $G$ by a shear exactly
for $h\in\partial H$. Such a solution exists exactly when the
obstruction vanishes, because $s(\partial H)=\partial R$ and
$N\partial=0$. When it exists the number of its stabilizer orbits
is $|S\cap\partial H|/|\partial S|$. In this calculation the only
zero obstructions occur in degree four, where $\partial H=0$.
The sole correction in that category is $h=0$.

## Counts per fixed class

The table groups the 13 ordered actions by the counts they give.
`boundary_S` in [systems.tsv](systems.tsv) is $|\partial S|$.
In the last column we count orbits conjugate to $G$ by a shear.

| Degree | Type and condition | Classes | Corrections each | Orbit size | Orbits each | Original each |
|---:|:---|---:|---:|---:|---:|---:|
| 2 | E, `E2-5248` | 128 | 1,024 | 8 | 128 | 0 |
| 2 | E, `E2-5a48` | 128 | 1,024 | 16 | 64 | 0 |
| 2 | M, `M2-148` or `M2-348` | 1,024 | 64 | 1 | 64 | 0 |
| 2 | M, other seven actions | 1,536 | 64 | 4 | 16 | 0 |
| 4 | E, nonzero obstruction | 9,216 | 1,024 | 1 | 1,024 | 0 |
| 4 | E, zero obstruction | 1,536 | 1,024 | 1 | 1,024 | 1 |
| 4 | M, nonzero obstruction | 49,152 | 64 | 1 | 64 | 0 |
| 4 | M, zero obstruction | 12,288 | 64 | 1 | 64 | 1 |

For example the quadratic orbit count is
$128\cdot128+128\cdot64+1{,}024\cdot64+1{,}536\cdot16=114{,}688$.
At degree four the 58,368 nonzero cases supply 12,582,912
corrections. The 13,824 controls supply 2,359,296, with 13,824
conjugate to $G$. The controls retain
**2,345,472 other corrections** despite admitting an original
representative.

## Examples in the original point IDs

Use subgroup E001 and the basis from
[#7988](https://github.com/isogeny-labs/crypto/blob/7fc24fb342f9acecfed53cb72812ca9df73dbff4/research/genus4_lift_classes_20261212/README.md). These are corresponding IDs
under the [equivariant matching](https://github.com/isogeny-labs/crypto/blob/6ed2b99989da7eeb808c92d5b55d06e516fc900a/research/genus4_kernel_pairings_20261212/matching.tsv).

| Role | Points in order | Trace IDs | Dual IDs |
|:---|:---|:---|:---|
| $L$ generators | $2X,2Y,2Z,R$ | `22aa 0808 8888 020a` | `0028 0021 0011 006c` |
| $Q$ representatives | $X,Y,Z,S$ | `1157 0426 4e4e aaaa` | `001d 00a4 00a3 008c` |

**Quadratic obstruction.** With cross pairing `8124`, class 4,
take $B=$ `088110`. Its conjugate is `088130`. The correction
$h([X])=2X$, zero elsewhere on the basis, gives matrix
`00000020`. The corrected operator sends $X$ to $3X+2Y+Z$,
with IDs `7533` and `00d7`. This is one of 1,024 solutions in
64 orbits. None is conjugate to $F^2$ by any shear.

Changing the representative by $a([X])=R$, zero on the other
columns, gives `088190`. The two defects differ by the nonzero
coboundary `00000208` and have the same least representative.
See [nine explicit changes of lift](moves.tsv).

![Two representatives and one obstruction](reports/run-20261212T1216Z/representatives.svg)

**Quartic obstruction.** With `8241`, class 0, the lift `080401`
has defect `00000208`. Here $\alpha=1$, so that very same word is
a nonzero obstruction. The correction $h([X])=2Z$, zero on the
other columns, cancels the shear $F^4$ and gives the identity.
The original $F^4$ sends $X$ to $X+2Z$, with IDs `99df` and
`00a2`. The corrected operator sends $X$ to itself, with IDs
`1157` and `001d`. All 1,024 corrections give distinct orbits.

**Quartic control.** With `8124`, class 0, the lift `080110`
is fixed. The zero correction gives $F^4$. The correction mapping
$[X]$ to $2Z$ and the other generators to zero gives the identity
again. Both preserve this lift. Only the first is shear-conjugate
to $F^4$. The [example table](examples.tsv) includes these cases
and the images of all five ambient generators.

## How to read the tables

* The [action table](systems.tsv) records the sizes of $H,S,R$,
  the norm kernel on $H$, the three boundary images and
  $R/\partial R$. An action name gives type and degree followed
  by the images under $P$ of the ordered [quotient generators](prior/bases.tsv).
  Their coordinate weights are $1,2,4,8$ for E and $1,4,8$ for
  M, where the long coefficient uses two bits. Thus `E2-5a48`
  sends the first two generators to the sums of the first and
  third, and second and fourth, respectively.
* [Obstructions](obstructions.tsv) counts classes by action and
  least word in the coset. [Defects](defects.tsv) splits these
  counts by the raw defect of the chosen lift. All matrix words for
  $K$, defects and obstructions use two bits per entry in row order,
  starting at the low end. The obstruction code is the smallest
  unsigned packed word in $D_B+\partial R$. Interpret it together
  with the action. Different words can represent the same obstruction
  before reduction. The same raw word can be zero for one action
  and nonzero for another.
* Class labels, cross codes and ambient codes retain the
  [#7988 convention](https://github.com/isogeny-labs/crypto/blob/7fc24fb342f9acecfed53cb72812ca9df73dbff4/research/genus4_lift_classes_20261212/README.md). The complete
  class table uses the least ambient code in each class. Join its
  `action` and `defect` columns to the correction table to get one
  $K$ per orbit, chosen by least word modulo $\partial S$. Recover
  $h(q_i)$ uniquely from $C(h(q_i),q_j)=K_{ij}$. The `original`
  flag tests membership in $\partial H$. Summary counts aggregate
  this flag over all valid corrections or their orbits as indicated.

## Offline replay

Run with stable Rust and the [pinned Lean distribution](lean-toolchain).
The optional selectors match successive columns of the requested
table. Use leading zeros and lowercase hexadecimal as shown.

~~~sh
sh replay.sh
sh check-lean.sh
sh replay.sh classes E001 8124 4 2
sh replay.sh corrections E2-5a48 00020020
sh replay.sh classes > classes.tsv
sh replay.sh corrections > corrections.tsv
~~~

1. The [native driver](main.rs) checks the [13 pinned inputs](inputs.sha256)
   from [#7988](https://github.com/isogeny-labs/crypto/blob/7fc24fb342f9acecfed53cb72812ca9df73dbff4/research/genus4_lift_classes_20261212/README.md), reads both point
   permutations, and regenerates its 32,928 pairing rows with
   the [published digest](prior/detail.sha256). It compares fixed
   classes, classes with representatives and individual lifts for
   every applicable subgroup with the [earlier table](prior/subgroups.tsv).
   Nonfixed labels must give defects outside $R$. For every fixed
   label, the defects across all representatives must be uniformly
   distributed over a single coset of $\partial R$.
2. The [matrix search](obstruction.rs) enumerates every bilinear
   $K$ for each of 13 quotient actions, computing $\alpha$, $s$,
   $N$ and the three coboundary sets. It counts valid matrices in
   each fiber of $s$, partitions them by $\partial S$ and checks
   membership in $\partial H$. It checks that $s(\partial H)$
   equals the independently computed $\partial R$.
3. The [point-based search](direct.rs) independently enumerates
   all 618,496 generator assignments across the [37 observed
   combinations](direct.tsv) of action and defect, one example
   each. It evaluates the power of each corrected operator on the
   ambient basis, tests the pairing on all generator pairs and
   builds both conjugacy images by composing the point maps. The
   resulting sets agree exactly. [Selected witnesses](witness.rs)
   additionally check both ID systems and all 65,536 ordered pairs
   of points.
4. [Eleven controls](controls.rs) include a nonfixed class,
   the wrong multiplier, a change of representative, the wrong
   conjugating group and a mixed matrix that fails the power test.
   [The script](replay.sh) compares seven small tables byte for
   byte and checks [digests](details.sha256) for 75,008 class
   records and 5,696 correction records shared across classes.
5. [Lean](Obstruction.lean) checks the binary coboundary criterion,
   representative independence, the full conjugacy implication
   under the stated equivariance and surjectivity hypotheses, norm
   identities and arithmetic. The [fresh log](lean-output.txt)
   records dependencies for nine declarations. The complete
   derivation is above. Rust handles the finite enumeration.

This is finite geometry on the two fixed kernels. No discrete-log
solving or inference about ambient varieties is involved. The
research KB executable was unavailable. Direct sources are linked
above.

[Protocol](https://github.com/isogeny-labs/crypto/commit/6119e28008842aacd3c00f03d6a7b746796b44d2) ·
[Source and outputs](https://github.com/isogeny-labs/crypto/commit/6a275701bd713ac38b5a35a696b51dae43ee5f99) ·
[Editable report](reports/run-20261212T1216Z/report.typ).
Run rh1-bb1cde3ab7a93208 used rustc 1.100.1 and Lean 4.35.0 on shared Linux.
