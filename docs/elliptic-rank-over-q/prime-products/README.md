# Rank zero for every finite subproduct of a sequence of primes

Consider $E_n:y^2=x^3-n^2x$ over $\mathbb Q$. The following is a
restricted-family argument for review.

**Claim.** There is an increasing sequence of primes such that for every
nonempty finite choice of $k$ of them, their product $n$ satisfies

$$
\operatorname{rank} E_n(\mathbb Q)=0,\qquad
\dim_{\mathbb F_2}\bigl(\operatorname{Sel}_2(E_n)/E_n(\mathbb Q)[2]\bigr)=2k.
$$

One sequence works for all choices, including nonconsecutive primes.
The construction can also start from any finite set satisfying the
hereditary condition below. The four-prime example at the end gives
a concrete starting set.

**Verification boundary.** [Products.lean](Products.lean) proves the
implication from three explicit arithmetic inputs. The arguments below
for `Selection`, `LastColumn` and `Arithmetic` remain outside Lean.
They need independent mathematical review. There is no claim of novelty
or of a uniform bound for all curves.

## What the certificates mean

Write $n$ for the product of a finite set $S$. The base conditions are

* every $p$ in $S$ is prime, $p\equiv1\pmod{16}$ and
  $2^{(p-1)/4}\equiv-1\pmod p$,
* for distinct $p,r$ in $S$, $p$ is a nonzero square modulo $r$.

A column for $p$ is a primitive positive integral triple $(a,b,c)$ with

$$
 c^2=p a^2+(n/p)b^2,\qquad
 (c/\ell)=+1\quad\text{for every prime }\ell\mid n.
$$

Parentheses denote Legendre symbols. A certified set satisfies the base
conditions and has a column for each prime. A hereditary set has every
subset certified. The empty set satisfies these conditions vacuously.

### Arithmetic input 1. From certificates to ranks

Take $d_i=p_i$ in [Wang, §3.3](https://arxiv.org/pdf/1511.03810#page=12).
Here $h_j(p)$ denotes the $j$-rank of the class group of
$\mathbb Q(\sqrt{-p})$ for $j=4,8$.
The one-prime Rédei matrix vanishes, hence $h_4(p)=1$
[by the formula preceding Lemma 4](https://arxiv.org/pdf/1511.03810#page=13).
The quartic sign in the base conditions gives $h_8(p)=0$ by
[Theorem 3, (5) and (7)](https://arxiv.org/pdf/1511.03810#page=17),
since $(p-9)/8$ is odd. This also covers the rank conclusion for singletons.

For $k≥2$, choose any $k-1$ certified columns. Use the dependent last
column as prescribed by Wang, as justified below. The entries of $A^*$
are the additive symbols of $c_j$ at $p_i$, all zero. Thus $A^*$ is
symmetric and $A^*+D^*=I$. [Wang, Theorem 4 and (4.8)](https://arxiv.org/pdf/1511.03810#page=24)
give rank zero. The ordinary Monsky matrix also vanishes, by the pair
conditions and the supplementary laws at $2$ and $-2$.
[Monsky's formula as stated in Wang §2.1](https://arxiv.org/pdf/1511.03810#page=3)
then gives pure dimension $2k$. See also the
[formal matrix argument in PR #8607](https://github.com/isogeny-labs/crypto/pull/8607).
These arithmetic identifications constitute `Arithmetic`.

### Arithmetic input 2. The missing column

For a singleton $q$ take $(4,4q-1,4q+1)$. For two or more primes,
order the new prime last. [Wang §3.3](https://arxiv.org/pdf/1511.03810#page=13)
chooses this last column by composition so the row sums of $A^*$ vanish.
Here is more detail for this use of [Proposition 5](https://arxiv.org/pdf/1511.03810#page=11).

For disjoint nonempty factors $d,e$ of $n=def$ with $f>1$, let
$c_1^2=d a_1^2+ef b_1^2$ and $c_2^2=e a_2^2+df b_2^2$. Then

$$
(c_1c_2)^2=de(a_1a_2-fb_1b_2)^2+f(ea_2b_1+da_1b_2)^2.
$$

Neither coordinate can vanish since $de,f$ are squarefree and exceed one.
Take absolute values. The primitive normalization divides the third
coordinate by a square, as in Wang's proof for coprime factors and no
powers of two. To see this, put $w=\sqrt{-n}$. Multiply
$d a_1+b_1w$ and $e a_2+b_2w$. Their product has coordinates $de$
times the first displayed linear combination and the second combination.
A prime dividing the common content divides $c_1c_2$, so is prime to $n$.
It is odd, since a primitive solution with both coefficients $1$ modulo
four has odd hypotenuse. At such a prime $l$ each input with $l\mid c_i$
has both coordinates units modulo $l$ by primitivity and its equation.
Thus $-n$ is a nonzero square modulo $l$ and splits over $\mathbb Q_l$.
In the two components the valuations of each input are $0$ and
$2v_l(c_i)$ in some order, by the norm and primitivity. If $l\nmid c_i$
both valuations are zero. The product has even valuations in both
components. Their minimum equals the valuation of the coordinate content
because the change of basis has determinant a unit at $l$. This proves
the square assertion.

The normalized third coordinate therefore retains symbol $+1$ at every
prime dividing $n$. Iterate until the factor is $n/q$ and interchange
the first two coordinates to obtain the column for $q$. For a single old
prime the interchange alone suffices. This proves the rule used as
`LastColumn` without a choice-independence assumption.

### Arithmetic input 3. Choosing one prime for every old subset

Fix a hereditary finite set $S$ and choose one column for each $p\in U$
for every $U\subseteq S$. Write $N=\prod_{p\in S}p$.
The following argument needs only the base conditions on $S$ and the
given columns. Construct a finite Galois extension $K/\mathbb Q$ as the
normal closure of the compositum of

1. $\mathbb Q(\zeta_{16})$,
2. the narrow ray class fields of $F_p=\mathbb Q(\sqrt p)$ for modulus
   $8N\mathcal O_{F_p}$ with both real places, for all $p\in S$,
3. $F_p(\sqrt{c+a\sqrt p})$ for every chosen column.

**Compatibility at 2.** Each $p$ splits at 2 since $p\equiv1\pmod8$.
Consequently at every embedding into an algebraic closure of $\mathbb Q_2$
the completion of each $F_p$ is $\mathbb Q_2$. Ray class extensions
are abelian over $F_p$. The third group of fields gives at most quadratic
local extensions. All conjugates have the same abelian property, as does
the cyclotomic field. Thus each completion of $K$ at 2 is abelian over
$\mathbb Q_2$.

No such completion contains a fourth root of 2. Indeed it contains
$i$ and $u=\sqrt2$. The local subfield generated by them is biquadratic
since $-1,2,-2$ are nonsquares in $\mathbb Q_2$ (unit criterion and
odd valuations). Lift the automorphism reversing $u$ and the one fixing
$u$ but reversing $i$ to commuting automorphisms $\sigma,\tau$.
If $a^2=u$, then $\sigma(a)/a=\pm i$. Since $\tau(a)=\pm a$,
commutativity forces $\tau$ to fix this ratio, a contradiction.
The field calculation is `abelian_obstruction`. Local splitting and the
surjectivity of Galois restriction are used outside Lean.

**Frobenius choice.** It follows that $L=K(\sqrt[4]2)$ is quadratic
over $K$ and Galois over $\mathbb Q$. The nonidentity element of
$\operatorname{Gal}(L/K)$ is central in $\operatorname{Gal}(L/\mathbb Q)$
because its subgroup is normal of order two. By
[Chebotarev, Milne Theorem 3.23](https://www.jmilne.org/math/CourseNotes/CFT.pdf#page=173),
take a prime $q$ with this Frobenius larger than all old primes and all
chosen $b$ values. Then $q$ splits completely in $K$, so $q\equiv1$
modulo 16. Frobenius negates every fourth root of 2. Reduction modulo
a prime over $q$ gives $2^{(q-1)/4}=-1$ in the residue field.

**Norm and residue conditions.** By [ray class reciprocity, Milne
Theorem 0.5](https://www.jmilne.org/math/CourseNotes/CFT.pdf#page=14),
a prime of $F_p$ above $q$ has a totally positive generator
$x+y\sqrt p\equiv1\pmod{8N\mathcal O_{F_p}}$. Since the integer ring
has basis $1,(1+\sqrt p)/2$, the coefficients are integers with
$x\equiv1$ and $y\equiv0$ modulo $4N$. Conjugate if needed to take
$y>0$. The norm is $q=x^2-py^2$, so $x>0$, $\gcd(x,y)=1$ and neither
coefficient vanishes modulo $q$. In particular $q\equiv1\pmod p$ and
$p$ is a square modulo $q$, giving both pair conditions. Quadratic
reciprocity for the Jacobi symbol gives

$$
(x/q)=(q/x)=(-p/x)=(x/p)=1,
$$

using $x\equiv1\pmod{4p}$. Finally both $c+a\sqrt p$ and its conjugate
reduce to squares modulo $q$ by complete splitting. This proves all
clauses of `Lift` simultaneously. The empty initial set uses just the
cyclotomic field and the same Frobenius choice. This is the argument
for the hypothesis `Selection`.

## Machine-checked steps

All declarations below are in [Products.lean](Products.lean) under
`EllipticRank.Products`. Every row passed the local Lean audit.
The three arithmetic inputs above are theorem arguments, so they do
not appear in the axiom reports.

| Declaration | Hypotheses and conclusion |
|---|---|
| `abelian_obstruction` | Commuting field automorphisms with the indicated actions rule out a square root of $u$. |
| `norm_identity` | A lift sends $(a,b,c)$ to $(ax+cy,b,cx+pay)$ on the new conic. |
| `primitive` | For a prime $q$ and lift with $q\nmid b$, the transported triple stays primitive by the adjugate identity. |
| `new_residue` | At the fresh prime, $z=x/y$ satisfies $z^2=p$ and $c'=x(c+az)$ is a nonzero square. |
| `transport` | The ray congruences preserve the old symbols, giving a full column on the enlarged subset. |
| `Base.subset` | The base conditions pass to subsets. |
| `extend` | From `Selection` and `LastColumn`, every hereditary set admits a larger new prime preserving heredity. |
| `infinite_family` | From the same inputs, recursion from the empty set produces a strictly increasing sequence with every finite image certified. |
| `all_products` | With `Arithmetic` as well, the rank and pure dimension have the claimed values on every nonempty finite product. |

## Independent checks and failure conditions

[controls.c](controls.c) checks the 15 nonempty subproducts of
$17,1361,3617,3707633$. PARI's `qfsolve` supplied conics for nonsingletons.
C checks primality, the base conditions, all 32 primitive conics and
80 higher symbols using checked integer products. It rejects a changed
hypotenuse and a doubled triple in each case. The pair $17,433$ passes
the base conditions but $199^2=17\cdot48^2+433$ gives a nonsquare at
17. This failed certificate alone implies no rank conclusion.
A separate transport from $17$ to $17\cdot385153$ checks both square
roots and rejects a mixed sign. The four-prime list is certified directly,
without asserting that its order comes from the ray class construction.

[rank.gp](rank.gp) independently runs PARI `ellrank` on each rational
model. All 15 intervals are $[0,0]$. These finite checks cannot validate
the infinite selection step. A failure of local compatibility, primitive
normalization or the arithmetic transfer would invalidate that argument.

From this directory use a prepared Mathlib checkout at
`56a005855ea17e0b0958f73ec801ae140b0a1679`, Lean 4.35.0, a C11 compiler
and PARI/GP. Outside the lab omit the `exp build --` wrapper.

```bash
set -o pipefail
sha256sum -c SHA256SUMS
exp build -- bash verify.sh /path/to/mathlib4 | diff -u verification.log -
```

[verify.sh](verify.sh) compares every theorem's axiom report against the
source declaration list. Only `propext`, `Classical.choice` and
`Quot.sound` are allowed. See [the transcript](verification.log).

## Scope

There is no coverage argument for arbitrary primes, arbitrary twists or
general elliptic curves. This family isolates how a nondegenerate Cassels
pairing can eliminate all apparent rank from a growing elementary bound.
[PR #8608](https://github.com/isogeny-labs/crypto/pull/8608) explains why
the raw Selmer ranks through a fixed depth cannot bound rank uniformly
across the full twist family. Uniform boundedness over the rationals remains open.
