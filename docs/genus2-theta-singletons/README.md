# When a smooth genus-two theta divisor has one rational point

16 December 2026 · T-883 · [Illustrated report](report.pdf) · [Census output](census.txt)

Over an odd prime field $\mathbb F_p$, a smooth geometrically irreducible
genus-two theta curve can have exactly one rational point **precisely for
$p=3,5,7,11$**. For example, over $\mathbb F_5$ the smooth completion of
$y^2=x^5-x+2$ has only the point at infinity. For every rational $x$ the
right side equals the nonsquare 2, and its derivative is $-1$. [pcc:unverified]

This gives a smooth example for the [geometric distinction in #8462](../genus2-theta-audit/README.md#what-the-geometry-implies).
For a genus-two curve $C$ with point $P$, the standard theta divisor
$W_{g-1}=W_1$ in its Jacobian is the image of $Q\mapsto[Q-P]$.
The [Abel map is a closed immersion](https://www.jmilne.org/math/xnotes/JVs.pdf#page=7)
and this divisor gives the [canonical polarization](https://www.jmilne.org/math/xnotes/JVs.pdf#page=24).
Thus the theta divisor is isomorphic to $C$ over the base field.
If $P$ is the only rational point, its image is the identity. Over the
algebraic closure the divisor is still a curve. The count concerns this
whole divisor and its rational translates. It says nothing about the
domain of a quotient of sections. [pcc:unverified]

## A field-size bound and the last prime

For any smooth projective geometrically irreducible genus-two curve over
$\mathbb F_q$, the [Hasse–Weil bound, Corollary 7.2.1](https://math.mit.edu/~poonen/papers/Qpoints.pdf#page=220)
gives $\#C(\mathbb F_q)\ge q+1-4\sqrt q$. A single point requires $q\le16$.
This implication includes extension fields. The classification here covers
only the odd primes below that cutoff. [pcc:unverified]

There is an independent exclusion for 13. [Serre's formula, Theorem 5 in
Perret, p. 265](https://jtnb.centre-mersenne.org/item/JTNB_1991__3_2_261_0.pdf#page=6)
gives the genus-two maximum $N_{13}(2)=13+2\cdot7-1=26$ because
$13=3^2+3+1$, $m=\lfloor2\sqrt{13}\rfloor=7$ and
$2\sqrt{13}-7<(\sqrt5-1)/2$. Above each rational point of the projective
line a double cover and its quadratic twist have two rational points in
total. A branch fiber contributes one on each curve, and a split pair on
one gives an empty fiber on the other. A curve with one point would
therefore have a twist with $2(13+1)-1=27$ points. [pcc:unverified]

## Why the finite check covers every candidate

Every genus-two curve in odd characteristic has a canonical degree-two
map to the projective line. Indeed the canonical system has degree two
and dimension one, and Riemann–Roch gives just one independent canonical
section vanishing at any chosen geometric point. The system is base
point free. Its involution is rational, so it fixes a unique rational
point if there is only one. This makes that point a branch point upstairs.
Move its image to infinity by a rational change of coordinate.
[Howe, §2](https://antsmath.org/ANTSXVI/papers/Howe.pdf#page=4) describes the
separable double-cover model and its branch set. With one of the six
branch values at infinity we get $y^2=f(x)$ of degree five. For leading
coefficient $a$, the substitution $x=aX,\ y=a^3Y$ makes the quintic monic.
[pcc:unverified]

Conversely, every squarefree monic quintic defines a smooth, geometrically
irreducible genus-two curve on completion. It has five simple finite
branch points over the algebraic closure and one at infinity, giving genus
two by Riemann–Hurwitz. In coordinates $u=1/x,\ v=y/x^3$ the equation
starts with $v^2=u+O(u^2)$, so the point at infinity is rational and
smooth. The remaining rational points are exactly the affine pairs counted
below. [pcc:unverified]

| $p$ | Monic quintics | Squarefree | With one point among squarefree | Example $f(x)$ |
| ---: | ---: | ---: | ---: | --- |
| 3 | 243 | 162 | 9 | $x^5+2x+2$ |
| 5 | 3,125 | 2,500 | 32 | $x^5+4x+2$ |
| 7 | 16,807 | 14,406 | 42 | $x^5+x^3+5x^2+5x+5$ |
| 11 | 161,051 | 146,410 | 11 | $x^5+7$ |
| 13 | 371,293 | 342,732 | 0 | None |

The table counts equations. Isomorphic models can appear repeatedly.
The [standalone test](check.rs) enumerates all five free coefficients.
It checks $\gcd(f,f')=1$ against a sieve marking every monic $d^2h$ with
$\deg d$ one or two, the only possible degrees for a repeated irreducible
factor. On each smooth model it compares Horner evaluation and a table
of square roots with direct substitution of all affine pairs. It checks
the smooth totals $p^5-p^4$, the one-point counts and the first examples.
[pcc:unverified]

## Reproduce from the repository root

```sh
work=$(mktemp -d)
exp build -- rustc --edition 2021 --test -Dwarnings -O -C overflow-checks=yes \
    docs/genus2-theta-singletons/check.rs -o "$work/check"
exp compute -- "$work/check" --nocapture
```

## Visual record

![Counts by prime and the Abel image over five](counts.svg)

T-883, 16 December 2026. The [five rows](census.txt) record the exhaustive
counts for 552,519 equations on the shared CPU host. Rust 1.98.1 debug and
optimized tests agreed. No sampling or timing comparison is involved.
The earlier [audit](../genus2-theta-audit/README.md), curve diagrams, IC
scoreboard and performance graphs have no series for these counts.
[pcc:unverified]

The [report source](report.typ) embeds the editable [SVG](counts.svg).
From this directory, with the Typst 0.15.2 Python wheel installed, run

```sh
python3 -c "import typst; typst.compile('report.typ', output='report.pdf', timestamp=1797408000)"
```
