# Can rational halves at one denominator depth bound rank over Q?

A finite arithmetic test can be formulated on **every integral short Weierstrass model**, including at bad reduction at 2. The proposed asymptotic is a paper argument with conditional Lean verification. The uniform lower bound it would need is open. There is no claim of an algorithm to determine when the test has stabilized.

## Rank criterion

Write E for y² = x³ + Ax + B over Q with A,B integers and 4A³+27B² nonzero. For a rational x = a/b in lowest terms with b positive set

    H(x) = max(|a|, b),        depth(x) = v₂(b)/2.

For each positive integer n, let Cₙ be the number of affine **rational points** on E satisfying

    depth(x) = n,             H(x) ≤ 2^(4^n).

Count both signs of y. The set is finite. Let Dₙ count those points for which the polynomial

    Fₓ(u) = u⁴ − 2Au² − 8Bu + A² − 4x(u³+Au+B)

has a rational root u of depth n−1. Count each point once. No group basis or Selmer data occurs in this test. It asks about a specific rational lift of a point, information missing from the [descent dimensions](../selmer-tower/README.md).

For a fixed curve of rank r ≥ 2 the proposed formula is

    Cₙ > 0 eventually,        lim Dₙ/Cₙ = 2^(1−r).

If r ≤ 1 then Dₙ = Cₙ eventually, possibly both zero. For each fixed **integer b ≥ 1**, the following are equivalent given the arithmetic realization below.

1. Every elliptic curve over Q has rank at most b.
2. For each model above there are arbitrarily large n for which **4 Cₙ ≤ 3 · 2^b Dₙ**.
3. For each such model that inequality holds at all sufficiently large n.

Indeed, if r ≤ b the limit in the higher-rank case is at least 2/2^b. If r ≥ b+1 it is at most 1/2^b. The threshold 4/(3·2^b) is strictly between them. A short rational model exists in characteristic zero, and rescaling x and y by suitable squares and cubes clears denominators. The starting depth may depend on the model. Condition 2 permits a sparse subsequence depending on the curve.

**What this leaves open.** A positive constant independent of the curve bounding Dₙ/Cₙ from below along some unbounded subsequence on every curve of rank at least two would suffice. Equivalently one can use the displayed inequality for all curves without dividing by Cₙ. No such constant is estimated here. The classical height count in the proof has a curve-dependent leading coefficient that cancels. A mere average over curves would leave the worst cases unresolved.

## Arithmetic realization for review

### Local coordinates and actual rational halves

Use the formal parameter z = −x/y near the identity O. On the given integral equation, v₂(x)<0 forces 2v₂(y)=3v₂(x), so v₂(z) is the depth. The converse follows from the Laurent expansion at O. Work sufficiently deep in the formal neighborhood. For clarity the Weierstrass equation need not be minimal at 2. In the chart w = −1/y one has

    w = z³ + Azw² + Bw³.

The partial derivative with respect to w of the left side minus the right side is 1 at the origin. The resulting integral series starts with z³. For points with negative x valuation both z and w are small, and the implicit solution is unique there. The group law is analytic at (O,O) on the smooth generic fiber. After shrinking the chart if needed, it is given by the formal group law. These facts use the parameter expansion and formal addition in [Silverman, §§IV.1–2](https://www.math.ens.psl.eu/~obenoist/refs/Silverman.pdf#page=131). We only use the chart at O. In particular, no assertion about the group of points of the possibly singular reduced plane cubic is needed.

Choose a fixed sufficiently deep open subgroup U over Q₂ where the formal logarithm identifies the depth-j filtration with 2^j Z₂. The logarithm has linear coefficient one and restricts to an isomorphism on each sufficiently small ball by [Silverman, Theorem IV.6.4](https://www.math.ens.psl.eu/~obenoist/refs/Silverman.pdf#page=150). Put G = E(Q) ∩ U. The group E(Q₂) is compact by projectivity, so U has finite index. Thus G is free of rank r by Mordell–Weil and injects under the logarithm into Q₂. Only rational points are counted.

For all sufficiently large n every point of depth n is in G. Doubling on G is injective and raises depth exactly one. The [duplication formula, III.2.3](https://www.math.ens.psl.eu/~obenoist/refs/Silverman.pdf#page=72) gives Fₓ(u)=0 for a half (u,w). Conversely if y²=f(x) with f(t)=t³+At+B and y≠0, a rational root recovers the rational ordinate

    w = ((3u²+A)(u−x) − 2f(u))/(2y).

Squaring the numerator and subtracting 4f(x)f(u) gives (u−x)²Fₓ(u). Hence w²=f(u). If w were zero, Fₓ(u)=0 would force f′(u)=0 too, contradicting nonsingularity. The two tangent equations then give [2](u,w)=(x,y). At positive depth y cannot vanish since a rational root of the monic integral cubic is integral.

Consequently Dₙ counts exactly the Q in G of depth n−1 for which H(x([2]Q)) ≤ 2^(4^n). An unrestricted rational half can be outside the chart. The prescribed root depth matters. For r = 0 the deep sets are empty. For r = 1 write G = ZP. The depth of a nonzero multiple kP equals the depth of P plus v₂(k), so every sufficiently deep point has the required half.

### Representing every residue by a small translation

Assume r ≥ 2. Choose a basis of G with a point P of least logarithm valuation a among the basis elements, and another basis point Q. Divide the logarithm by log(P), obtaining an injective additive map λ into Z₂ with λ(P)=1. For n > a, set M = 2^(n−a+1). Exact depth n is precisely the single class M/2 under λ mod M. Depth n−1 uses M/2 as modulus and M/4 as residue.

For any fixed power of two J and all sufficiently large moduli m in this sequence, put W=m/J. Write s for the least residue of λ(Q) modulo m. The J+1 values si mod m, 0 ≤ i ≤ J, are separated in ordinary integer distance by at least J². Otherwise two values would differ by some b with 0 ≤ b < J². For each fixed i ≠ j and b, the nonzero point (i−j)Q−bP has nonzero logarithm by independence. Thus the congruence fails at all sufficiently large m. Only finitely many triples occur.

Two values fall in the same one of J intervals of width W. Their positive difference d satisfies J² ≤ d < W. For any target 0 ≤ t < m, divide t by d to get t = h d + x. Then hJ ≤ W and x < W. If the indices giving d are i and j, the point xP + hiQ − hjQ maps to t. All three nonnegative coefficients are at most W. This argument takes J fixed first, with no assumption on the speed of 2-adic approximation.

### From unrestricted counts to a single class

Let ‖P‖² = 2 ĥ(P)/log(2) using the natural-log canonical height. This is a Euclidean norm squared on G tensored with R and differs from log₂ H(x(P)) by a bounded amount for P≠O, by [Silverman, VIII.9.3 and VIII.9.6](https://www.math.ens.psl.eu/~obenoist/refs/Silverman.pdf#page=263). The cutoff on points corresponds to norm radius R=2^n up to a bounded additive error. The cutoff on their halves uses radius R/2 with bounded error because ‖[2]Q‖=2‖Q‖.

Fix a small ε > 0. For a window of radius T equal to R or R/2 let L,U be the unrestricted sets of G in balls of radii (1−ε)T and (1+ε)T. Include O. Let C be the desired single residue class subject to its actual height cutoff. The ratio m/T is constant in both windows. Choose J large enough that all the translations above have norm at most εT/2 by the triangle inequality. For large n the remaining margin absorbs the bounded height error. Thus

    |L| ≤ m |C| ≤ |U|.

For the left inequality, translate each member of L into the desired class and record its residue shift, giving an injection into the product of the labels with C. For the right inequality, add a representative of each label to all members of C. Different labels yield disjoint sets inside U.

The number of G points of norm at most T is asymptotic to v T^r for a positive constant v. Indeed a bounded fundamental parallelepiped tiles the space, and the union of cells centered at these points contains and is contained in balls with radii differing from T by a constant. Divide volumes by the cell volume. Taking n large, then ε arbitrarily small, gives

    Cₙ ~ v R^r / M,         Dₙ ~ v (R/2)^r / (M/2).

More precisely, for any positive integer K choose ε so that ((1+ε)/(1−ε))^r < (K+1)/K. The two unrestricted volume comparisons in `Stage` follow for all sufficiently large n. This yields the interpretation of `Realized`. Only unrestricted balls entered these comparisons, so no equidistribution assumption on individual classes is required.

## What Lean checks

All declarations are in [Shell.lean](Shell.lean) under `EllipticRank.Shell`. The definitions `Model`, `depth`, `points`, `successes` and `passes` use actual rational coordinates and the displayed integer height bound. The rank function and the arithmetic interpretation of `Realized` are explicit inputs. The construction of the formal group, Mordell–Weil, the comparison with the canonical height, the unrestricted volume estimate and their assembly into the windows have **not** been formalized here.

| Lean declarations | Inputs and checked consequences |
|---|---|
| `half_ordinate`, `root_iff` | A point with y≠0 and the nonsingularity condition at u. Rational root is equivalent to the two tangent equations for a rational half. |
| `eventual_dist`, `separation` | Independent directions and eventual distinction of each pair of points imply the finite separation test. The latter gives the required residue gaps. |
| `small_shift`, `translates` | A separated slope at modulus JW gives all labels using coefficients at most W. |
| `cell_bounds`, `Window.bounds` | The margin conditions on a height window give both injections and both cardinal inequalities. |
| `fraction` | For every K≥1 and r≥2, `Realized` gives positive Dₙ and both bounds K/(K+1) ≤ 2^r Dₙ/(2 Cₙ) ≤ (K+1)/K for all sufficiently large n, expressed by cross multiplication. |
| `threshold`, `criterion`, `uniform_iff` | K=5 suffices to separate consecutive ranks. The eventual test and equivalence with arbitrarily large passing depths hold given `Realized`. |

## Independent finite checks

[controls.c](controls.c) sweeps intervals to check 8,631,552 targets for 5,430 separated slopes, without using the proof's chosen difference. Ten collapsed-direction cases miss targets. It then enumerates three synthetic ellipsoids at ranks two through four with coherent 2-adic directions. Removing a parity condition on the first free coordinate makes the test accept a bound one too small in all three cases. These models test the counting argument only.

[roots.gp](roots.gp) uses exact PARI rational arithmetic, computes all rational roots of the quartic and doubles the recovered points independently. It samples signed combinations from the indicated finite coefficient boxes and retains depths three through eight satisfying the height cutoff. Samples are not complete height balls and cannot estimate the limiting fractions. On y²=x³−4x+1, eight samples have a rational half only at the wrong depth. All 42 samples on the twist by 41 have a matching half. On y²=x³−112x+400, 46 of 72 samples have no rational root. These tests do not require saturation of the chosen generators.

With cached Mathlib at `56a005855ea17e0b0958f73ec801ae140b0a1679`, Lean 4.35.0, C11, PARI/GP and Bash, run from this directory

```sh
set -eo pipefail
sha256sum -c SHA256SUMS
exp build -- bash verify.sh /path/to/mathlib4 | diff -u verification.log -
```

Omit the host wrapper `exp build --` elsewhere. The [script](verify.sh) checks 12 axiom reports against propext, Classical.choice and Quot.sound, then reruns the independent tests. See the [transcript](verification.log).
