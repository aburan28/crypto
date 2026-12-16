# Exact product evaluation without expanding all the sums

Fix the [ordinary input family](FAMILY.md). Write E as Y²=X³+aX+c. A sum list contains ordered words. Distinct words may yield the same point. For two such lists C,D define the value

    Φ(t) = ∏_{P in C, Q in D} n(t,P+Q),
    n(t,z) = (x_t−x_z)²−ν(y_t−y_z)².

Use the pair (0,0) for infinity **in this key only**. It cannot be a finite point on the curve, since that would give two-torsion in an odd-order group. Choose a quadratic nonresidue ν in F_p by sampling and Euler's criterion, expected polynomial bit work. A factor is zero exactly at equality, even when one point is infinity. Equivalently n is the norm of the difference of keys κ(t)=x_t+ωy_t in F_{p²}, ω²=ν. A sign error at a nonzero ordinate gives a nonzero norm. There is no field-degree growth with the list size. One can evaluate Φ entirely over the base field.

**Claim.** Given the lists, one can evaluate this exact product in (|C|+|D|+1) poly(b) bit operations and space when their lengths have O(b) bits, with no table of |C||D| sums. For a product on an even number of shared slots, splitting them equally gives a square-root saving over direct factor enumeration. This is an adaptation of the product and multipoint idea in [Bernstein, De Feo, Leroux and Smith](https://arxiv.org/abs/2003.10118). The lists here can contain arbitrary rational points. They are not assumed to be a progression of multiples or a kernel of an isogeny.

## Rectangles with no equal abscissas

For a fixed finite P=(α,β) and variable finite Q=(X,Y) use the coordinate ring

    F_p[X,Y] / (Y²−X³−aX−c).

Put δ=X−α, η=Y−β, G=η²−(α+X)δ² and J=η(αδ²−G)−βδ³. When δ≠0 the addition law gives coordinates G/δ² and J/δ³. For target key (s,t₀) the norm factor is therefore

    ((sδ³−Gδ)² − ν(t₀δ³−J)²) / δ⁶.

On a rectangle of finite lists L,R where all cross abscissas differ, multiply these numerators over L by a balanced tree, reducing to A(X)+Y B(X) at each node. Multiply the denominators as well. Evaluation on R requires three ordinary univariate multipoint evaluations and then scalar products and divisions. A zero numerator causes a zero result, with no ambiguity from denominators. The degree growth is linear in the number of factors. Assign X weight two and Y weight three. Reduction never increases weighted degree and each factor starts with bounded weight.

Repeated abscissas on one side are allowed. A remainder tree can evaluate with repeated leaves since it divides by monic polynomials and needs no interpolation inverse. Alternatively evaluate once per distinct abscissa and reuse for its at most two ordinates and all copies. Degree-j univariate products cost j poly(b) bits here. For example use [fast finite-field multiplication](https://arxiv.org/abs/1407.3361) or pack coefficients with 2 ceil(log₂ p)+ceil(log₂(j+1))+O(1) bits of spacing for integer convolution. Reversing monic divisors and doubling the precision of a reciprocal by g↦g(2−fg) gives division with the same cost up to logarithmic factors. Products and remainder trees have logarithmic depth. All logarithms of lengths are O(b). Thus work and stored coefficients, including every intermediate, are bounded by (|L|+|R|) poly(b) in bits.

## All exceptional pairs

Aggregate copies by point for counting exceptional pairs. Pairs with infinity use the group identity and multiplicity powering. Count infinity paired with itself once. Equal abscissas of two finite points give either opposites, summing to infinity, or a genuine tangent. Handle each by the actual group law. The total number of **distinct** equal-abscissa pairs is linear and multiplicities have O(b) bits. No derivative or coprimeness assumption about an input product is needed.

For the rest, recursively split both finite lists by the next high bit of their abscissas. At each common prefix use two rectangles of unequal next bit and recurse only on the two equal-bit parts. Every unequal pair occurs at its first differing bit. At a fixed level the total rectangle side lengths are at most |C|+|D|. There are O(b) levels. This proves the claim including partitioning. The empty product is one.

## Intersection and recovery

For a residual u, use C and D as the two sides of the entire ordered word. Φ(u)=0 exactly when C meets u−D. Search for the first word by bisecting the ordered C interval, testing a left half against all D. Then bisect D for the chosen C. At most 1+ceil(log₂ |C|)+ceil(log₂ |D|) product tests suffice for nonempty lists. This includes the initial negative case. Ties use the original order, including when identical point values have different addresses. To obtain a bounded number of further words traverse the same binary tree, paying at most linear overhead in its depth per extra leaf. No factoring is needed.

One can instead build a monic product tree on the κ keys of D in the quadratic extension. For each u evaluate its root at κ(u−P) for P in C. Choose the first vanishing P and descend the D tree using zero tests. This computes the same accepted words, although the nonzero products need not have the same value. Evaluating that root at all left keys can use a single multipoint call. [The panel program](recover34.py) uses this variant with schoolbook arithmetic and checks selected norm values against the first algorithm.

A different comparison sorts the right sums by the **original compressed point code** and retains the first index for each key. For every u traverse the left words and perform exact lookups of u−P, returning the first pair. Sorted merging also works with sequential storage. This uses no function value over a finite field. It is the sharp equality comparison used to check the algebraic strategy. The [ledger](COSTS.md) prices both.

## A stronger obstruction for these exact values

Let A contain a≥1 words, with multiplicity, and use f(t)=∏_{z in A} n(t,z). On the curve away from infinity it is a rational function with a unique pole at infinity of order 6a. Indeed x and y have pole orders two and three there, and the ordinate square has nonzero leading coefficient. One can also see the orders in the projective chart at infinity where the local parameters X/Y and Z/Y have orders one and three. The patch at infinity changes just its evaluation there.

Restrict the columns f(u−y) to any n distinct shifts. Even with at most F arbitrary changed entries per column, their base-field rank is at least

    min(n, floor((r−1)/(6a+1+F))).

For a nonzero combination involving t columns, the rational translates have distinct poles, so no used pole cancels. The combination has pole degree 6at, hence at most that many zeros counting multiplicity, by equality of zero and pole degrees on the complete smooth curve. A linear dependence of the evaluations gives at least r−t(1+F) true zeros after allowing the patched and corrupted coordinates. For t≤floor((r−1)/(6a+1+F)) this is impossible. Thus every such subset is independent. A single large pole degree by itself would not furnish this rank estimate. Distinct translations and enough actual evaluation rows are essential.

For balanced actual pools the bound is √r/poly(b) at even arity and at least that scale when A is the smaller half, even with F=O(a). This is a statement about representing the actual product values by separated linear features. Replacing them by another test preserving only the zeros can destroy the pole calculation. [The general translation theorem](RANK.md) allows arbitrary functions of the difference on a specified family.
