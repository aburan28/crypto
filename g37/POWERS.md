# An intermediate power is expensive across every balanced cut

Consider the actual masked grid, with the [complete projective law](PROJECTIVE.md), any binary addition tree on the points and −u, and any nonzero rescalings at individual input entries. Let Z be the last output coordinate before the Fermat power. Consider forming Z^(p−1) by an addition chain of pointwise multiplications starting at Z. Repeated squaring, reused powers and the transposition of a final pairing against a known intermediate all motivate this model.

**Claim.** With high probability over shared pools and masks in the growing regime, any such chain passes through a single power whose tensor, flattened across **any** partition of the ℓ slots with both parts of size at least ℓ/3, has rank at least r^(1/12−o(1)). The partition can differ from any cut in the point-addition tree. This holds simultaneously for every residual, even one with no solutions, and every shared mask. If a representation changes an arbitrary fraction η≤1/16 of that intermediate tensor's entries, the same proof gives a lower bound up to constants of

    min(r^(1/12−o(1)), 1/η)

with the second term omitted at η=0. Rank is over the base field or any extension. The subpower loss can absorb constants.

Thus explicitly storing a sum of separated tensors across some balanced cut at **each** power cannot stay of size N^O(1) poly(b) with exact intermediate values. This applies also to tree tensor networks with bounded branching three and a single slot at each leaf, since a balanced edge gives rank at most its bond dimension. A path order gives a balanced prefix. A general tensor graph only pays for the product of crossing dimensions, which can be huge with just O(b) Boolean edges. The argument does not force Ω(ℓ b) edges. It does not require a correct response on each empty prefix as in [G36](../g36/HASSE.md), but it requires representing intermediate powers before the full trace.

## Algebraic lemma on a curve

Over the algebraic closure take a line bundle of degree D≥1 on the elliptic curve, and nonzero sections f₁,…,f_s, no two proportional. Suppose eD<p. If their e-th powers have a minimal dependence of length t then

    e ≤ (t−2)tD.                                                (1)

Here are details of the Wronskian argument, including the characteristic issue. Compare the general method of [Wronskians in positive characteristic](https://swc-math.github.io/notes/files/98Wangwronskian.pdf). Put k=t−1. Use any k sections from this dependence **after powering**. They are independent. Take derivatives of orders 0 through k−1 by the vector field dual to η=dx/(2y), everywhere regular and nonvanishing. In a local frame take the determinant of these derivative rows. A change of frame multiplies each function by a common unit, so the Leibniz rule changes the rows triangularly. The determinant is a section of the k-th tensor power of the e-th bundle, degree keD. Using a different omitted column just rescales it by a nonzero constant by minimal dependence.

This section is nonzero. At a point, eliminate leading coefficients by constant column operations to get distinct vanishing orders a_i between 0 and eD. In a parameter the determinant has leading coefficient proportional to the determinant of falling factorials (a_i)_j for 0≤j<k, a Vandermonde nonzero since eD<p. The field of constants of differentiation in characteristic p is therefore harmless at this bounded degree. This proof uses ordinary derivatives only in the stated range.

At each point write v_i for the vanishing order of f_i in its unpowered frame, omitting a column of smallest v_i at that point. A derivative row reduces an order by at most k−1 and all terms remain regular. The determinant order is at least

    e (Σ_i v_i − min_i v_i) − (k−1) · #{i : v_i>0}.

Let g be the degree of the common zero divisor with these minimum multiplicities. Then g≤D−1 since otherwise all divisors coincide and the ratios are constant. Summing the bound gives keD≥e(tD−g)−(k−1)tD. This proves (1). For t=2 it excludes proportional powered sections as expected.

## A large independent restriction for every cut

For any set of j slots with ℓ/6≤j≤2ℓ/3, the case needed below, select the corresponding words. Before masking, the expected number of ordered distinct pairs with the same sum is at most

    N^(2j)(1+1/N)^j / r,

by [the two-input count](../g34/FAMILY.md). On the [size event](COSTS.md), every such masked subgrid has between constant multiples of N^j/μ and N^j words. Restricting by a mask cannot increase the number of collisions. The ratio of the expected bound to N^j/μ is at most r^(−1/3+o(1)) uniformly. A union over ≤2^ℓ=r^o(1) subsets and Markov imply that retaining one representative per distinct sum loses o(1) of the words simultaneously. This includes arbitrary selection of trees after the batch is known.

In the addition tree assign weight one to a variable leaf and zero to the constant −u. Descend to a minimal subtree with weight at least ℓ/3. Its two children each have weight below ℓ/3, so its complement has at least ℓ/3. Now split the slots into **any** two sides of a balanced matrix flattening. Intersect the two sides with this subtree and its complement. In the two by two count table each row and column has sum ≥ℓ/3. Every row and column therefore has an entry ≥ℓ/6. These entries contain a matching. Keep the matching cells variable, one inside the subtree, the other outside, and fix all other slots. Each retained cell has size from ℓ/6 through 2ℓ/3. This is a submatrix of the desired flattening up to transposition.

For an approximate matrix fix the removed slots to values making the fraction of errors ≤η by averaging. Retain one row per distinct inside sum and one column per distinct outside sum. These deletions multiply the error fraction by at most 1+o(1). Write n₁,n₂ for the sizes. Both are at least r^(1/6−o(1)). One can take the common lower bound

    L = N^ceil(ℓ/6) / (1000 μ)

eventually, using the size bounds for the first entry and all other slots. The chosen fixed entries merely translate the sums.

## Which power crosses the barrier?

Fix one column. Treat the subtree result as a variable plane cubic point P. Its canonical projective representative may differ from the computed one by a nonzero row scale. With d ancestor additions the last Z is homogeneous of degree 2^d in that triple. Therefore along the curve it is a section of degree D=3·2^d, common to all columns, with D≤D₀=3·2^ℓ. Its unique rational zero is the negative of the sum outside that subtree. Indeed the law is complete for every rational P. Distinct columns have different such zeros and are nonproportional. The row rescaling at the subtree contributes the same nonzero row factor raised to 2^d for all columns. It can be removed even after taking the e-th power. The other intermediate scales are already part of the homogeneous section. No normalization between additions is assumed.

Take the first chain exponent e reaching L/(16D₀). Any chain of positive exponent additions reaching p−1 crosses this threshold by at most a factor two. Thus e=r^(1/6−o(1)), eD≤L/8<p. This is a **common exponent for all flattenings** of that power. Any s columns with s≤floor(sqrt(e/(2D₀))) are linearly independent as sections by (1). They remain independent on more than eD distinct rational rows by zero counting. This gives the exact rank claim.

For changed entries retain at least half the columns with at most 4η n₁ changes each, possible by averaging. Choose the preceding s capped also at floor(n₂/2) and floor(1/(8η)). Removing all touched rows from these columns retains at least n₁/2>eD clean rows. This proves the tradeoff for small η. For larger η above the useful range the floor bound may be zero. In particular no positive rank is asserted when every entry may change.

## Sharper comparisons and escapes

For a root addition across the given two lists, the section in each point has degree six. When both lists have more than 6e distinct sums and 3e<p, the matrix of Z^e has rank at least 3e+1. In local coordinates t=X/Y at O the equation gives Z/Y=t³+O(t⁷). Substitution in the formula gives leading total-degree form (t₁+t₂)³. Its e-th power gives a triangular jet minor with nonzero antidiagonal binomial coefficients of degree 3e. Evaluation on either list is injective on degree-6e sections by zero counting. Hence this minor lower-bounds evaluation rank as well. The [finite matrices](rank37.py) check the result under varying input scales.

For the normalized [G36 reciprocal](../g36/HASSE.md), opposite translates of (q−x)^−e have disjoint poles for distinct rational shifts. The two poles ±Q are simple before powering, with Frobenius(Q)=−Q. If 2Q were rational then it would be rational two-torsion or zero, impossible since G has odd order and y_Q≠0. A combination of t columns has pole degree ≤2et, with no cancellation of a used pole. On n₁ distinct rows and n₂ distinct shifts this gives rank at least min(n₂,floor((n₁−1)/(2e))). In this case every balanced cut gives distinct sums directly, up to the same collision estimate.

At the **final** projective exponent the powered values are one off the matches and zero at the matches, so rank is at most one plus the number of matching words. The indicator itself has rank at most that number. A blank gives ranks one and zero. An approach that never represents early powers, changes the arithmetic law using division, or extracts just a scalar can therefore evade the argument. Even an explicit dense tensor can be streamed one entry at a time without paying its rank in peak space. That escape pays the [enumeration work](COSTS.md).
