# A fixed product of translations

Use the [G34 family](../g34/FAMILY.md) and the [shared G35 masks](../g35/ISOLATION.md). Write E for y²=x³+Ax+B over F_p, p>3, O for infinity and G=E(F_p) of prime order r comparable to p. In particular there is no finite rational point of order two for large r. The supplied ordinary family can take consecutive primes r<p with p−r≤√p, and the first nonsingular coefficients with trace p+1−r. [G32](../g32/COSTS.md) gives existence and unboundedness. The curve, full order and a nonidentity generator are supplied. No large multiplicative order condition is needed here.

## Differential and local parameters

Work over K=F_{p²}. For finite Q outside G put

    η=dx/(2y),      f_Q(X)=−(y(X)+y_Q)/(x(X)−x_Q),      ω_Q=f_Q η.

The [invariant differential](https://danielnaylor.uk/notes/III/Lent/EC/HTML/ECse6.html) η is translation invariant. At a finite V with y_V≠0 use x−x_V as parameter. At Q the residue is −1 if y_Q≠0. At −Q the numerator cancels the apparent pole. At y_V=0 use y and η=dy/(3x²+A). If Q=V is a two-torsion point, x−x_V starts with y²/(3x_V²+A) and the residue is again −1. Nonsingularity justifies all these divisions.

At O use z=−x/y. With U=1/x the curve equation gives

    U=z²(1+A U²+B U³),       f_Q=(1/z−y_Q U)/(1−x_Q U).

Hence η=(1+O(z⁴)) dz and f_Q has principal coefficient +1 and finite part zero. The pole at O balances the pole at Q. At a general center V, the translated parameter z(X−V) makes η have the same leading unit. Throughout, finite part means the coefficient of degree zero **of the scalar relative to η** in this parameter. It can change with the parameter.

One cheap Q is (q,h) with h²=q³+Aq+B a nonsquare in F_p. There are p−(r−1)/2 such abscissas for an odd prime-order curve. Sample uniformly with Euler's criterion, using expected O(1) trials, and use h for the field basis. More generally Q may vary over E(K) outside G. This costs expected polynomial bit work by sampling abscissas over K, solving the quadratic and accounting for multiplicities. For example sample a root index uniformly in a two-position list padded with a blank and reject blanks and rational points. The number of eligible Q is Θ(p²) by Hasse over K.

## Which residues do we get?

Let T_P be pullback by X↦X−P. For ordered slot entries with fixed mask on the first slot, set

    Ω = ∏_i ( Σ_{P admitted in i} (1+ε c_i(P)) T_P ) ω_Q,      ε²=0.

The c_i are the [original address digits](../g35/ISOLATION.md). For every word I with sum s(I) and complete address c(I), translation gives poles at s(I) and Q+s(I) with residues +(1+ε c(I)) and −(1+ε c(I)). The second set lies in Q+G, disjoint from G. Thus

    res_u Ω = Σ_{I : s(I)=u} (1+ε c(I)) = S₀(u)+ε S₁(u).

Repeated principal parts add even in characteristic p. A component with zero sum loses its pole entirely. The formula holds for arbitrary lists and repeated addresses, even if all residues cancel. Two components are treated separately whenever an operator is semilinear. This is an identity for the fixed masked input. Its short description does not price the translated evaluations.

## A fast explicit two-list realization

For a nonidentity rational P,

    f_Q(X−P) = f_{P+Q}(X) − f_P(X) + f_Q(−P).

Indeed the difference cancels all poles by their residues. The remaining function is constant on the complete curve. Comparing finite parts at O determines that constant. For P=O use f_Q itself. At a finite rational V, the local finite part of f_P for P=V is zero. In the translated parameter the coordinate expansions start with x_V+2y_V z+(3x_V²+A)z² and y_V+(3x_V²+A)z. These terms follow from η and the differential equation through degree two. For P=−V the removable value is −(3x_V²+A)/(2y_V). The pole of f_{P+Q} never lies over a rational point having that abscissa, since both points over such an abscissa are rational. All these identities are checked by [direct evaluation](eval36.py).

Put the final j slots in a list of size at most e N^j, aggregating multiplicities and right address sums per point. Form their weighted differential Ω_R by the identity above. For each residual u and remaining left word of sum v request the local data of Ω_R at u−v. Multiply each residue by 1+ε c_left and sum, with the mask applied on the left. This is evaluation on a moving finite divisor, including repeated evaluation nodes. One can stream left words and do exact point lookups for the principal coefficient alone.

Even the **finite parts** can be batched at nearly linear cost in list size plus number of requested nodes. Expand the identity into a constant and terms (a+b y)/(x−d). Combine equal d while retaining records of any exceptional rational summands. Build a common squarefree denominator D and two numerators by balanced addition of fractions, separately in each component. Evaluate these polynomials at the finite abscissas by remainder trees, to precision two in x−x_V. At a root d of D remove the entire grouped fraction at d. For numerator N and grouped numerator g, the residual value of that scalar coefficient is

    (N'(d)−g·[t²]D(d+t)) / D'(d).

This follows by subtracting g D(x)/(x−d) before division. Compute the displayed Hasse coefficient by expanding the denominator to precision three, or precompute its second Hasse derivative. Restore the omitted grouped summands using the local formulas for V and −V. At O use the constants and principal coefficients directly. Keep the distinct denominator factors even if a numerator cancels. Repeated abscissas require no inverse at a double root. Use the [G34 multiplication and remainder bounds](../g34/PRODUCT.md). This procedure costs (N^j+number of requests) poly(b) work and bits, including building the products. Splitting the requests into smaller batches trades memory for rebuilding or reusing the tree. The panels use direct partial fractions and memoization to check the values, without claiming the fast implementation was timed.

## Local projection and Cartier

Let π be the p-power Frobenius. The map L(X)=π(X)−X has kernel G and derivative −1 in invariant coordinates. Indeed the Frobenius differential is zero and the derivative of subtraction on tangent vectors is subtraction. At every V∈G, z(L(X))=−z(X−V)+O(z(X−V)²). Consequently the scalar

    −z(L(X)) · (Ω/η)(X)

extends regularly at every rational point and there equals the desired residue. The factor is invariant under rational translations. Reducing a pole modulo just the maximal ideal before this multiplication loses the principal coefficient. Regularize first or use Laurent precision through degree −1. A quotient supported on the requested points alone need not carry the intermediate translations. The [trace bound](TRACE.md) quantifies that issue.

For scalar differentials the Cartier operator sends Σ a_j z^j dz to Σ a_{pi+p−1}^{1/p} z^i dz. It preserves regularity, simple poles and p-th roots of residues by [Couvreur, Proposition 3.2](https://arxiv.org/pdf/1206.4728#page=5). Applying twice over K restores the original residues. On the two components of Ω the difference after two applications is holomorphic, hence a constant times η in each. This remains true after cancellation. Ordinary Frobenius pullback of a differential is zero. Neither operation by itself supplies the selected residues. A different use of Frobenius gives the [single high coefficient](HASSE.md).
