# Exact translated values in a finite field, with only some shifts available

## The class and the conclusion

Let G be the prime-order group in the [input note](FAMILY.md). Use the actual public group, with no choice of logarithms in an algorithm. Fix a set B of n distinct shifts in G. Fix **any nonconstant function** f from G to the extension E=F_{p^e}, including one represented by a high-degree circuit. Consider the matrix

    K(u,y)=f(u−y),       u in G,   y in B.

Suppose a reusable calculation expresses K as D terms a_i(u)b_i(y) summed in E. Both factors can be arbitrary, depend on the full lists and have unrestricted internal arithmetic. We charge the number of scalar features across this separation, allowing the two sides to be computed by entirely different programs. The function can be a sharp exact membership indicator, an arbitrarily scaled nonconstant function of the difference, or an exact zero detector with arbitrary nonzero values outside a proper nonempty support. No magnitude or mass condition is imposed.

Let d be the order of p modulo r and assume d≥√r/poly(b), n≥√r/poly(b), b=ceil(log₂ r). Then

    eD ≥ r^(1/8)/poly(b).

The four-dilate proof below uses a published energy bound on shifted subgroups. The elementary arguments also give exponent 1/8 for even d and 1/18 without any parity condition.

These apply to a balanced split with the larger half used for B by [the actual sum support calculation](FAMILY.md). All shifts are allowed to be chosen after seeing the lists. In particular, the opposite table need not contain every group element. A stronger estimate for the specific product is given in [the product note](PRODUCT.md).

The model also permits arbitrary nonzero row and column normalizations, since separable units can be inverted in the factors. If the implementation stitches together J disjoint rectangles of local ranks D_j, the same bound holds with D=Σ D_j. Extend factors by zero outside their respective rectangles and sum. This includes row-dependent selection from a fixed menu of programs, counting all their terms. Additive overlapping corrections work as well. A full rank charge applies to an **explicit** linear evaluation or interface. A compressed program with no such interface is a separate question.

## From translates to powers

Take an F_p-linear coordinate of f that is nonconstant, obtaining f₀. Applying that coordinate to each product expands it into at most e base-field products by expanding just the first factor in a basis. Thus the corresponding shifted matrix has F_p-rank ≤eD. Extension-field constants are not free.

Identify G with F_r additively for analysis alone. In an algebraic closure of F_p choose a primitive r-th root of unity. The discrete Fourier transform is invertible since p≠r. Some nonzero frequency of f₀ is nonzero. Fourier transforming a column at that frequency gives a common nonzero coefficient times ζ^y for a primitive root ζ, absorbing the sign and frequency. Thus any F_p dependence of the columns is also a dependence of those powers. Put

    w(S)=dim over F_p of span{ζ^x : x in S},       k=w(B)≤eD.

Three elementary observations are useful.

1. The powers 1,ζ,…,ζ^(d−1) are independent by the Frobenius orbit of length d. Every translate of this interval is independent. Averaging overlaps with S gives w(S)≥d|S|/r.
2. For H=⟨p⟩ in F_r^*, each h in H satisfies w(hS)=w(S) by Frobenius. In general w(−S) can differ. Even d puts −1 in H.
3. Products of spanning vectors give w(S+T)≤w(S)w(T). Consequently any sum of j dilates h_i B with h_i in H has w at most k^j.

We will find a bounded number of such dilates whose sum has size r/poly(b). Using only one full Fourier orbit on the **unrestricted** group would fail to justify this step on the actual B.

## Elementary slope argument for even order

Here is a short form of the Cartesian direction argument, compare [Di Benedetto, Solymosi and White](https://arxiv.org/abs/2001.06994). For any C⊂F_r of size s≥2 with s²<r, the set of finite slopes R=(C−C)/(C−C), excluding zero denominators, has size at least s(s−1).

Divide X^r−X by F=∏_{a,b in C}(X+aY−b), monic in X, and write Q for the quotient. The product FQ has total degree at most r by long division. At any missing slope Y all s² roots of F are distinct in F_r, so FQ=X^r−X there. At Y=0 the polynomial FQ has a root of multiplicity at least s at every element of C. Its derivative in X cannot be zero because a monic polynomial of degree r in this characteristic with zero derivative has only one distinct root. Thus the derivative has degree at least s(s−1). The X^r term contributes nothing to that derivative. Some coefficient of X^j with s(s−1)+1≤j<r is nonzero at zero and has degree at most r−j in Y. It vanishes at all missing slopes. Root counting gives the claim.

Choose C⊂H of size min(d,floor(√r)). Thus |R|≥r/poly(b). For any nonempty slope set Λ, some λ in Λ gives

    |B+λB| ≥ n² |Λ| / (|Λ| + n²).

Indeed, in the sum of ordered collision counts over slopes, the diagonal contributes |Λ|n², while a nondiagonal collision determines at most one slope and contributes to at most n⁴ choices in total. Average and apply Cauchy–Schwarz.

For even d take Λ=R and write the selected λ=(h₁−h₂)/(h₃−h₄). Scale the large sumset by the denominator. Its **size** is unchanged and it lies inside

    h₃ B + (−h₄) B + h₁ B + (−h₂) B.

All four multipliers are in H. We used no invariance of w under an arbitrary denominator. Now k⁴≥d|B+λB|/r, proving the exponent 1/8 when d is even.

## Elementary argument without a sign assumption

Use jH to mean j additive summands chosen from the multiplicative subgroup H. The nonzero part of H−H is a union of H-cosets. Each ratio of nonzero elements has at least d representations from simultaneous multiplication. Therefore

    |H−H|² ≥ (|R|−1)d,          |2H|² ≥ d |H−H|.

For the latter inequality choose one pair a,b with a−b=t for each difference and inject (t,h) into (a+h,b+h). Hence |2H|≥r^(5/8)/poly(b).

If S is invariant under multiplication by H, let F(ξ) be the normalized complex additive Fourier average on S. At a nonzero frequency, replace a uniform x in S by hx with h independent uniform in H. Cauchy–Schwarz over x, enlarging the sum of squares to the whole field, gives |F(ξ)|²≤r/(d|S|) by character orthogonality. Since Σ|F|²=r/|S|, the fourth moment is at most 1+r²/(d|S|²). The collision probability of two independent two-term sums is that fourth moment divided by r. Consequently

    |S+S| ≥ r / (1+r²/(d|S|²)).

Apply this to S=2H and then S=4H. The sizes of 4H and 8H are at least r^(3/4)/poly(b) and r/poly(b), respectively. Use Λ=8H in the slope estimate. Now B+λB lies in a sum of **nine** allowed dilates. Thus k⁹≥d|B+λB|/r. The proof works even for odd d. The complex characters in this paragraph concern a set of exponents, whereas w throughout is a finite-field dimension.

## Four dilates without a parity assumption

The loss from nine dilates can be removed using a multiplicative energy theorem. Write T=(1+H) with zero removed and let t=|T|≥d−1. Form the slopes Λ=T/T. Let E_T be the number of ordered quadruples in T with x₁x₂=x₃x₄. This is also the sum of squared ratio counts because T has no zero. Thus Cauchy–Schwarz gives |Λ|≥t⁴/E_T.

Apply [Macourt, Shkredov and Shparlinski, Corollary 4.1](https://doi.org/10.4153/CJM-2017-044-2) in the **exponent field F_r**, with shift 1 and subgroup H. Removing zero cannot increase energy. Their estimate implies

    E_T = O(d⁴/r + d² log r).

For clarity, the largest-size error term √r d^(3/2) for d≥r^(2/3) is absorbed by d⁴/r. The intermediate term d³/√r is also absorbed for d≥√r. The smaller-size term d² log d is bounded by d² log r. Hence |Λ|≥r/poly(b) throughout the stated large-order range.

Use the collision argument above to choose λ=(1+h₁)/(1+h₂) in Λ with |B+λB|≥n²|Λ|/(n²+|Λ|). Multiplication by the denominator preserves cardinality. The scaled set lies inside

    B + h₂ B + B + h₁ B,

using only allowed Frobenius exponents, including the identity twice. This uses **containment** because the two copies of each chosen input are tied. No invariance under negation or under 1+h₂ is required. Taking w of the containing sum gives the finite inequality

    (eD)⁴ ≥ k⁴ ≥ (d/r) n² t⁴ / (n² E_T + t⁴).

Both n² and t⁴/E_T are at least r/poly(b), proving the claimed exponent. This argument improves a lower bound on a specified representation. It does not speed up the search algorithm. The [additional finite checks](slopes34.py) compute the same energy independently by products and ratios and test the scaled sets for both parities.

## Boundaries

A rank bound for values also applies when the final step tests those values for zero. It does not constrain a different matrix with the same pattern of zeros whose nonzero entries vary arbitrarily with both arguments. Nor does it apply to a scheme that answers only a few specialized u without supplying the whole family. A circuit can even generate a full-rank matrix with few operations per pair. For example equality on point coordinates uses Fermat powers for each coordinate and a flag for infinity in O(b) field operations. On all rows and n distinct shifts the equality indicator has rank n. This distinguishes paid sums of separated products from arbitrary high-degree algorithms.

The prior catalogue entry IDEA-20260926-6f2601 describes a translation-stable space and Frobenius in a binary torus example. Here the additional issue is the restriction to a small, potentially irregular collection of translates. Neither a full-orbit count alone nor an assumption of independent sums resolves that restriction.
