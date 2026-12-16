# What would actually change the validation problem?

The [trace calculation](COSTS.md) pays for a word of ℓ shared points at each endpoint. One proposed change is to reuse the two private join columns in the h=2 design. There is a reason to change the **drawing law** at the same time.

For h=2 write ℓ=2j and W=N^j=Θ(√r b³). On the G32 size event each half has at most e W words. For each half let n(U) count words of sum U. As in [G34](../g34/FAMILY.md), the expected number of distinct pairs with equal sum is at most (W²/r)(1+1/N)^j=o(W). Thus on an event of probability 1−o(1), each half has Σ_U n(U)²=O(W). This includes the diagonal.

Take any two **different attempted endpoint occurrences**. Given the lists, padding and validation signs their residuals are independent uniform, even in the same block. The two join values of an alternative are T₁−U and T₁−V where U,V are the two half sums. For either choice of a half at each endpoint, let n,n′ be their multiplicity functions. The probability that even one pair of alternatives has the same join in those roles is at most

    (eW)² Σ_U n(U)n′(U)/r² = O(W³/r²).

Indeed fix the common sum, choose the two complementary words and pay 1/r² for the two residuals. Use Cauchy–Schwarz. This upper bound counts all raw tuples, including physical failures, and handles opposite roles too. Summing over four role pairs and M² attempted pairs gives o(1), since M=N poly(b)=r^o(1). This event is simultaneous before any postselection. It concerns joins across endpoints only, without assertions about other column mergers or across generated correlated endpoints.

So merely identifying naturally equal joins across the original endpoints almost surely gives no new edges. A more concrete alternative is to generate endpoints from already chosen shared half-words. For h=2 the endpoint determined by U,V is

    x=U+V−T₁−C.

One may deliberately reuse U across many endpoints. To obtain a validation block of signed sum T_s the shared sums must then obey

    Σ_i (U_i+V_i) = T_s + m(T₁+C).

With m−1 pairs chosen in advance, the last relation is still one joint residual of the original width. Handing out one successful closing pair to many blocks obtained just by permuting the same entries risks giving identical reduced rows. In particular [G32's reduction](../g32/LIFT.md) depends on the total shared incidence vector, the padding and the tag, independently of the grouping into endpoint pairs. A new law needs genuinely different shared incidences or a different elimination argument. A gain in the number of calls alone should be tested after pricing their width, the rank acquired and the total cost of a verified direction.
