# Two endpoint elimination identities

Fix all shared pools. For each residual u in the abstract group take its first raw tuple of shared images and write f(u) for the sum of the k proposed labels there. Put f=0 on missing residuals. This defines one function for any fixed shared assignment. The law of a validation block is handled [separately](SAMPLE.md). In this note take independent uniform validation points on the whole group and apply the formal identities even where f has a default value.

## U · Two endpoints and a common reference

Write c for the label of C. In a complete block let

    v=T₁−C−x,   w=T₁−C−y,    d_s=T_s−2T₁+2C,    e_s=z_s−2z₁+2c.

The two base rows force the endpoint labels to be z₁−c−f(v) and z₁−c−f(w). Thus every test row requires

    f(v+w+d_s) = f(v)+f(w)+e_s.                                    (1)

The inputs v,w are independent uniform. If all equations hold the forced endpoint labels indeed work. This equivalence is on complete blocks. Incomplete ones may still give constraints, which can only help.

Suppose the probability that any equation in (1) fails is at most ε=1/32. For any step a compare the base identity at (v,w) and (v+a,w−a). Both hold with probability at least 1−2ε. Therefore f(v+a)−f(v) and f(w)−f(w−a) agree with at least this probability. They are independent draws of the same distribution. Its largest atom A(a) has mass at least 1−2ε by the sum-of-squares formula. For steps a,b′ the three increments at v, v+a and v with lengths a,b′,a+b′ respectively take their modal values simultaneously somewhere, since 6ε<1. Consequently A is additive, hence A(a)=λa for some λ in the prime field.

Averaging over a uniform step, two independent values of f(v)−λv agree with probability at least 1−2ε. So f(v)=λv+β off a set of mass at most 2ε. For each s the two inputs and the output argument in (1) have uniform marginals. Since 7ε<1 a passing triple exists with all three affine. This yields e_s=λd_s−β, hence z_s=λT_s+constant with the same constant for every s. Both signs force it to vanish in the signed case. Therefore z belongs to Y₀. Contrapositively a wrong tag assignment fails on more than 1/32 of the independent pairs.

## W · A dilation and translations on one endpoint

Set τ_s=T_s/(m+1), ζ_s=z_s/(m+1), v=τ₀−x. The base equation gives the endpoint label ζ₀−f(v). Substitute into the other base-weight rows and the dilation row. The remaining equations are exactly

    f(v+d_s) = f(v)+a_s,      d_s=τ_s−τ₀,     a_s=ζ_s−ζ₀,
    f(2v+e) = 2f(v)+c,         e=T₁/m−2τ₀,    c=z₁/m−2ζ₀.            (2)

In particular the scalings of the target and its label must both change in the last row. The coefficient on x doubles relative to the shared entries. Keeping the point-column total fixed prevents the positive-tag constant direction from being lost.

Suppose the probability that any equation of (2) fails at a uniform v is at most ε=1/(8b). Choose one nonzero d=d_j, possible by the distinct targets, and a=a_j. For any 0≤n<r read its b binary digits from the most significant end. Start two paths at a common uniform v. At each digit apply D(u)=2u+e to both paths and then add d to the second path if the bit is one. Every intermediate argument is an invertible affine function of v. The endpoint of the second path is D^b(v)+nd by the binary recurrence. If all invoked identities hold, the second f value minus the first is na in the field, since their difference doubles and optionally increases by a.

For any s take n representing d_s/d in F_r. Also compare the first endpoint with its translate by d_s directly. At most 3b+1 identity invocations are required, each failing with probability ≤ε by the uniform marginal. Their union has probability less than one. Thus a starting v exists for this comparison and a_s=na. This works separately for each s. It proves ζ_s=λτ_s+constant with λ=a/d. The same tag conclusion follows as for (1). A wrong tag assignment therefore fails with probability greater than 1/(8b).

The integer n and the paths are mathematical witnesses in this implication only. No coordinate of a group point or ratio of targets is needed to use the rows. The argument even permits a different starting input for each comparison. It uses neither independent path vertices nor a promise of pointwise validity.

## Why omit neither the coverage check nor the dilation?

At small arity a representation could be missing or involve the endpoint itself. The [sampling proof](SAMPLE.md) pays for those failures. A translation-only argument would also have a real loss. Consider a uniform input v in F_r written as an integer in [0,r). For 2≤d<r put f(v)=floor(v/d) in the field. The translations by 1 and d have increments zero and one respectively off a set of combined mass ≤1/d+(d+1)/r. These increments cannot agree with any single field slope. Taking d near √r makes the failure smaller than every inverse polynomial in b. These two translations occur for three positive effective targets τ₀,τ₀+1,τ₀+d and corresponding labels with differences 0 and 1, for suitable nonzero distinct targets. This is an obstruction for arbitrary ambient functions. It makes no assertion that f is induced by a particular set of shared labels. The dilation provides a short route to every translation in the prime group.
