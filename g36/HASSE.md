# A single high coefficient and a bound allowing partial cancellation

## A fixed reference point

Take the nonsquare choice Q=(q,h) of [the differential](RESIDUES.md). The scalar difference (f_Q−f_{−Q})/(2h) is the regular kernel 1/(q−x), with value zero at O. This removes both singularities at the origin. Put w(I)=1+ε c(I), V=u−s(I) and

    C_u(t)=Σ_{I : V≠O} w(I)/(q+t−x(V)).

The excluded branch is just the regular value zero of the whole reciprocal at O. In projective coordinates it can equally be computed on the chart at O as U/((q+t)U−1) with U=1/x. No rational point has x=q. For every finite V the coefficient of t^(p−2) is −(q−x(V))^(1−p)=−1. Hence

    res_u Ω = ∏_i Σ_{P in slot i} (1+ε c_i(P)) + [t^(p−2)] C_u(t).

These are Hasse coefficients, with no division by large factorials. This second identity uses finite-field powers, separate from the local pole calculation. It works on the actual masked words in either component, including coincident points and modular cancellation.

Equivalently, over the product of the finite slot sets let g(I)=1/(q−x(V)) with the regular value at infinity. Trace multiplication by w·(1−g^(p−1)) on the split algebra of functions on words. Its trace is the required sum by the idempotent basis. A concrete presentation uses one image variable per slot and the monic polynomial with the occupied images as roots. Interpolate the point coordinates and infinity flag in each slot. Complete addition can use indicators 1−v^(p−1) and protected inverses v^(p−2) componentwise over F_p. The actual affine membership is fixed before interpolation. This gives a short arithmetic description with no auxiliary differential or selected witness. Explicit residues in this tensor algebra have product dimension ∏ |slot|. Even O(b) squarings in that algebra are expensive. The [pricing note](COSTS.md) also charges for a direct calculation.

## The question about sharp tests

Can much shorter combinations of regular jets do the job, especially if they can depend on the **entire** batch and cancellations are allowed? The following theorem is about rational functions after the cancellations. It needs neither a multiplicative image, new slot weights nor an explicit set of candidate words. The reference Q may be known when the functions are chosen. It permits arbitrary nonunit arithmetic, including arbitrarily large degree. It does require the final test to remain sharp on many empty groups of words. We state exactly how many.

Split into a prefix of k slots, including the masked first slot and one unmasked slot i, and a suffix of ℓ−k slots, 2≤k≤ℓ−1. One group consists of a fixed prefix and **all** its suffixes. For a prefix with point sum P and address c use a readout with numerator

    F(P) + c H(P).

F,H are rational functions over the algebraic closure with poles bounded by a common effective divisor of degree D. The functions can change for every request, pool, mask and batch, with no bound on how they were found. They can incorporate the sums over every suffix, including their actual labels. A denominator or arbitrary nonzero rescaling is immaterial at evaluated points where the test is defined. Count only zeros at regular points of both functions. Require a nonzero response somewhere and zeros at a fraction α of all prefixes, for example because the test correctly ignores that many empty groups. The remaining prefixes may be arbitrary. The condition is on the **result after summing each group**, so even exact signed cancellation inside all of them is permitted.

### Deterministic inequality

Take T choices of the prefix entries outside slot i with distinct sums. Take all n entries in slot i with distinct address contributions d_v. This gives Tn prefixes. Let α now denote the fraction of zeros on that subgrid. Unless F=H=0 as functions, for n≥2,

    2D ≥ T · α(α n−1)/(n−1).                                    (1)

If H=0, each fixed slot entry translates the T distinct sums. Thus α≤D/T for F nonzero. Otherwise, for two slot entries v,w write δ=w−v and e=d_w−d_v≠0. A simultaneous zero for the same remaining prefix supplies a zero at P of

    F(P+δ)H(P) − F(P)H(P+δ) + e H(P)H(P+δ).

This identity follows by eliminating the common portion of the address. It needs no division, even when both H values vanish. The poles have degree ≤2D. The displayed function cannot vanish identically. Division in the function field would give a constant nonzero increment of F/H on translation by δ. Iterating r times gives r e=0, impossible since p≠r. Each pair therefore has at most 2D common zeros by the zero and pole degree equality for a nonzero rational function on a complete curve. If m_j counts zeros in row j of the grid then

    T α n(α n−1) ≤ Σ_j m_j(m_j−1) ≤ 2D n(n−1),

by Cauchy–Schwarz and the pair bound. This proves (1), without any random model for the address digits. The [finite test](hasse36.py) even chooses the common digit of a row to maximize zeros.

### Size on the actual pools

Use the [G35 bank and law](../g35/ISOLATION.md) with all K=O(log b) masks. For a fixed choice of k and unmasked i the other k−1 slots give

    T = Θ(N^(k−1)/μ),     n=Θ(N)

distinct sums and entries respectively with high probability, losing o(1) of those remaining words in taking representatives. Indeed each mask size is concentrated by the two-input affine law, since the mean given the first pool is Θ(N/μ). For any j original slots the expected number of distinct-word ordered pairs with equal sum is ≤N^(2j)(1+1/N)^j/r by the [G34 collision calculation](../g34/FAMILY.md). At j=k−1 or k≤ℓ−1 this is o(N^j/μ), as μ²/N tends to zero faster than any inverse polynomial in b. Use Markov before conditioning. Restricting the first slot by any mask can only remove pairs. Union over the polynomially many splits and designated slots in the stated order is harmless. The address digit at i is injective by the disjoint-bit construction.

The same argument for k slots leaves at most o(1) fraction of prefixes with a repeated sum. For each residual at most O(N^(ℓ−k)) distinct prefix sums can have partners. Thus for k>ℓ/2 with 2k−ℓ≥1, all but o(1) groups are empty, simultaneously for every residual. Removing an o(1) fraction of remaining words to get the grid changes a fixed positive zero fraction by o(1). No restriction on postselection of the positions is needed. For every such nontrivial test giving zeros on a fixed positive fraction, D=Ω(N^(k−1)/μ). In particular a sum-only answer on a nonzero singleton needs a nontrivial test if evaluated this way. A zero address is possible, so that qualification matters. The bank law and deletion allowance are separate from this deterministic test.

### Price of jet probes

For example take any linear combination of Taylor coefficients of (q+t−x)⁻¹ through order j at a regular auxiliary abscissa q. Its poles as a function of the point have total degree ≤2(j+1), counting the full fiber over q. Different centers add their degrees. A translated suffix does not change the degree. Allow different centers and weights per suffix, plus constants. Multiplying by w(I) makes the sum component affine in the prefix address. If each suffix uses total length at most J, the two component functions share a pole bound of degree ≤2J times the number of suffix words, by taking the union of all pole divisors with maximum multiplicities. If separate families are used in the two components count them together. Equation (1) gives

    J ≥ Ω(N^(2k−ℓ−1)/μ).

At k near 3ℓ/4 this is r^(1/2−o(1)), and at k=ℓ−1 it is Ω(r/N³)=r^(1−o(1)). The latter includes the actual last-slot trace. It is within a subpower factor of the explicit p−1 length of the high coefficient construction. A single jet of index p−2 has that length in this accounting even if only the last coefficient is asked for. The proof gives a pole-degree and **expanded precision** bound. It gives no such bit-time bound for a program extracting isolated high indices by powering, recurrence, or another compressed calculation.

### A concrete escape

The exact formula at the top realizes a high index and is sharp on each group. On one supplied point its value takes O(b) base-field multiplications by powering. Degree alone cannot exclude this. Dropping the many-zero premise altogether also changes the problem. When the number of prefixes is invertible in the field, a known nonzero final answer divided by that number, returned on **every** prefix, sums correctly and has degree zero. It is useless as a discovery procedure. It demonstrates precisely why correctness only after unrestricted cancellation between groups cannot imply (1). Total prefix counts are products of slot sizes below p in the growing range. Likewise, preselecting a separate numerator for each prefix removes the shared rational function hypothesis.
