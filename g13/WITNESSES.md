# How much hidden information must survive the parity equations?

Use the event (1) of [the centered Walsh bound](PARITIES.md). The same event works for **all** networks described below. This is a local derivation for exact Boolean support, with no planarity, layering or bounded genus requirement.

Let E count bit wires including the B+H input pins and Δ be the largest vertex degree. Keep as many affine constraints as possible, including XOR, fanout and any affine hull equations implied by local tables. Other predicates may be arbitrary. For each feasible visible pair, solve the affine system only. Project its solution space onto the combined ports of all the remaining predicates. Let h be the dimension of this fiber over F₂. Empty visible fibers are discarded. The dimension is the same for every feasible pair since the homogeneous system is fixed. Private affine choices invisible to the remaining predicates do not count in h. A bit uniquely determined by a **nonlinear** constraint can still count. Extracting local hulls from truth tables is optional for the proof and need not be efficient.

**Claim.** If the network accepts exactly y=e(S(z)) by existence of a satisfying assignment, then with high probability over W,

    E Δ (h+1) = Ω(B²).                                            (5)

In particular, bounded-degree, linear-edge networks need Ω(B) such free bits. A network with E=O(s), Δ=O(s^0.9) needs s=Ω((B²/(h+1))^(10/19)). To reach s=o(B√log B) via this normalization requires h+1=ω(B^0.1/(log B)^0.95). These are necessary conditions. A linear supply of free bits is compatible with the desired size bound.

With h=0 and polynomially many edges there is a stronger result, Δ≥B/32−O(log B). In that case even polynomially many tests of arity o(B) that accept every true input must also accept a 1−2^−Ω(B) fraction of the independent product distribution. This includes tests with dense, weight-dependent parities as inputs.

## Reduction to sections

Eliminating affine equations gives an affine domain A of visible pairs x=(z,y). Gaussian elimination supplies an affine particular solution on A, extendible affinely to the full cube by a choice of basis. Add a basis for the projected homogeneous space to parameterize the remaining ports as affine functions of x and w∈F₂^h. They are jointly attainable for each x in A. This reduction allows arbitrary wiring and cycles and counts shared choices once. It need only preserve support. With the visible bits fixed, the original hidden solution dimension before projection is at most E−B−H. Thus h is also bounded by this quantity.

For fixed w the section indicator F_w is the product of 1_A and the remaining local tests, each on d_i≤Δ affine forms of x. The sum of their port counts is at most 2E. Constant predicates can be eliminated. The normalized Walsh coefficient norm L(f)=Σ_a |f̂(a)| is submultiplicative by convolution. It is one for the indicator of a nonempty affine subspace, since that indicator is an average of signed characters. By Parseval any Boolean test on d affine bits has L≤2^(d/2), including its complement. From (1),

    |E_μ f − E_ν f| ≤ δ L(f),     δ≤2^(−B/64).                   (6)

When h=0 each individual rejection event has μ-mass zero. Its ν-mass is therefore at most δ times the norm of its indicator. For the domain use the difference of the expectations of 1_A. The union bound gives total rejection mass ≤δ(1+2E·2^(Δ/2)). Exactness requires rejection mass 1−1/r. This proves the stronger zero-freedom statements.

## Approximating a conjunction with controlled norm

When h>0, different sections can cover different true rows. Summing the previous single-test argument would be unjustified. We approximate each **whole section**. The polynomial technique is related to the symmetric-function constructions in [Sherstov, Algorithmic Polynomials](https://arxiv.org/pdf/1801.04607) and [de Wolf](https://arxiv.org/abs/0802.1816). Here is the full coefficient estimate used in this argument.

For m tests of arity ≤d, d≥1, let x be the number of failing tests and let u≥1 be an integer. There is a function P with value one at x=0, absolute value ≤2^−u at each integer 1≤x≤m, and

    log₂ L(P) ≤ O(d √(m·u))                                        (7)

If m≤2u take the exact conjunction and multiply the individual norms. Otherwise put a_j=2^j u for j≥0 with a_j≤m/2, and k_j=ceil(3u√(m/a_j)). Use the Chebyshev polynomials T_k of the first kind and set

    P(x) = ∏_{i=1}^u (1−x/i)
           · ∏_j T_{k_j}((m+a_j−2x)/(m−a_j)) / T_{k_j}((m+a_j)/(m−a_j)).

Each ratio has absolute value at most one on [0,m]. At x≥a_j its numerator has absolute value at most one. Its denominator is at least exp(2k_j√(a_j/m))/2, by T_k(cosh v)=cosh(kv) and arcosh((1+ρ)/(1−ρ))=2 atanh(√ρ)≥2√ρ. Thus each active ratio is at most 2 exp(−6u) in magnitude. The first u positive integers are zeros. For an integer x>u let l≥1 count active ratios. Then x<2^(l+1)u even when the scale list is exhausted. The first product has magnitude binom(x−1,u)≤(e x/u)^u, giving total magnitude at most (e·2^(l+1))^u (2 exp(−6u))^l ≤2^−u.

For the coefficient estimate write v=x/m. The sum of absolute coefficients of the first product in v is ≤(2em/u)^u, with logarithm O(√(m·u)). Each Chebyshev argument as an affine polynomial in v has coefficient sum ≤7. The recurrence T_{k+1}=2X T_k−T_{k−1} then bounds each numerator's coefficient sum by 15^k. Denominators are ≥1. The degree u+Σ_j k_j is O(√(m·u)) by geometric summation. Finally v is an average of local failure indicators, with L(v)≤2^(d/2). Substitute into the polynomial and use submultiplicativity to get (7). All approximation is in this proof. No approximate predicate is used for contraction.

## Combining degrees and witnesses

Group the nonconstant predicates in buckets j≥0 with D_j/2<d_i≤D_j and D_j=Δ/2^j. A nonempty bucket contains m_j≤4E/D_j tests. Apply (7) with u_j=h+4+j. Multiply the approximants and 1_A. Their values have magnitude at most one, so telescoping bounds the uniform error by Σ_j 2^−u_j=2^(−h−3). The log norm of the product is at most

    O(Σ_j D_j √(m_j u_j)) = O(√(E Δ (h+1))),

using convergence of Σ_j 2^(−j/2)√(1+j). Combining with (6), each section satisfies

    μ(F_w) ≤ ν(F_w) + 2^(−h−2) + δ 2^{O(√(E Δ (h+1)))}.

Under exact recognition each section lies in the graph, so ν(F_w)≤1/r. Their union covers μ. Consequently

    1 ≤ 2^h/r + 1/4 + 2^(h−B/64+O(√(E Δ (h+1)))).

If h≥B/128 then (5) already follows from E≥B and Δ≥1. Otherwise the first term tends to zero and the final term forces (5). For a one-sided relaxation accepting all true inputs, replace 1/r by the ν-mass of its entire accepted set. If EΔ(h+1)=o(B²), then h=o(B) and the accepted ν-mass is at least (3/4−o(1))2^−h. This does not price an arbitrary strategy for selecting one row from that set.

## Audit and limits

[Exact rational tests](approx.py) check 32,886 integer inputs to the approximant, including scale boundaries and the exact small-m branch. They cross-check the Chebyshev recurrence against a binomial expansion and exhaust one-bit witness covers of three 3-to-2 bit maps. [Output](approx.txt) includes a case admitting no affine output combination. The analytic norm estimate is proved above, independently of the tests.

The free rank is calculated **before** imposing nonlinear predicates. Uniqueness of a final witness does not imply h=0. The result leaves room for many interacting nonlinear checks with small individual degree. It says nothing about a fixed target compiled into a new predicate system, changing the public encoding after seeing W, or tensors using cancellation. It is a representation bound, with no lower bound on the time to contract a given graph.
