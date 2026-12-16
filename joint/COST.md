# The degree bill and the fingerprint alternative

## Fewer wires with a higher asymptotic degree price

Use the [joint construction](README.md). Count bit edges once including input pins. The unsliced graph has E=B+b+1, Δ=ceil(B/2)+b+1. The centered one has E=B+b−1 and Δ=ceil(B/2)+b when the larger half is assigned to the left before fixing the bit. For an odd B, putting the larger half on the right actually gives Δ=b+floor(B/2). The implementation defaults to the larger half on the left.

The [primary theorem](https://github.com/openai/math/blob/main/preprints/The-Exponential-Time-Hypothesis-is-False-October-25-2026/build/quantitative-reduction.tex) and [Boolean specialization, Theorem 1](https://opencryptology.org/2026/3187/text) use O(s) edges, maximum degree O(s^(9/10)), uniformly efficient entries and polynomial description size, with a time estimate of 2^{O(s/√log s)} and polynomial space. We use their statement conditionally, with s=max(E,ceil(Δ^(10/9))) for unit constants. This normalized size is neither a timing nor an exact universal threshold. One may choose larger fixed degree constants in asymptotic comparisons.

| B=b=256 | E | Δ or front-end degree | normalized s |
|---|---:|---:|---:|
| G7 optimistic sensitivity model, J=2b+1 | 2,051 | 641 | 2,051 |
| Direct joint | 513 | 385 | 746 |
| Centered joint | 511 | 384 | 744 |

The G7 line includes a proxy for the extra addition wires and excludes any larger internal addition degree. It is not a measured comparison. The two joint rows have no internal addition circuits. See [costs.txt](costs.txt).

At B=b+O(1), the two-party graph needs s=Θ(b^(10/9)) despite Θ(b) edges. The theorem's exponent expression divided by b scales like b^(1/9)/√log b and ultimately grows. The previous G7 design had Θ(b^(20/19)) normalized growth, asymptotically better. This result excludes a speedup certificate from that estimate. It proves no general lower bound on contraction time.

A direct histogram join takes O(2^ceil(B/2)) group and expected table operations on a rectangular layout by generating half sums incrementally. It uses O(2^floor(B/2)) records when storing the smaller half. One can store an address with each distinct point for witness recovery, or multiplicities for counting. The small reference implementation recomputes sums, introducing an O(B) factor, and stores both histograms. Full address scanning is polynomial space. Each group step costs b^(1+o(1)) bit operations with fast field arithmetic. None of these comparisons implies an improvement over rho's square-root random-walk scale.

## Three attempts to evade the degree bound

**Slice the shared word.** Let h=b+1 and divide it into c pieces. For each piece join the corresponding left and right predicates. Each side locally recomputes its partial sum. A degree-c equality vertex per address bit enforces one consistent assignment across slices. Pinning can restrict that vertex directly. Thus

    E = h + cB,    Δ = max(c, ceil(B/2)+ceil(h/c)).

This graph is bipartite by placing the left copy vertices with the right predicates and vice versa. No c removes the B/2 term. Moving t inputs to an external exhaustive loop leaves at least (B−t)/2 input ports on one side. For subexponential total time that loop would require t=o(b), so the remaining projected degree is still linear. For a claimed fixed exponent below 1/2, even t≤B/2 leaves degree Ω(b).

**Regroup mixed bits.** Distribute individual bits among g≥3 balanced groups without regard to the source block. Put C in one group and negate the final group's contribution. Project their aggregates into H=2b+1 bit point words using c slices. Chain g−2 complete additions on the first g−1 aggregates, connecting the last addition output directly to the last group's projection. With J extra edges per addition including its output, the count is

    E = (g−1)H + cB + (g−2)J,
    Δ_front = max(c,ceil(B/g)+ceil(H/c)).

Any larger internal degree must also be counted. The [G7 arithmetic construction](../cycle2/G7.md) has J=Θ(b) and degree O(b^(3/4)). Optimizing over g and c in [costs.py](costs.py) models the front end with J=H. It also tests g=2 using the dedicated joint equality above. Asymptotically E≥(g−1)H and Δ≥B/g imply EΔ=Ω(b²), so s=Ω(b^(20/19)). Choosing g,c of order b^(1/19) attains this power. Regrouping avoids the original block words but reintroduces enough full-width aggregate words to recover the previous barrier.

**Replace exact equality by a short fingerprint.** Consider a random K-tag function on points, independent of the seeds, with four-wise independent uniform outputs. Let N≍r be the number of addresses, Z the number of true rows, F the false tag matches. Then

    E Z=N/r,    E F=N(1−1/r)/K.

For fixed seeds combine all untrue rows with the same unordered endpoint pair {A,D}. Denote their multiplicities by m_e. Distinct edges have pairwise independent collision indicators even when they share an endpoint. Hence

    E[F | seeds]=(N−Z)/K,
    Var(F | seeds)=(1−1/K) Σ_e m_e²/K.

Here the dependence between the left and right lists matters. For the direct uncentered split, E Σ_e m_e² ≤ N+2N(N−1)/r. To see this, take distinct rows. If their ordered endpoints coincide, their full sums coincide. The difference of their canonical seed coefficient vectors is nonzero, so this happens with probability 1/r or less. If the endpoints are reversed, a left endpoint equals a right endpoint. The left includes U_1 with coefficient one and no right term involves U_1, giving the same bound. Sum over ordered pairs. This argument does not assume independent half lists.

By Markov, Pr[Z>N/4]≤4/r. On the complement, conditional Chebyshev followed by averaging gives Pr[F<N/(2K)]≤O(K/N)+4/r. Thus choosing one uniformly random surviving address (failure if none exist) has point success at most O(K/N): outside this exceptional event it is ≤2K Z/N. A strategy that checks every surviving address instead pays at least E F in false checks. Either strategy needs Ω(N/K) work per success or more, even granting free generation of tag matches. For log₂ K=o(b) this is 2^{b−o(b)}. This is a scoped obstruction to independent random fingerprints and these two recovery policies. It does not cover correlated hash families selected using the seeds, smarter ordering, or implicit bulk disambiguation.

The test [fingerprint.txt](fingerprint.txt) verifies both conditional moments by enumerating every tag function on order five. For (2,2) blocks with four tags the single-survivor success was 0.50675 versus 497/625 for exact point existence.

## Remaining question

The two local predicates jointly carry the whole input, keeping degree large. Splitting them by producing explicit point words recreates the incidence cost. A genuinely different approach would require a connected witness whose internal predicates each see a small fraction of the choices and whose consistency constraints do not route full group words between every such fraction. The preceding estimates do not exclude that possibility.
