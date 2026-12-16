# Lower bound with witness-selected weights

This section extends the [G19 one-witness bound](../g19/ACQUISITION.md). It allows the final selection of decompositions to depend on the entire pool of targets and witnesses. Independence is required of the original uniform target draws. Fix a list of at most n columns in advance. The bound does not require uniform list entries or distinct images. A final projected relation may use at most one row per draw.

## Counting the formal choices

Fix a set W of nonzero coefficient multisets, possibly of different lengths between 2 and m. Include every multiset that could be used, allowing the selection rule to ignore any subset. Even allow repeated positions in a row. Define

    M = Σ_{a∈W} ∏_c binom(n+k_c(a)−1,k_c(a)),     D=M/r,     τ=B D,

where B is the number of independent draws. The count assigns one multiset of point indices per coefficient class. Distinct formal choices can merge into the same vector, including zero. This can only enlarge the union bound. Padding a smaller list to n is harmless.

For a fixed length m, letting F be the [orbit factor](FAMILY.md), the product formula gives

    n^m F ≤ M ≤ n^m F exp(m²/(2n)).

Indeed the log of the correction on each summand is at most Σ_c k_c(k_c−1)/(2n). With the [coverage cap](COVERAGE.md), n/L≤1+1/m+1/L and L≥64m², hence x≤D<4x.

## Any selection with one row per tag

For n≥32, 2≤m≤n/4, m<r, γ=1/4096 and τ≤γn/2, set z=16eτ/n. Then

    Pr[any dependence with distinct tags]
         ≤ z/(1−z) + n exp(−n/256) + τ/(γn−τ)².              (1)

Here are details including the changes for variable row types.

A minimal dependence is a circuit of size q≥1, with a zero row permitted at q=1. Let p_q denote the probability q independent uniform **formal choices** form a circuit over F_r. For fixed target indices and fixed formal choices the chance of all q equalities is r^(−q). Thus the expected number of available formal circuits is at most binom(B,q)D^q p_q≤(eτ/q)^q p_q. This identity for counting bypasses any assumption about the distribution induced by a selector.

Condition on each row's type a, drawn in proportion to its summand in M. In each class of each row restart a Pólya urn with one ball of each of n colors. Draw k_c times, returning the ball and adding one of its color. A count vector (h_i) occurs with probability k_c!/[n(n+1)⋯(n+k_c−1)] since the ordering count cancels ∏ h_i!. This is uniform on multisets. Conditional bounds below are uniform over type choices.

Let S be the total number of underlying positions, 2q≤S≤mq. No column occurring exactly once is possible in a circuit since both its weight and row multiplier are nonzero. At least half of the S positions must repeat earlier indices. At each step at most S initial balls and S reinforcement balls have such indices, so the chance is at most 2S/n. For S<n/32 a union over repeat positions gives the conditional bound (8S/n)^(S/2). Put a₀=S/q≥2. The q-th root of its contribution is at most

    (eτ/q)(8S/n)^(a₀/2) ≤ (8eτ/n) a₀ 2^(2−a₀) ≤ z.

This works also for noninteger a₀ since y 2^(2−y) decreases for y≥2. Sum from q=1.

For S≥n/32 and q≤γn choose q−1 candidate pivot columns. Expose their counts by class and by row. If independent they fix a left null vector up to scale. For a circuit all multipliers must be nonzero. Pair off the remaining columns, leaving at most one unpaired. Expose the unpaired count and every pair total in each class and row. The unexposed splits are independent uniforms from zero through their respective totals. In every occupied pair hide one positive-total split and reveal the others. Its coefficient in the first-column equation is a nonzero weight times a nonzero multiplier. At most one split works since its total is ≤m<r. Survival is at most 2^(−H₁) for H₁ occupied pairs.

Average this bound dropping the pivot requirements. During the first ceil(n/32) urn draws, at least n−γn−1−2(n/32) initial balls lie in fresh pairs. The current urn has at most n+m balls, so each draw discovers a fresh pair with probability at least 1/2. Iterated expectation gives E 2^(−H₁)≤(3/4)^ceil(n/32)≤exp(−n/128). Union over the pivot sets gives a factor binom(n,q−1). Together with (eτ/q)^q the prefactor is at most (e²γn²/q²)^q. Its logarithm is at most γn(2+ln(1/γ))<n/256 by monotonicity for q≤γn. Sum the resulting exponential bound over q. For variable S one can add the two bounds for each q before averaging over types.

A circuit with q>γn requires more than γn nonempty independent draws. Their count is binomial with mean and variance at most τ. Chebyshev gives the last term in (1).

For any fixed positive success probability, (1) requires Ω(n/D) draws as n grows. Taking a sufficiently small multiple makes the first term arbitrarily small and the other terms vanish. Truncating an eventual success procedure by Markov gives the corresponding expectation lower bound on a fixed dictionary. For the proposed fixed-length construction this gives Ω(A) at its cap. For one fresh unscreened seed add at most m²/L for exceeding the cap, which tends to zero if A/m²→∞. Independent trials with the stated deterministic budgets have constant verified-success probability and O(A) expected total draws. The lower bound covers neither many witnesses per tag nor an adaptive search across many dictionaries.

## Can cancellations make a smaller dictionary sufficient?

Repeated point inputs can be identified at the start of a signed program. Substitute the identity at every surviving zero-coefficient source. Simplifying gives a program for j≤m nonzero columns with at most the same g additions. At this support size the surplus can be g−j+1. Applying (2) of [the coefficient proof](FAMILY.md) before taking roots gives the simultaneous estimate

    j! F_j ≤ B_C^m (g−j+2)^(g+1),      2≤j≤m,

where F_j counts every reachable multiset of size j. The constant remains uniform because j and the new surplus are both O_C(m). Terms of support zero give just one row. Those of support one have at most 2^(g+1) coefficients per column by lifting the program to signed integers. Their total chance over B draws is at most B(1+n 2^(g+1))/r and can be added to (1).

Here is a regime where the threshold is sharp even after these relaxations. Let m grow, take F_* from the explicit construction, assume 2^t<r, A=R/F_*^(1/m), A/m²→∞ and

    ln(A/m) − (g+1)/(t+1) → +∞.                              (2)

For t proportional to m the last condition is automatic. It also holds in the published arity regime m of order (ln b)^(1/4) with r of bit length comparable to b, even at t=0.

For a sufficiently small fixed c>0 pad any list of size ≤cA to n=floor(cA). The contribution M_j of support j is at most exp(m²/(2n)) n^j F_j. Since

    (g−j+2)^(g+1) ≤ (t+1)^(g+1) exp((m−j)(g+1)/(t+1)),
    m!/j! ≤ m^(m−j),

the sum for j≥2 is at most

    B'_C^m n^m F_* Σ_{d=0}^{m−2} [(m/n) exp((g+1)/(t+1))]^d.

We used the proved lower bound for F_* to absorb constants. The series is bounded by (2). Choose c small enough that D for this whole pool decays exponentially in m, using A^m F_*=r. For B=O(A) this gives τ=o(n), so (1) tends to zero. The support-zero and support-one terms vanish too since r≥(A/m)^m, g=O(m) and A/m²→∞. Therefore **no such small preselected dictionary attains constant probability in O(A) draws**, even granting free access to all signed schedules. Together with coverage this identifies the minimum list scale up to constants in this regime.

This additional claim concerns list size at a draw budget. It does not give a universal Ω(A) draw bound at unbounded density. For any n=Θ(A) with bounded formal density D for supports two and above, (1) and the support-one estimate do imply Ω(A) draws. If (2) fails, the displayed sum still bounds the contribution but the geometric comparison can be weak.

[Offline and projection checks](acquisition.py) · [Values](acquisition.txt) · [G19 split tests](../g19/lower.py)

## A reference case with every witness

One corollary isolates the obstacle for the next goal. If the n column images are independent uniform group elements, the bound (1) also applies when every witness is allowed on every tag. This transfers [G15's augmented argument](../g15/RANK.md) to the shared weighted model.

A minimal nonzero projection comes from a circuit. Any proper dependent subfamily would project to zero by minimality, and subtracting a multiple to eliminate one row would preserve the nonzero projection with smaller support. Therefore the q augmented equations on column images and targets have rank q, including when tags repeat. They hold with probability r^(−q). Count at most B^q choices of tags and divide by q! since the tagged rows in a minimal net circuit are distinct. This restores the same (eτ/q)^q p_q bound. For the long tail first deduplicate merged rows on each tag. Two different remaining tagged equations are nonproportional by the unit target entries. Their indicators are pairwise independent, so the mean and variance of the total available count are each at most τ. Chebyshev again gives the last term of (1).

The deduplication in the tail matters for mixed multiplicities and cancellations. Conditioning this argument on a prescribed coordinate list loses the joint r^(−q) probability. In the bucketed model pairwise inclusion and many independent target draws alone give no such rank law. The next question is whether the same conclusion survives that loss.
