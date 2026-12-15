# Cost of a witness that selects its coefficients

## External inputs and scope

The bit estimates are conditional on the cited results as stated. The elementary coefficient, coverage and rank proofs here do not depend on their validity.

* [Akshima et al., full text](https://opencryptology.org/2026/3187/text), Corollary 1, the point and hash predicates, Lemmas 9–14 and Figure 7 give the comparison architecture. A constant number of field operations on canonical d-bit words, including products of two variable inputs, can be tested with O(d) Boolean edges and O(d^(3/4)) degree. Their separate lists need m−1 group additions and one decomposition per nonempty draw. They charge 20(floor(10mL)+1) draws per trial and bound verified success below by (1−1/r)/10 for prime r. Their L is a per-slot scale. Here L counts the one shared list.
* [Boolean tensor contraction theorem, lines 943–987](https://github.com/openai/math/blob/main/preprints/The-Exponential-Time-Hypothesis-is-False-October-25-2026/build/quantitative-reduction.tex) permits a polynomial description and polynomial-time local entry evaluation, a bipartite graph with O(s) bit edges, polynomially many vertices and maximum degree ≤ceil(s^(9/10)). Its precision and truncation parameters can be linear in s or smaller. Its bit time is polynomial in input size times 2^O(s/√log s) and its workspace polynomial. The local-entry model is essential here.

Take b-bit coordinates, 2≤m≤b, prime r comparable to p, t≤Cm and g=m−1+t. Count coprime bounded cofactor handling separately. No claim about an infinite supply of a particular curve family or a numerical crossover follows.

## Seed, list and arithmetic

Use [the fixed-code construction](COVERAGE.md). For compressed points choose a prime H in [2^(b+1),2^(b+2)), write d for its width, K for the number of buckets and l=log₂K. Prime sampling as in the reference, computing F_* by factorials and exact integer rounding of w need expected polynomial bit work. F_* has numerator and denominator of O_C(m log(2m)) bits. The inequality for w can be evaluated with polynomial-size integers. A seed table has K independent nonzero slopes and offsets, plus an optional prehash. Expected random bits with rejection and stored bits are O(Kb) per trial. Direct membership costs code extraction, one lookup, one or two affine evaluations and comparisons on O(b)-bit words. Sequential scans of this polynomial table suffice.

For an unknown tuple inside the predicate, check canonical point validity including the identity. Construct the compressed code and bucket bits, with a constant-size field evaluation over H for the optional prehash. For each point expose the 2d-bit hash coefficient word in chunks of width at most floor(√b). Each local lookup receives that chunk and its l address bits and checks against the seed in the fixed description. This costs O(d+l ceil(2d/floor(√b))) bit edges with copy trees, and degree at most floor(√b)+l. Each address uniquely determines the word. Compute the variable-input field product and sum, enforce the canonical image and compare with w. The [G19 selector analysis](../g19/COSTS.md) applies directly. A single ml-port vertex can enforce distinct addresses and increasing order in every equal-weight run. Those runs are fixed for this construction. Every group addition, including exceptional cases, uses a constant arithmetic predicate and costs O(b) edges. A known bounded common multiplier after the sum adds O(log(2h)) group gates.

## Wiring for order choices

The weight family has factorial size and a polynomial description. Choose z=ceil(log₂(m+1)). Each base parent and each element of a layer permutation is a z-bit integer. For the [construction](FAMILY.md), the total number of control bits is

    D₀ = z (l₀−1 + Σ_h h) = O_C(m log(2m)),

where l₀=min(m,t+1) and the sum counts all layer lengths including the final partial layer if present. Encode parents and indices starting at zero. The local routine checks every range and permutation and constructs a fixed-length acyclic sequence of operand indices as in [plan](families.py). No guessed full scalar words or tables of possible chains are required.

Use point words of width v=O(b). Number the m input wires first and the g gate outputs in evaluation order. The addition gadgets have two operand ports each. The wiring relation is tested one slice of up to z bits at a time. Each slice vertex has two groups of ports.

* the same D₀ control bits, replicated by equality trees,
* this slice of all m+g source words, all 2g operand words and the desired output word.

After checking the controls, require each operand slice to equal its designated earlier source slice and the last gate output to match the desired word. The desired word may instead feed the common cofactor multiplication. All source words connect to their point or arithmetic predicates. Equalities and the common control word prevent choosing a different program at each bit. An invalid control has no completion. A valid control and tuple determine every gate value. One can check these conditions by polynomial-time scans and comparisons using polynomial space. The number of router incidences is at most

    (m+3g+1)v + D₀ ceil(v/z) = O_C(mb).

The router degree is at most (m+3g+1)z+D₀=O_C(m log(2m)). Since m≤b, this is O_C((mb)^(9/10)), as are the selector, address and arithmetic degrees. Copy trees have constant degree and linear overhead in the number of incidences, including equality interfaces for membership and pinning. Edge subdivision yields a bipartite graph at linear cost. Set s to a sufficiently large fixed multiple of mb to cover the constants. The graph and all local descriptions have polynomial size even with repeated copies of the seed description. The degree estimates do not assume that a lookup or arbitrary permutation is a single small-fanin Boolean gate.

[Sliced router checks](routing.py) verify full control words and all individual bit flips of each tested source, operand and target interface. [Sizes](routing.txt) count router incidences before copy trees and subdivision. The numbers are separate from the hash and arithmetic costs.

## Cold work per verified success

With E bit edges and Boolean entries the number of satisfying assignments is at most 2^E. Choose precision E+1 and truncation length one, sufficient for exact nonemptiness. Pinning a bit prefix preserves the asymptotic bounds. Charge

    W₀ = poly_C(mb) 2^O_C(mb/√log(mb))

bit operations and polynomial workspace for **each** pinned query under the theorem. Use an initial query on every draw, even misses. On a hit, fix point words and all controls by prefix queries, O(mb+D₀) further queries. An enumeration of all U_T point-and-control witnesses can use O(1+(mb+D₀)U_T) queries by prefix search, with no need to enumerate the internal gate wires. The mean output count per fresh target over seeds is αx from (1) of [coverage](COVERAGE.md). On a deterministic draw cap linearity bounds expected total outputs by Bαx even with a common seed. Conditional costs on a rare seed can be larger.

In one trial with B=ceil(3200(n+1)/x) budget up to B pairs of random residues, O(B log r) group operations making target points and B initial tests. Retain at most n+1 successful rows and stop on observing too many distinct columns. Dense elimination and a dependence certificate require O(n³) field operations and O(n²) field elements. There is no need for a B-column tag matrix for the single-witness rule. Store O(n(mb+D₀)) additional bits for the witnesses, tags and points plus the seed and contractor workspace. Dictionary maintenance by direct comparisons and other indexing work fit within polynomial factors in n,m,b.

For k retained rows, recheck all km point memberships and bucket orders, verify permutation and parent constraints, recompute coefficients by the forward scalar chains in O(k(m+t)) field operations and verify each point sum with g additions. Recreate labelled targets in O(k log r) group operations if needed. Check merged incidence cancellation, the two public projected coefficient totals, denominator nonvanishing, inversion and public equality. This needs O(km+n) additional field operations for sparse incidence lists plus O(log r) group steps for the final equality. Charge bit arithmetic on O(b)-bit words, certificate storage or replay and all failed attempts. For independent trials with stopping upon success, cold expected work equals setup plus unconditional mean trial work divided by trial success probability, at least (1−1/r)/40. This includes seed, cap and denominator failures and does not charge only the winning trial.

In particular, up to polynomial factors in mb, the bound is

    O_C(A W₀ + A³),      A = R/F_*^(1/m).

The matrix term is a conservative dense budget. With m growing the count of independent attempts can fall by a factor m^d at t=d(m−1) for fixed d. The general upper bound still has leading form

    2^O_C(b/m + mb/√log b).

Indeed ln F_* divided by m is O_C(log m) in absolute value. In the regime m of order (log b)^(1/4) the cited 2^O(b/(log b)^(1/4)) bound has the same order in the exponent. An increase in the hidden edge constant can cost much more than these polynomial draw factors.

## Fixed addition budget check

Keep g fixed but allow s₀=g+1=m+t input positions. Equal weights with s₀−1 additions have G19 list scale A₀=r^(1/s₀)(s₀!)^(1/s₀). When both constructions meet their size conditions,

    A₀/A = Θ_C( (t+1)^(1+t/m) exp(−t ln r / (m(m+t))) ).

This follows by substituting the [coefficient estimate](FAMILY.md) and Stirling bounds. At t=m−1 and the published arity, this ratio tends to zero. Even a plain equal-weight sum can therefore take fewer draws at the same number of additions if more slots are permitted. It pays for s₀ input encodings and membership tests. There is no equal-edge comparison without pricing those interfaces. The theorem optimizes the full-support coefficient factor at **fixed m and g**.

## Test oracle

The [held-out program](panel20.py) explicitly checks the small public curve, enumerates a point cycle with O(p) setup and inspects every code for each threshold. Its seeded membership routine also checks K selected coefficient words. With list size n₀ and S controls it visits S times the falling factorial (n₀)_m tuples, charging O(m) selection work each. For V accepted representatives it builds dense rows, checks uniqueness and independently verifies sums by cycle indices, uses gV group additions and computes full rank for diagnosis. Dense storage is O(n₀V) coefficients plus hash keys, point-arithmetic cache and row containers. The streamed rank test counts modular multiply-subtracts and scales including the extra tag columns for the all-witness control. This deliberately explicit process can visit order r candidates or more even at constant density. It measures incidence, arithmetic calls and rank. It does not implement the contractor or report its time.
