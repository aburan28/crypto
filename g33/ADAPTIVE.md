# Adaptive algebraic probes on the actual affine lists

Consider any search for **one** verified G32 projection in the growing range of [the support theorem](SUPPORT.md). Condition on the targets, signed slice choices, padding and shared pools. The fresh inputs are the M validation endpoints in L independent prescribed-sum blocks. Each block of m is uniform on its slice. Work with the actual point coordinates over F_p, including infinity. The following is a restriction on the way fresh coordinates can control an algorithm. There is no randomness assumption on the shared sum tables.

## Model

Allow unlimited preprocessing of all the conditioned data, arbitrary local calculations on it and reuse across the entire batch. A single adaptive tree can interleave all blocks and both sides of any number of splits. It can use independent coins. Its control and output depend on the fresh points through the following replies.

* Test any polynomial for zero on the coordinate triples of all fresh endpoints. Sum its degrees in the separate blocks, taking the total degree within each block. Charge at least one per test. Let D cap the **sum** of these charges along any path. A polynomial using many blocks can be priced by its ordinary total degree times the number of blocks it touches. The sum definition often costs much less.
* Up to S further binary replies may be completely arbitrary functions of the data. Include any unaccounted address bits, comparisons, choices of polynomials or final outputs that use the fresh points. A leaf specifies the indexed combinations, including the shared tuple for every nonzero bundle. The verifier can reject a bad leaf. Using validation values later to reconstruct the literal points needs no further choice of indices.

A split query may branch on the entire vector of zero patterns for at most V candidates, even if a real implementation only sees their OR, count, first hit, or some nonlinear summary. Charge its **expanded** degree in D. If each candidate induces tests totaling at most Δ, Q such queries cost at most QVΔ, plus any separate tests. Candidate constants, arbitrary restrictions on lists and the choice of split can depend on the transcript. Repeated partial sums, cancelled terms, empty responses and duplicates all fit. This strengthens a single guessed join considerably. It also identifies a restriction. A compressed arithmetic operation that probes an implicitly much larger family, or returns high-degree information about a coordinate in one step, may exceed the degree allowance.

## The bound

Put k=floor(N/(2b⁹⁶)). For a sequence of searches with probability of a verified projection bounded away from zero, the caps must satisfy

    S/k + log₂(1 + poly(m) D/k) ≥ b − O(log b).                    (1)

The factor poly(m) can be taken as a fixed power from the coordinate substitution below. Fixed caps can be imposed on an expected-cost search with constant success by Markov and truncation, increasing them by a constant depending on the success probability. The bound allows adaptive stopping and arbitrary postselection. For randomized searches fix their coins independently of the fresh inputs and then average.

For d live positions take V≤eN^d on the good size event when a slot ranges over one pool. A polynomial number of choices of sets or patterns costs a polynomial factor. With Δ polynomial in b, S=O(k log b), and separate test cost at most Q poly(b), (1) implies

    Q ≥ r N / (N^d poly(b)).                                      (2)

When S=o(k b), Q=N^O(1) instead requires d≥(1−o(1))ℓ. Thus splitting at a fixed fraction of ℓ is too expensive in this model even if all local data are free. [Successive searches](COSTS.md) attain (2) up to polynomial factors for the number of candidate-set queries. The result concerns queries and degrees. It does not imply a Boolean edge lower bound for a general circuit.

## Why successful leaves must identify many inputs

Outside the o(1) exceptional event in the support theorem, every verified leaf specifies more than N/b⁹⁶ distinct active endpoints. For each such position a bundle identifies the exact point. In h=1 it is T₁−U and in h=2 it is U+V−T₁−C with shared sums U,V and common padding sum C. No private coordinate relative to a generator is needed. Discard at most one active position per fully active block. Select k of the remaining positions. They form a proper subset in every block.

Union over at most binom(M,k) such sets. For a fixed set choose one position outside it in each block as the omitted coordinate. The other m−1 values are independent uniform points. Fix all of these except the k selected positions. The remaining experiment has exactly r^k equally likely inputs. At a successful leaf specifying the selected positions there can be at most one such input. The support theorem is used as an event restriction, never as conditioning on these k inputs.

### Coordinate cost of changing the omitted positions

For any choice of omitted position in a block, its value is the sum of a fixed signed target and m−1 negated points. Combine them in a balanced tree by the ordinary chord formulas. Exclude affine infinities and equal abscissas at these operations. At each internal node the two partial sums are independent, with at least one uniform and the other uniform or a nonzero constant, since the nonomitted inputs are independent. Each exceptional comparison has probability at most O(1/r). Union over all m choices in all L blocks costs O(Lm²/r)=o(1). This event is removed once, before counting leaves. Exceptional inputs need not follow the generic formulas.

For clarity, the affine addition slope is (y₂−y₁)/(x₂−x₁), the output abscissa is its square minus x₁+x₂ and the ordinate is the slope times x₁ minus the new abscissa in parentheses, minus y₁. Each operation has a fixed rational description. With a common denominator for both input coordinates of each child, clearing the fixed formulas multiplies their maximum degree by an absolute constant per level. For example products of two child denominators have degree ≤2d for degree bound d. Slope numerator and denominator then have degree ≤2d, the new abscissa uses degree ≤6d and both output coordinates can share a denominator of degree ≤12d. Thus degree overhead C_m=12^ceil(log₂ m) suffices. Negation costs no increase. A test of degree d_i in block i is cleared by the omitted point's denominator to power d_i. Total degree of the resulting polynomial in the selected affine coordinates is at most C_m Σ d_i. This argument also handles a different test in every branch. Excluded inputs do not add a per-leaf probability loss.

### Counting adaptive leaves

For each string of at most S arbitrary replies, supplied in order and padded to S bits, consider the resulting binary tree with only zero tests. There are at most 2^S such strings. Order its successful leaves with the **zero child first**. For each leaf take the product of the polynomials for which the path took the nonzero branch, after clearing denominators. Its degree is at most C_m D. It is nonzero on its own successful input and zero on every earlier representative by the first divergent test. The evaluation matrix is triangular with nonzero diagonal. The products are linearly independent as functions on the selected curve points. This is the polynomial method behind [zero-pattern counting](https://geodesic.mathdoc.fr/articles/10.1090/S0894-0347-01-00367-8/) applied directly to a tree. It does not require a common menu of tests.

Reduce every ordinate power by y²=x³+ax+c. A monomial of initial degree ≤C_m D gives terms with individual ordinate exponents zero or one and total abscissa degree ≤2C_m D. At most 2^k binom(k+2C_m D,k) functions span the result. Overcounting the possible ordinate signs is harmless. Restoring the side strings and selected sets, a bound on success is

    o(1) + binom(M,k) 2^(S+k) binom(k+2C_m D,k) / r^k.

Use binom(a,k)≤(ea/k)^k and M/k≤O(b⁹⁸) to obtain (1). There is no restriction to simultaneous independent oracle calls. All negative replies and all reuse are part of the tree.

## What can evade it?

An arithmetic expression may have huge degree after very few squarings. Binary coordinate comparisons and bit extraction can also give many arbitrary replies. One can disclose the full batch in O(Mb) bits, then a free computation would solve every search. This lies outside the small-S regime and still needs a cold cost calculation. Even a test selecting a specified half of a prime field can use a product of linear factors of degree about p/2, despite its one-bit answer. [The finite test](trees33.py) recovers one of 17 values with five high-degree tests. This distinction prevents converting (1) into a bit-time bound for general verifiers. In particular arbitrary field arithmetic followed by coefficient indexing, algebraic point counting using a succinct high-degree object, and cross-block processing of the full coordinate encodings deserve separate analysis.
