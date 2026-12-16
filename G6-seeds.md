# G6.1 · Does one APS relation require a large random lookup table?

## Why this changed the priority

[Akshima et al., preprint 2026/3187](https://opencryptology.org/2026/3187) report a classical expected time of 2^{O(b/(log b)^{1/4})} for b-bit prime fields. The [paper and artifacts](https://github.com/bochum-crypto/subexponential-ecdl) use a compact Boolean tensor network encoding with hashed factor bases and linear algebra. The authors place the estimated crossover far beyond deployed sizes. Their result, if applied as stated, is already asymptotically below rho for r ≍ p. The [lab implementation notes](../crypto/docs/hashed-ecdl.md) document small-case checks. None of our experiments audits the contraction theorem or demonstrates a practical speedup. The interval proofs in G3–G4 require *known labels by rejection and explicit halves*. They do not apply to the published approach.

A natural question is whether the single-relation reduction can get similar compactness. An arbitrary uniform n-subset of r positions needs at least log₂ binom(r,n) bits in a fixed-width exact membership representation, by counting the different truth tables. For random signed abscissa orbits use (r−1)/2 as universe size instead. This is an information bound on encoding an entire arbitrary set without auxiliary input. It is not a bound on search or on the edge count of networks with externally stored tensors. In particular it does not cover biased families.

## A short-seed alternative, with proof

For each block i draw independent uniform labelled points U_i,V_i as in G1. Use entries

    R_ij = U_i + [j] V_i,     0 ≤ j < n_i ≤ r.

Each entry inherits known labels by the same affine combination. A canonical signed row with first sign + has coefficient vector

    (1,j_1, ε_2, ε_2 j_2, …, ε_m, ε_m j_m)

on the 2m seed points. Over odd F_r distinct canonical rows are nonproportional. The first coordinate fixes the scaling, and each pair recovers its sign and index. Therefore for N = 2^(m−1) ∏ n_i and q=(r−1)/r²,

    E Z = Nq,    E[Z(Z−1)] = N(N−1)q².

The proof is G1's rank calculation on the seed vectors. It includes the case that a step happens to be zero. If unique abscissas are imposed afterward the moments need not be exact. Any two different positions are pairwise uniform by the same rank argument, so conditioning away zero or equal/opposite entries changes point success by ≤ (Σ n_i)²/r in absolute terms when feasible.

The labels require 4m random residues and O(m log r) group work. For explicit enumeration each list then takes O(n_i) additions. At balanced N ≍ r the full signed half-list method still takes Θ(√r) records up to rounding and imbalance. The short description has not reduced that cost.

**Stress test.** [seed.py](seed.py) enumerates all seed-point vectors for (r,m,n)=(3,4,2),(5,3,3),(7,2,5). It counts individual and pair events and uses independence of the identically distributed denominator vector to combine them. [Results](seed.txt) confirm both moments, including exceptional seeds. The exact test checks pairwise independence, not independence of larger collections.

**Scaling child.** For b=log₂ r and balanced growing m with m log m=o(b), choose block sizes near 2^((b+1)/m−1), rounding up. Then N/r tends to one, and the description is O(mb) bits. For m near (log b)^(1/4), the input is short enough to ask about compact verification, but a naive simultaneous double-and-add circuit for the selected indices has roughly b scalar bits in total. Expanding a separate O(b)-edge group-law gadget per bit budgets O(b²) edges, too large for the cited low-degree contraction estimate to imply a saving. This is an upper estimate for a particular encoding, not a lower bound. A table lookup instead needs its address edges, stored values, degree and residual contraction explicitly priced.

**Falsification child.** If the labels are compressed further by making every step a known radix multiple of one point and fixing all signs positive, the sum may simply be U+[J]V with J the concatenated index. With a full radix range this is the original scalar problem in different notation. Short seeds and good relation counts by themselves prove no improvement. The independence of the steps above avoids that particular known radix collapse. The next task is a compact witness representation that uses their independence.
