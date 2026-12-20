# Block design route after #8213

For a base and target, adding a missing label introduces rows with
a private coordinate. Eliminate one pivot and take the remaining
span U_x in the quotient by old rows. Except for mixed rows the
joint extra defect is the dimension loss on summing these spaces.
Pair intersections are negligible on average by isolation smoothing.
If one affine triple shape yields positive mean extra defect then
on good samples Ω(N²) bounded-codegree triples support a relation
with one nonzero vector in each U_x, after truncating dimensions
at a fixed large constant. All two-label marginals are uniform.

Choose one relation per edge. Maximize retained edges minus δN
times the sum of dimensions of the retained coefficient spans
W_x within the blocks. For small fixed δ retain Ω(N²) edges.
Dropping a hyperplane costs ≥δN edges in each active block.
Thus each block has Ω(N) disjoint row bases. In W_x coordinates
let A_x be its relation coefficient matrix. Scale rows jointly by
weights exp(s_e), s_e≤0. Minimize

    Σ_x log det(A_xᵀ diag(exp s) A_x) − (C/N) Σ_e s_e.

Cauchy–Binet averaging over disjoint bases shows coercivity for C
large since each edge touches only three blocks. At the minimum
the sum of block leverage scores per edge is ≤C/N. Whiten blocks
separately. The full Gram matrix has identity diagonal blocks and
off-diagonal squared Frobenius sum O(1) by bounded codegree.
Hence nullity O(1), forcing the retained vectors to span only O(1)
dimensions in the original quotient. But Ω(N) labels then each
have a nonzero vector in this fixed small span. A sufficiently
large fixed uniform tuple must often have extra defect, contradicting
#8213's adjacent increment continuity telescoped over that tuple.
Quantify by retaining the dependence on density and dimension.
