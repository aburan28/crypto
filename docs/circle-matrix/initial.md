# A matrix form of the circle constraint

In #8251 notation take d_i=√z_ii and D=d dᵀ. Weighted Cauchy
shows the corrected diagonal test at M=2 is equivalent to

    D + diag(Σ_j z_ij²/4) ≼ 2I.

For any real vector b this gives a linear constraint in the
#8249 relaxation variables D,z after minorizing each z_ij²
by 2a_ij z_ij−a_ij². Even without tangent cuts the uniform
b case reads (Σ d_i)² + Σ z_ij²/4 ≤ 2n. The first term is
particularly useful when the zero-label mass is known since
√s_0 = Σ m_i d_i. Taking b=m therefore gives a constraint
purely in the masses, the zero-label mass and squared costs.
Investigate its strength on prisms with three unequal paired
masses and on cubes without imposing identical stay and neighbor
probabilities.
