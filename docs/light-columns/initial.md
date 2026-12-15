# Keeping individual light columns without increasing degree

Use the notation of #8267. For light site j write m_j for its
cross mass, F for total cross mass and D_j=Σ_i h_i z_ij for the
weighted cost in its cross column. Then

    m_j² ≤ l_j F D_j,      F ≤ Σ_i h_i C_i.

Indeed upward labels at a fixed light site are distinct. The
second inequality is the aggregate Cauchy bound. For every u≥0,

    2u m_j ≤ D_j + u² l_j Σ_i h_i C_i.

Multiplying by SN gives a new residual of the same degrees as
the earlier light inequality. Move all internal terms to the right.

    2u S x_j² ≤ N Σ_i n_i z_ij + u² x_j² Σ_i n_i C_i
        + 2u x_j² Σ_i n_i d_i d_j
        + 2u Σ_{k≠j} x_j x_k Σ_{ab parallel to jk} √(n_a n_b z_ab z_jk).

In particular the earlier interpolation works unchanged, with
the S correction scaled by 2u x_j². For a cheap first pass use
max n_i times B_j in place of the weighted column sum. Even
better use twelve nonnegative cross slots with prescribed row
and column sums. Their label sums are bounded by M.

At the aggregate example in #8267 the column at site 4 has
m_4 > .34·25/43 and D_4=.085. Taking u=1 already gives a
contradiction since 2·.34·25/43 > .085+.334·25/43.
Thus no parameter refinement is needed to remove that example.
