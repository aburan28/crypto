# Moving the dual with the marginals

Start with the exact certificate of #8276. Write d_i=m'_i/m_i.
Keep the prices μ,ν,g fixed, but choose t'_i=d_i t_i. This keeps
the direct loop coefficients 2g t'_i/m'_i unchanged. For each
unordered cell with row and label charge P impose

    B' = d_i d_j B,     c' = g Σ_{incident k} (t'_k)²/(2M²),
    r' = (B'−P)/(2c').

A signed energy tangent is valid, since its residual is a square
and the combined coefficient B' is positive. The denominator
m'_i m'_j cancels exactly in every cell perspective. Hence the
entire linear certificate, including absent-label Cauchy tests,
survives unchanged. On the no-56 branch discard its cost terms
before doing this and keep the old marginal potentials.

The remaining scalar bound is the reference affine marginal
term minus g Σ (t'_i)² and Σ (B'−P)²/(4c'), plus fixed constants.
Expand about d=1, remove separate common linear coefficients
with Σ_H m_i(d_i−1)=Σ_J m_i(d_i−1)=0 and bound the remainder
using c'≥(1−ρ)²c. Small c on unused cells may be costly. Use
the strict affine slack there to leave their tangents at zero.
Next quantify the gradient, exploit freedom to move μ and ν,
and verify bounds over the normalized mass boxes.
