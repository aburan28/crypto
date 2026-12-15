# Endpoint multipliers for a prism

For arbitrary endpoint masses m_x and nonnegative test weights l_x
sum (2) of #8249 with these weights. Stay contributes
(l·d)(m·d) where d_x=√z_xx. Put b_i=√z_{i+,i−} and
g_i=√(m_{i+}m_{i−}). The common flip contributes
(Σ_i g_i b_i)(Σ_i g_i b_i (l_{i+}/m_{i+}+l_{i−}/m_{i−})).
For two distinct pairs i,j the same-bit edges have direct
coefficients l_x m_y+l_y m_x on z_xy and a mixed coefficient
g_i g_j Σ_{x in i,j} l_x/m_x on the product of their square
roots. The two opposite-bit edges are unique and have only
the direct coefficients.

Try to dominate these two-by-two forms by row prices plus
difference prices. The stay term can use the tangent slack
correction from #8252. Explore l_x vanishing with small
masses to regularize mixed terms. Retain all endpoint rows.
