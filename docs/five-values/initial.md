# Five affine values

Five values spanning dimension three have a one-dimensional
space of affine relations. A repeated nonzero difference yields
either a midpoint triple or a parallelogram, never both since
the coefficient supports differ. Thus only two collision patterns
survive #8248. The remaining vertices are outside the affine hull
of the relation support, even after adjoining each other.

Write q_ij for symmetric class flows, m_i for row sums, and s_w
for total flow of difference w. For fixed masses the inequalities
Σ_{j−i=w} q_ij²/(m_i m_j) ≤ 2s_w and Σ q_ij²/(m_i s_{j−i}) < 2
are convex in q (indices denote the affine values). Seek dual
certificates via q²/s ≥ 2a q−a²s with a depending on m. For a
unique difference its contribution is exactly q_ij/m_i. Track
small masses explicitly since uniformity cannot be assumed.
