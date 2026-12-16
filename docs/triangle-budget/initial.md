# Extending the aggregate inequality to three light vertices

After #8266 the only boundary problem below two has a heavy square
and a translated light triangle. Use the four heavy equations of
that note unchanged. Keep three loop costs and all three light
edge costs. Write C_i for the total cross cost in heavy row i.

Write light shares as x_j²/N where N=Σ x_j² and one largest x_j
is one. With S=Σ n_i and h_i=n_i/S the fifth inequality becomes

    SN ≤ N Σ n_i C_i + Σ_{i,j} n_i x_j² d_i d_j
          + 2 Σ_{j<k} x_j x_k Σ_{ab parallel to jk}
                √(n_a n_b) √(z_ab z_jk).

Here i,a,b are heavy, j,k light. Parallel means identical directed
difference after orienting the heavy edge, counting it once.
Indeed the weighted cross cost dominates total cross mass and
the remaining two terms are SN times total light-block mass.

The heavy square roots simplify for vertical edges as before.
For horizontal and diagonal edges the new coefficient contains
√(p(1−p)). On each p interval use a tangent upper bound at the
midpoint, which is affine in p. All other factors are nonnegative
monomials in t,w and the two free x coordinates, so interpolate
the right sides from above. The left side correction uses both
light-coordinate variance bounds in place of the single r term.

Try separate static cuts with heavy and light target energies.
For any nonnegative weights a_i, at budget M the circle test gives

    (Σ a_i d_i)² + Σ a_i² E_i/(2M) ≤ M Σ a_i².

Linearize each squared cost at a rational target. The two axis
labels each have a single light edge, and one diagonal has a
light edge too. Use all three joint label bounds.
