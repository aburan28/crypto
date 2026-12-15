# Moving off the boundary after #8280

Use the same two normalizations as the reduced law and form
the full table with blocks X, εY, εYᵀ, εZ divided by
N=1+ε(1+ΣY). Write y_a=Σ_j Y_aj, h_a=Σ_b X_ab, and
l_j=Σ_a Y_aj+Σ_k Z_jk. For a horizontal label let D_w
and G_w sum X and Z respectively. Put r_a=y_a/h_a on the
heavy layer and r_j=0 on the light layer.

On positive denominators the exact cost relative to the
boundary cost is

    N / [(1+εr_i)(1+εr_k)(1+εG_w/D_w)]

on an internal cell ik. Omit the last factor for cross cells.
Thus the normal derivative multiplies each boundary cost by
1+ΣY−r_i−r_k−G_w/D_w, again dropping the last term on cross
cells. All horizontal labels used by the light triangle are
positive at the #8280 root. On the missing opposite heavy
diagonal G_w=0 identically. On a new upward label the factor
formula extends by zero at zero cells. Check continuity of the
normal quotient jointly as the support changes.

Use the #8280 row and label prices and circle price g times
the candidate heavy trace on the original circle residual.
Its derivative in ε at the root should determine the lower
slope after division by the negative priced budget derivative.
For a matching upper slope, solve the active linear equalities
with both normalization rows, then provide a feasible correction
or an implicit-function argument. Prove convergence of near
minimizers to the certified root before interchanging limits.
