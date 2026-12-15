# Isolating the diagonal rectangle

Use the reduced variables of #8264 with heavy sites 1,2,5,6.
Write λ=l_3 and p=Z_33/λ. The other light sites 0,4 form one
pair with total mass 1−λ and internal retention u equal to their
Z block sum divided by 1−λ. Thus b=λp+(1−λ)u.

For each cross sign pair w let y_w be the part of F_w incident to
3. The heavy weighted contribution from this label is at least

    [y_w²/λ + (F_w−y_w)²/(1−λ)] / F_w.

Sum and use Cauchy with weights F_w. For b<1 the cross contribution
is at least

    1−b + λ(1−λ)(p−u)²/(1−b).

For b=1 both retentions equal one. This strengthens the heavy
trace inequality whenever the retentions differ. The isolated
row also requires, by Cauchy with weights h_i F_{3−i},

    λ(1−p)² ≤ (M−p²/s) Σ_i h_i F_{3−i},

where 3−i denotes vector difference. Its four sign pairs are
distinct, so the sum is at most (max h_i)(1−b).

Write D=X_15+X_26, C=h_1 h_5+h_2 h_6 and v=Z_04/√(l_0 l_4).
The sole light off-diagonal entry consumes the vertical label
budget. Weighted Cauchy on X_15,X_26 gives

    v² ≤ M D−D²/C ≤ M² C/4.

