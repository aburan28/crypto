# Transporting the shell certificate after #8281

Fix the normalized chart masses and start from the centered
#8280 response there. For a candidate table use the notation
N, y, r, D, G of #8281. Multiply the original circle residual
by (D₀+εG₀)/N. The loop numerator becomes q_ii² divided by
[m_i(1+εr_i)]². Scale its tangent t_i by (1+εr_i) to keep
the direct loop coefficient fixed. On every retained cell ik
scale the combined cost coefficient T by

    (1+εr_i)(1+εr_k)/N.

The perspective coefficients H,J are unchanged except that
horizontal denominators become D_w+εG_w. Thus the linear
certificate acquires the terms

    g M ε [(1+ΣY)D₀−G₀]/N − ε Σ_internal J_e G_{w_e}.

The other changes are the constant tangent squares and the
penalties (T−P)²/(4C), with the new C formed from the scaled
loop tangents. There is no division by a missing horizontal
mass. The remaining dependence on the table is through y,
its sum, the heavy trace and the light labels. To control it,
retain the perspective and cost square surpluses or vary H,J
at first order to cancel the extra table coefficients before
bounding remainders. Test the inactive labels with their
strict center slack. For a proposed budget M+c ε also include
its changes to the row charges, circle trace and C.
