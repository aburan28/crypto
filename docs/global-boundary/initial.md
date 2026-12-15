# Removing the marginal neighborhood

Use the attained square-face reduction and the support
restrictions from light completion. The two probability
vectors h,l leave five free real parameters. Seek a dual
certificate valid on boxes in these five parameters, with
no enumeration of cell supports.

At fixed h,l assign nonnegative prices p to the cost rows.
For any upward label w with cells (i,j), write its mass
as F and its shares as u_ij. The weighted cost minus light
mass credits c_j is

    F Σ [(p_i+p_j) u_ij²/(h_i l_j) − c_j u_ij].

For any scalar t, a lower bound after factoring out F is

    t − Σ h_i l_j (c_j+t)₊² / [4(p_i+p_j)].

This follows by adding t times one minus the sum of shares.
Nonnegativity excludes a gain on the whole label, including
the F=0 case. With fixed prices and t the sum is bilinear,
so its maximum over a pair of clipped marginal simplexes
occurs on vertex pairs. The same operation on horizontal
labels must retain the shared heavy mass for light edges.

Next combine these inequalities with the circle tangent
and the existing light-column exclusions. Test near the
surviving regions at 1.99 before increasing the budget.
