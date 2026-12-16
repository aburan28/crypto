# Joint convexity after #8274

Fix both positive marginals h,l and the budget M. Vary the three
actual tables X,Y,Z subject to their linear marginal equations.
Every cost is a quadratic over an affine label sum times a fixed
positive factor. Use closed perspectives at vanished labels.
Writing p_i=X_ii/h_i or Z_ii/l_i and D_0=tr X, the circle reads

    Σ p_i²/(1−E_i/(2M²)) ≤ M D_0.

The right side is affine, and the left side convex because the
energies are convex and the perspective is nondecreasing in E.
For D_0=0 impose the original zero-denominator conventions and
check equivalence separately. Passing laws at two have D_0>0.

If two optima have the same marginals the midpoint passes and
#8274 forces equality in every circle tangent. Each light loop
is positive, so its entire row of costs must agree by strict
convexity of squared norm. The diagonal numerator must agree
too, giving a common D_0. The same perspective equality fixes
all heavy loop numerators, including the zero cases.

Check recovery from light costs by the label sums for Y. The
two axial masses should agree by equality in the perspectives
for 45 and 46, since their costs agree and are positive. For
56 use the same argument or the simultaneous absence of 12.
Then total mass fixes the opposite diagonal. With common row
sums and axis totals the remaining heavy cycle is determined.
Next quantify these equality conditions and derive a separating
dual for the marginal search.
