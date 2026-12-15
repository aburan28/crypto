# Rescaling the near-optimal region after #8290

At fixed ε set h=√a. In original chart variables expand the
20 retained coordinates as q*+h v+h² w. The omitted coordinates
have size h² r by #8290. The two normalizations and nine tight
constraints force v into their common tangent space by strict
positivity of the active multipliers. For a new label the order
h² cost contains r_e² divided by the whole label mass of r.
Keep this perspective intact.

Combine the nine second-order inequalities with their prices.
The w terms cancel after adding the normalization multipliers.
Expect a necessary condition

    Hessian[v,v]/2 + leakage(r) ≤ budget derivative.

Check rank of the 11 linear forms on the retained coordinates.
Stationarity makes one row redundant. Rank ten allows solving
for w with prescribed normalization
corrections and eight equal negative residuals. The weighted
identity then forces the ninth to match if the slack is chosen for
every strict point. Approximate boundary points by dilation.
This would prove sufficiency and a product-space limit with one
shared budget. Check the reduced zero-label convention separately.

The entry constants then come from the inverse constrained
Hessian, one diagonal per unordered cell. The leakage constant
comes from minimizing the homogeneous loss on each new label's
unit simplex, including the target potential terms. Use interval
continuation on the existing partition and verify the formulas
against direct ordered derivatives and feasible perturbations.
