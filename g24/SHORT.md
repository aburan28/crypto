# A logarithmic support upper bound on the arithmetic ordering

Assume the [lattice model](LATTICE.md), m≥4 and L^(m−2)/r→∞. Use the same central tags, constants and basis events, including every Γ_{−i,−j}. Here we exhibit a set of O_m(log r) actual rows that already forces the full tag evaluation restriction. This argument is existential and uses the group coordinates of the targets to choose certain rows. The [cost ledger](COSTS.md) considers what is available without those coordinates.

## A single cube can test a chosen difference

Fix slot i and a step v∈Λ_i of scaled size ≤4δ. For each j≠i, take a movement g_j∈Γ_{−j} projecting to **exactly** v in slot i. It can have size ≤4δ+2mτ. Indeed the remaining m−2 slots have to absorb minus the first coordinate of v as an integer sum. Their solutions form a nonempty coset of Γ_{−i,−j}. Distribute this displacement equally in the first coordinates, set the remaining real second coordinates to zero, and round in that coset. This is where the additional density enters.

For any starting slot point x within distance 1/16 of center, take a first-tag completion with other slots within 1/4 of their centers. The sum of excursions in the cube is at most (m−1)(4δ+2mτ)<1/16. The 2^(m−1) rows using the subset sums of these movements force

    Δ_v^h f_i(x) = 0,                  h=m−1.

This bound uses one cube for an arbitrary step in the stated range. At the lower S scale the proof of the corresponding equation used paths of uncontrolled length.

## Certifying a specified label by a binary expansion

In each slot use the earlier origin o and short basis e₁,e₂. Let P interpolate the h-by-h grid on o+[0,h−1]² in these coordinates, with degree <h in each variable. Include the following tests to show it has **total** degree <h. For every direction e₁+t e₂, 0≤t<h, evaluate along the ray up to parameter 2h−2. Enlarge the original grid to a square of side 2h²+1 by the coordinate h-th differences just proved, so all these evaluations agree with P. Enforce the h-th differences along the rays themselves. This takes O_m(1) rows. The values agree with a polynomial in the ray parameter of degree <h. The restriction of P has degree at most 2h−2 and agrees at 2h−1 distinct parameters for sufficiently large r. For each total degree d≥h the coefficient on the ray is a polynomial in t of degree at most h−1. Vanishing for h distinct t kills all those coefficients. The box and step sizes here fit since 2h²τ per basis vector and hτ are small compared with δ.

Let o+v now be a specified slot point with ||v||≤2δ. Write v in integral basis coordinates. They have size O_m(r) by the inverse of the unscaled two-by-two basis matrix, which has determinant ±r and entries O_m(r). Read their signed binary expansions together, building prefixes

    v₀=0,          v_{l+1}=2v_l+e,        e∈{−1,0,1} e₁ + {−1,0,1} e₂.

Every prefix differs from a dyadic contraction of v by at most 2τ in scaled distance. At a prefix w keep the assertions

    f_i(o+a w+p) = P(a w+p),          0≤a<h,       p∈[0,h−1]²,

where P uses the two basis coordinates. They hold at zero. First enlarge the p grid at each a to [−h,2h]² by consecutive coordinate differences, extending backwards as well as forwards. Next extend a through 2h−2 at these offsets using step w. Total degree <h ensures the same recurrences for P along all these lines. Reindexing at (2a,p+a e) gives the assertions for 2w+e. Each stage uses O_m(1) cubes. Every step has size ≤4δ and every evaluation lies within 1/16 of the center, since the displacement is at most 2τ+(2h−2)(2δ+2τ)+4hτ. The zero step or coincident queries require no extra assumptions. The last prefix proves the specified value with O_m(log r) rows.

## Which points are needed?

Use the small full grid in Γ_all on the first slice from [the evaluation argument](LATTICE.md), together with one central row on every required signed slice. We can choose these rows by rounding the evenly displaced centers to within 2mτ. Their slot distances from the corresponding origins are at most δ+2mτ+(2m−1)2hτ+2τ<2δ. There are O_m(1) such points. For each include the tests above. The resulting row set forces polynomial evaluations on the required grid and rows. The hyperplane interpolation and affine conclusion apply verbatim to any solution of just this restricted system. If an auxiliary interpolation point was never touched, assign it an arbitrary label before applying the forced identities.

The restricted evaluation space thus already has codimension one. A nonzero projected circuit exists on at most O_m(log r) rows. Removing repeated equations within a tag cannot increase this bound. Together with [(1) of the lower proof](LOWER.md), this gives d★=Θ_m(log r) with high probability conditioned on the central target event. The constants and proof do not extend to growing m.

[Checks on finite cubes and propagation](ladder24.py) · [Results](ladder24.txt)
