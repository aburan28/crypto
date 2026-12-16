# Vary the dual potentials after #8278

Write d_i=1+x_i with the two normalized weighted sums of x zero.
Keep the same positive reference cells. Replace each perspective
tangent by k_e (2 U_e q_e − U_e² L_e), where
k_e=B'_e/(m'_i m'_j). Use b_i=t'_i/m'_i for the loop tangent.
For fixed U these coefficients depend linearly on k,b. The
requirement that the induced coefficients equal the marginal
potentials on the support is therefore affine in k,b,π.
Any null vector can be transported with the five mass changes
without losing equality, provided the remaining inequalities
continue to hold.

A useful extension lets H=kU and J=kU² vary independently
under H²≤kJ. The induced form 2H q−J L stays affine and one
can set k=H²/J where J>0. This captures the curvature cost
of moving U exactly. The scalar penalty of #8278 becomes
(B'−P')²/(4C') with B'=k m'_i m'_j and C' proportional to
the incident sum of (b_i m'_i)². Use the positive part if
the required B' is below P'. Expand at the balanced reference,
retain the signed quadratic forms including π·m', and optimize
the tangent response by eliminating nuisance variables in the
quadratic. Check null modes and inactive inequalities separately
before bounding higher-order errors over a region.
