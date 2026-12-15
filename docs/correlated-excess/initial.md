# Correlated comparison after #8295

This records the initial approach. The proof in README.md instead
keeps each displacement common through preconditioning of the
three differentiated blocks of the bordered matrix.

The inverse argument used independent intervals on every entry of
two averaged matrices. Try a direct quadratic identity in the
primitive mass and label variables instead. For a retained cost
z=N q²/(m_i m_j D), let n,x,u,v,w be relative increments of the
five factors from the candidate. Put l=n+2x−u−v−w and
d=(1+u)(1+v)(1+w). Then exactly

    (Δz/z − l)d
      = x² + 2nx + nx² − (uv+uw+vw+uvw)
        − l (u+v+w+uv+uw+vw+uvw).

This turns the nonlinear part into a sum of quadratic forms with
scalar interval weights. Project each linear factor into the base
tangent and residual coordinates before enclosing those weights.
For an active row the sum of l terms weighted by base costs is
its base gradient. Bound the residual correction by the same
quadratic forms. For the circle use the supporting plane of
z_loop/b as a quadratic-over-linear expression in the loop entry
at fixed N and masses, retaining the positive row-energy remainder.

First experiment: compute componentwise half widths from the
fixed-point comparison matrix of #8295. Keep the scale derivative
enclosure independent of the entry tube. Separate the branch tube
from the coarse competitor box so only the latter requires this
new comparison, and use a sharper local inverse for entry cubic
and leakage continuation.
