# The missing cost of rank three

Use #8247 notation and whiten the three logarithms F(X). Write
u(r)=F(X)−F(Y). Relative to μ the conditional density of X given
r has even and odd parts E and O under label inversion.
The orthogonal projection of O onto F is L(x,r)=F(x)·u(r)/2.
The centered XR cost is exactly

    (3−τ)/2 + ‖O−L‖² + ‖E−1‖²

in product measure μ × α. Positivity forces E ≥ |O|. Therefore
the last two terms together are at least

    E_product[(|L|−1)_+²]/2

by distance to the cone. Also for each r the L²(μ) norm squared
of E−1 is at least μ(A_r)/(1−μ(A_r)) where A_r contains points
with neither outgoing nor incoming edge labelled r (take exactly
that set). This follows from vanishing there and mean one.
Use the maximum of the two lower bounds, not their sum.
Rank three needs the residual below (√3−1)/2. Investigate
whether translation along finite chains forces more cost.
