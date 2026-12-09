# A rank constraint for harvesting many witnesses of a few residuals

Work in a prime-order group of order n. Let the distinct base points be
`P_i = [x_i]G`, target `Q=[d]G`, and suppose every witness from batch j obeys

    sum_i c_i P_i = [alpha_j]G + [beta_j]Q,
    sum_i c_i = h (mod n).

All arithmetic below is modulo n. Fixed m-term all-positive witnesses have
`h=m`; other fixed-sign-count families have their own constant h. Each row of
the linear system has coefficients `[c_1,...,c_B,-beta_j]` and right-hand
side `alpha_j`.

There is a simpler obstruction for **one nonzero residual**, even if the
coefficient sums vary arbitrarily. Let `r=alpha+beta*d` be its discrete log.
Every witness has `c·x=r`, so `[beta*x_1,...,beta*x_B,r]` is a null vector
of the relation matrix. Its d-coordinate is nonzero because the residual is
nonzero. Consequently a single residual's witnesses cannot identify d from
these equations alone, even with mixed signs. A zero residual with nonzero
beta directly reveals d from `alpha+beta*d=0`.

For any `(lambda,t,u)` satisfying

    lambda*alpha_j + h*t - beta_j*u = 0    for every batch j,

the vector `[lambda*x_1+t,...,lambda*x_B+t,lambda*d+u]` is in the nullspace
of every row. If the base logs are not all equal, this map from triples to
null vectors is injective. Let r be the rank of the batch descriptor rows
`[alpha_j,h,-beta_j]`. The full relation matrix therefore has
nullity at least `3-r`, and rank **at most B-2+r**. In particular, one batch
has rank at most B-1, and two have rank at most B, no matter how many
witnesses are returned.

Full rank is sufficient but not necessary to identify d: a nonzero null
vector may have zero d-coordinate. For a single batch with nonzero h and beta,
choosing `(lambda,t,u)=(0,1,h/beta)` gives a null vector that changes d, so
that batch alone cannot identify d through these linear equations.

For **two distinct residual points**, assume h is nonzero and choose

    lambda = beta_2-beta_1,
    u = alpha_2-alpha_1,
    t = (beta_1*alpha_2-beta_2*alpha_1)/h.

These satisfy both equations. The resulting change in d is
`lambda*d+u = (alpha_2+beta_2*d)-(alpha_1+beta_1*d)`, which is nonzero
because the residual points are distinct. Thus those two batches alone cannot
identify d through the displayed linear equations, regardless of how many
same-h witnesses they return. With the same residual and different beta,
however, subtracting its two known representations immediately determines d;
full rank is unnecessary. Finding such a collision is not assumed free.

Three non-collinear descriptor rows remove this particular obstruction, but do
not guarantee useful rank. Allowing witness
families with different coefficient sums also changes the analysis. Other
information or equations can break the ambiguity.

`check_affine_rank.py` independently enumerates all 3-subsets of 35 known-log
points on the public toy curve over F_101 of order 109, then checks each
witness using affine elliptic-curve arithmetic. Three selected residual
batches contain 63, 57 and 64 witnesses; incremental matrix ranks are 34,
35 and 36 of 36 unknowns. For the first two batches the checker explicitly
constructs an alternative linear-system solution with a different d; the third
identifies d=17. The known logs are used to create and enumerate this toy
fixture, not claimed as a DLP algorithm. The example illustrates the lemma,
not a coverage, complexity or practical security result. A separate two-batch
control with the same residual point and different beta has rank 35 but still
uniquely determines d; the known-log fixture constructs this special
collision, which is not free in an actual DLP. It prevents interpreting the
full-rank limit as a universal three-batch requirement for the target scalar.

The mixed-sign control independently checks 476 witnesses from a single
nonzero residual. Their coefficient sums vary, but rank is 35 and the target
remains ambiguous as predicted. Adding a second mixed-sign batch reaches rank
36 in this toy. This is a rank demonstration only; exhaustive enumeration
using known logs does not supply an efficient locator.
