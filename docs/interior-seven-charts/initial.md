# Price comparison before local containment

The seven nonoptimal charts cannot use the local containment test.
Apply the finite-scale penalty from #8459 on their entire domains.
For a multiplier vector λ it is enough to maximize over the box
corners and over the four sites at which the total face loss could
be placed. This gives an independent rational audit by allocating
all the admissible loss to one site at a time.

The last chart is different. The complementary outputs G from
the light horizontal label sums and the upper cross contributions
satisfy (1−U)F+UG=r, with r the vector of layer masses. Setting
a=U/(1−U) and scaling costs by c gives the exact identity

    r−cF = a(cG−r) − (1+a)(c−1)r.

This suggests retaining G as a linear expression in cost slots
at both scale endpoints instead of replacing the weighted loss
by a single worst-case number near the local chart.
