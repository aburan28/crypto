# Opposite completions after #8227

At budget R write q≈1/√(Rb) and M≈Rq for the mass in the R
extracted point groups. Aim to use divisor d≈√R instead of
R^(3/4). The crude per-point-fiber cost is then q√R. A
contribution z in P_i with the query cutting P_i in a line
forces A to meet P_i. When A is heaviest this costs ≤a≤q.
For fixed A,z with opposite y completion ≤Cq, summing over
the groups therefore costs O(a M q)=O(q/b) at nominal scales.
Handle random products by Hölder on square roots and (1).
This bypasses the maximum ρ from #8227. It leaves the case
of large fibers on both sides. For fixed A the graph of hits
outside pair defects splits into projected classes indexed by
D=A+y=A+z. A dense surviving core in such a class requires
many participating line sections on both sides. Investigate
how many A can support these two families of sections.

For heaviest y, try transferring multiple completing A to
(A,B,y) after fixing the extracted group of z. Separate
meetings force both y,z into A+B. A large z fiber within
A+B on many pencils is the difficult case. Preserve the
equal-point and endpoint-defect checks from #8227.
