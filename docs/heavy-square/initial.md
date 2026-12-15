# A common boundary problem

Use the five low boxes of #8259 with parameters s,r,w and weights
1,r,s,s r w² assigned as in that table. At s=0 retain the equations
after cancelling the factors of s. The resulting necessary system
describes limits of passing tables by compactness of the cost array.
It is not the test obtained by deleting the three light vertices.

For fixed r,w the corrected rows are affine in s. If common row
multipliers have verified positive margins at s=0 and a second
endpoint, no mesh in between is needed. Try adapting the second
endpoint to the margin at zero. For exact fiber weights the row
factor on the left can be one instead of .999.

Write D for the matrix of stay products. It is positive semidefinite.
Given a proposed optimizer, use a negative direction v of the
relaxed D to add the linear inequality vᵀDv≥0. Only the validity of
the inequality matters. One need not certify the sign of a numerical
eigenvalue. Similarly generate circle cuts with b_i near
sqrt(D_ii)/(1−E_i/8) and tangents near the proposed costs.
Keep a small subset of active rows to accelerate repeated solves.
