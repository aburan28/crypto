# Joint searches from validation tuples of prescribed sum

## Claim and change of law

Use an ordinary supplied prime-field family as in [the cost comparison](COSTS.md), of prime full order r comparable to p. Set b=ceil(log₂ r), m≥3, k=m−2 and A=r^(1/(m−1)). Choose h=1 or 2, and put ℓ=h(m−1)≤b/(40 log₂ b). Use q=2 distinct nonzero targets with both signs or q=3 distinct nonzero targets with positive signs. Write s=(i,σ), T_s=σT_i and z_s=σz_i for putative evaluations, and let a be the number of signed choices, four or three. The base choice is (1,+). All targets may be fixed before the random sampling.

**Theorem.** For the law below the number of cold residual decisions, explicit point and list operations, and emitted rows is at most A^(1/h) poly(b) in expectation per verified projection. The number of stored point occurrences is of this same order or smaller. Allowing the [sparse solver](SOLVE.md) costs A^(2/h) poly(b) for all work outside the decisions, including its vector probes. The h=2 version thus brings even the external linear algebra down to A poly(b). Each decision verifies ℓ unknown points. Its internal work, probes and space must be charged separately. The actual certified equations have exactly m physically distinct point entries with coefficient one. With high probability the selected system has one useful tag direction after arbitrary deletion of a constant fraction of its validation blocks. No full point rank is required.

**The validation endpoints are correlated.** The shared lists use independent affine pools on the original compressed point code. Each validation block uses a new tuple of points conditioned on its signed group sum. It is sampled directly. All but its final endpoint are independent uniform points. This is a deliberate change from [G31's independent endpoint arrays](../g31/DESIGN.md). The solver knows the block membership. No such membership is assumed for a supplied independent array. [The distribution comparison](ARRAYS.md) quantifies how close the arrays can look when the membership record is withheld.

## Point and filter generation

The code of a finite point is 2x plus the low ordinate bit, with 2p for infinity. Take prime P>max(2p,r) comparable to r. Each of the ℓ shared pools selects an independent uniform affine permutation on F_P and accepts images below w, with

    N*=(r b⁶)^(1/ℓ),     w=ceil(P N*/r),     N=rw/P,     μ=N^ℓ/r.

The ordered addresses are the ℓ affine images. Fix their lexicographic order. A joint decision searches all positions together using the ℓ seeds and a residual group element. The last position can be viewed as the partner interval. One whole interval is inside the search. There is no separate indexed query per partner.

An independent uniform point is obtained by drawing independent width-one affine pools until occupied. The inverse of image zero is uniform on F_P, so the acceptance probability is r/P. For any **derived** point one may record its canonical code, or a uniformly chosen nonzero slope and the unique offset mapping that code to zero. This latter representation has the conditional filter law given that point. It is not a fresh independent pool. Count every auxiliary point, every failed draw and every stored map. There is no recoding of the original curve or assignment of logarithms.

For h=2 choose m−3 distinct common padding occurrences in advance by independent uniform draws with rejection of duplicates. Put C equal to their sum and c equal to the sum of their proposed labels. The sums are zero for m=3. No padding is used at h=1.

## One validation block

Choose s uniformly. Draw x₁,…,x_{m−1} independently as above. Form x_m=T_s−Σ_{j<m}x_j by public point addition. Record the validation equation Σ x_j=T_s. The tuple is uniform on this slice since projection to any m−1 positions is a bijection. Any m−1 of the occupied singleton seed pairs also have their original product law, using fresh slopes when encoding the last point. All m jointly satisfy the prescribed sum. Discard the block on any physical repetition in the validation row.

For each endpoint x use one residual search as follows. Let F(u) denote the sum of labels of the first raw tuple of shared points with sum u. It is defined by the shared pools and a proposed labeling. This mathematical function can be assigned zero on missing arguments. The algorithm computes no ambient table.

### One group, h=1

Search m−1 shared points with sum T₁−x. With U their point sum, emit the base row

    x + U = T₁.

This forces f(x)=z₁−F(T₁−x) as the endpoint label.

### Two groups, h=2

Search 2(m−1) shared points with sum T₁+x+C. Let U,V be the two consecutive sums of m−1 points. Compute two new private join occurrences y=T₁−U and z=T₁−V. The search guarantees three actual base equations

    y + U = T₁,       z + V = T₁,       x + y + z + C = T₁.

The third identity uses U+V=T₁+x+C. Each occurrence y or z has the same identity in its leaf and central row. A new endpoint uses new private occurrences even at a repeated physical value. Eliminating y,z forces the endpoint label

    f(x)=F(T₁+x+C)−z₁−c.

Thus h=2 uses a wider verifier in exchange for a smaller number of shared columns. It would be misleading to price it as the h=1 decision. Computation of the joins uses only the recovered points and the public base target.

## Selection and caps

Use the same first raw tuple at a given residual every time, independently of the labeling and the block's other endpoints. Require each actual equation to have distinct physical points. Discard a block if any needed first tuple is missing or violates this rule. Cross-row coincidences require no rejection. Keep the validation row and all its base rows for every surviving block. The optional [bounded extension](LIFT.md) keeps additional tuples.

Abort if a shared pool exceeds twice N in size. The dimension of the common label and tag vector is bounded by D₀=ceil(2ℓN)+m+q. Put

    γ=1/128,     L=ceil(32(D₀+b)/γ),      d=floor(γ² L/128).

Use L independent attempted validation blocks. Each contributes at most 1+(2h−1)m rows. The number of retained occurrences including shared points, padding, all endpoints and even all potential joins is bounded by 2ℓN+m+(2h−1)mL after size checks. In particular there is no per-block replica of any shared pool. The [rigidity and rank proof](PROOF.md) gives success simultaneously for deletion of any d blocks. Since deleting one indexed row can be charged to its block, this gives at least an inverse-polynomial deletion fraction for the original equations. The [lift](LIFT.md) explicitly restores the unit rows.
