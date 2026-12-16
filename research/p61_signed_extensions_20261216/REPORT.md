# The residual collision bound on P-61

**Lean now proves the interval count directly on the public test curve.** For each ordered pair of seven-label lists there are at most 114,688 distinct projected residual events. Restoring the scale gives at most 229,376 occurrences across all nonzero scales. The [P-61 theorem](P61Bound.lean) has no outstanding factorization or curve-order assumption. [pcc:unverified]

**What is counted?** Use the [restricted words](../p61_word_energy_20261215/Rule.lean) in the [interval tables](../p61_interval_targets_20261215/TargetFamily.lean). A collision is an ordered pair of words giving the same point. Negate the second word. A collision is [residual](../p61_word_energy_20261215/Words.lean) if the fourteen signed letters cannot all be paired with their opposites. Projection keeps the signed words in normalized coordinates and sends the scale $u$ to $u^{-2}$. [pcc:unverified]

**The missing step in the earlier proof** was to identify the roots of one fixed polynomial with the signed sums, including multiplicities. The [identity](RootIdentity.lean) now holds for every field map, choice of affine lifts and reference orientation required by the previous proof. [pcc:unverified]

![Testing the two signed factors on 334 small nonsingular models.](signs.png)

The [negative control](controls.rs) can miss a wrong sign when the two outputs have the same projective abscissa. The formal argument keeps both indices even in that case. [pcc:unverified]

## Why the product counts signs

**One extra position.** Write $\ell_Q(Y)=Y-x(Q)$ for finite $Q$, and $\ell_O(Y)=1$. Suppose the prefix sums to $P$, and the next position can contribute $Q$ or $-Q$. The [geometric step](PairGeometry.lean) gives the two factors $\ell_{P+Q}\ell_{P-Q}$ up to scalar. [pcc:unverified]

For finite inputs $(x,y),(z,w)$ with $x\ne z$, the roots are [pcc:unverified]

$$\left(\frac{y-w}{x-z}\right)^2-x-z\quad\text{and}\quad
\left(\frac{y+w}{x-z}\right)^2-x-z.$$

Their [sum and product](PairAlgebra.lean) recover the quadratic after multiplication by $(x-z)^2$. When the abscissae agree, one sign cancels the points and the other gives doubling. If the ordinate is zero, both results are infinity. If $P=O$, the two roots coincide at $x(Q)$. The [fixed-degree product](../p61_fixed_resultant_20261216/ProductStep.lean) carries these cases through every step. [pcc:unverified]

**Thirteen positions.** Fix one sign and [enumerate](SignedChain.lean) both choices at each of the other twelve positions. Positions remain distinct even with repeated labels. Every pattern is represented and there are $2^{12}=4,096$ indices. Reversing all signs negates the group sum and leaves its abscissa unchanged. [Reindexing](SignOrbits.lean) therefore preserves the product for any reference signs. [pcc:unverified]

**The final position.** Translate the output by the last abscissa. At an occupied parameter, an increase in the least exponent from $k$ to $m$ admits at most $2(m-k)$ residual events. The [series argument](../p61_split_order_20261216/ResidueOrder.lean) bounds $m-k$ by a root multiplicity of the first nonzero coefficient. Its degree is at most $57{,}344-k$. Summing multiplicities gives at most $2(57{,}344-k)\le114{,}688$ projected events. [pcc:unverified]

Each projection has [at most two scales](../p61_word_energy_20261215/Projection.lean). For the interval family of width $h$, write $R_u$ for the residual count at scale $u$. Summing over all $h^{14}$ ordered label tuples gives the [family bound](ProjectedCount.lean) [pcc:unverified]

$$\sum_{u\ne0} R_u \le 229{,}376\,h^{14} \le 229{,}376\, h^7(p-1).$$

## The public instance and the checks

**Public P-61.** The [testbed entry](https://github.com/isogeny-labs/crypto/blob/9d0a20851c505a849f9aa4d7b7fb0bd2ce7782d6/docs/curves/testbed/testbed.json) has $p=2^{61}-1$, $A=-3$ and $B=381300098124707820$. [Lean verifies](P61Field.lean) primality by Lucas–Lehmer and nonsingularity by the discriminant. The point $(0,1304386117764703670)$ provides an affine seed. Here $420^7\le p-1$ and $p<421^7$. [pcc:unverified]

**No rational cubic root.** Modulo $X^3-3X+B$, start at one and replace $q$ by $Xq^2$ exactly 61 times. This computes a quadratic representative of $X^p$. At any field root of the cubic it would equal $X$. [Eliminating that hypothetical root](P61Cubic.lean) forces a constant equal to zero. Its residue is 1234112396701358615. [pcc:unverified]

With these checks the [mean over nonzero scales](P61Bound.lean) satisfies [pcc:unverified]

$$\frac{1}{p-1}\sum_{u\ne0}R_u < 229{,}332\cdot420^7.$$

This proves the uniform counting argument. The [earlier, sharper estimate](../p61_projective_degree_20261215/REPORT.md) of $197{,}071\cdot420^7$ used additional combinatorial totals. Those refinements are outside this proof. [pcc:unverified]

**Independent controls.** The [finite checks](controls.csv) cover every nonsingular short model over each listed field, all first points including infinity and all affine second points. They compare every polynomial coefficient up to a nonzero scalar. [pcc:unverified]

| Field size | Models | Ordered pairs | Correct products | Wrong sign detected |
|---:|---:|---:|---:|---:|
| 3 | 6 | 90 | 90 | 48 |
| 5 | 20 | 696 | 696 | 464 |
| 7 | 42 | 2,640 | 2,640 | 1,908 |
| 11 | 110 | 15,720 | 15,720 | 12,500 |
| 13 | 156 | 30,408 | 30,408 | 24,912 |
| Total | 334 | 49,554 | 49,554 | 39,832 |

The exact seven-sum query and the cold P-61 timing remain open. For [replay](PROOF_MAP.md), use Lean 4.35.0, Git, Rust and GNU/Linux. Keep sibling directories together. Public packages suffice without S3. [pcc:unverified]

~~~sh
lake exe cache get
./replay.sh
~~~
