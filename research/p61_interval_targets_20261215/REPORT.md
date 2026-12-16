# Which targets does the interval count accept?

The [earlier table](../p61_word_energy_20261215/Model.lean) allows any target set that contains the outputs of the restricted words. The [new family](TargetFamily.lean) selects a specific set. **At every nonzero scale, its target count equals the number of affine targets with a positive published count at the empty prefix.** The coverage proof uses fewer words than the full query can accept. Equating those two images would change the cost model. [pcc:unverified]

**The query.** Let $p$ be prime and take $h^7\le p-1$ and $p<(h+1)^7$. Let $E$ have equation $y^2=x^3+Ax+B$. For a nonzero scale $u$, replace the coefficients by $u^4A,u^6B$. Map the original target $t=(x,y)$ to $(u^2x,u^3y)$. The [bijection](TargetScale.lean) has an explicit inverse on affine points, and the discriminant is multiplied by $u^{12}$. [pcc:unverified]

Let $Q(u,t)$ denote the input with those scaled coefficients, the scaled target and an empty prefix. All four field entries use canonical representatives. With $C_7$ denoting the [published count](https://github.com/kaarelkaarelson/fast-ecdlp/blob/d1deb5abe008e981206ed58cbd83012b6afc3740/v2/lean/ECDLPv2/L109_CountChallenge.lean), the exact set and count are [pcc:unverified]

$$
T_u=\{t\in E_{\rm aff} : C_7(Q(u,t))>0\},\qquad S_u=|T_u|.
$$

The [root proof](RootPredicate.lean) identifies the least cutoff with $h+1$. A positive answer is equivalent to seven nonzero curve points with abscissae in $0,\ldots,h$, satisfying the chord conditions and summing to the scaled target. Before each addition the partial sum must be affine and have a different abscissa from the next point. The final sum must be affine as well. [pcc:unverified]

The count is defined on bit strings. For this equivalence only existence matters. The kernel proof uses the published zero-count criterion and needs no injectivity claim about the encoding. [pcc:unverified]

## Why restricted words give coverage

The proof alphabet uses labels $1,\ldots,h$ with each available sign. This excludes the zero label even when that label has lifts. The full query still allows it. Scaling by $u^6$ preserves whether $B$ has a square root. [pcc:unverified]

The [word induction](ChordWords.lean) excludes the opposites of letters already in the prefix. It excludes the first letter itself at the second position. Together these rules force different initial abscissae. For later letters it blocks the abscissa of the accumulated sum. At most two signed letters lie above any abscissa. A zero sum after appending would force the appended point to be the negative of the preceding sum, contradicting this exclusion. [pcc:unverified]

The [constructed table](TargetTable.lean) sends a restricted word to the inverse scaling of its affine sum. That output passes the full count test. An arbitrary affine seed fills in the value on zero sums outside the restricted language. A separate dummy table fills the zero scale, which the sampled population omits. The [collision proof](TrueCollisions.lean) also shows that two restricted words have equal outputs exactly when their scaled group sums agree. Thus the collision pairs, including the residual pairs, have their intended meaning on each scaled curve. For coverage the conclusion is [pcc:unverified]

$$
\{\text{outputs of restricted words at }u\}\subseteq T_u.
$$

**What this changes for cost.** For a uniform draw from a group of order $r$ including infinity, the assigned hit probability $S_u/r$ now has an exact root predicate. Infinity remains a miss. The [joint theorem](ExactClock.lean) uses the same abstract machine for the queries and the conditional family cost. Each reduced P-61 empty-prefix frame has at most 310 symbols, so its clock gives at most $128C$ transitions. The [previous ceiling](../p61_interval_rate_20261215/REPORT.md) of $512C$ also covers longer prefixes. The constant is unknown. The two bounds imply no measured speed ratio. [pcc:unverified]

**Remaining assumptions.** The family requires $h\ge32$, nonsingularity, $B\ne0$, no rational cubic root and an affine seed. The expected-work bound additionally requires both Hasse estimates, local splitting, success rates and price assumptions. The affine bijection alone does not prove the group identities in local splitting. The proof supplies no executable counter, witness retrieval costs or cold P-61 comparison. [pcc:unverified]

## How large can the difference be?

The [archived controls](../p61_interval_m7_20261215/interval.csv) use $y^2=x^3+x+B$ over the field of 503 elements. Here $h=2$. Both examples have two nonzero labels with two signs each. The groups have composite orders 495 and 513. These controls test the language distinction outside the large-family hypotheses. [pcc:unverified]

![Each orange bar is an upper bound on a restricted image.](targets.png)

Both labels occur because the first two must differ. Opposite signs of the same label cannot both occur in a restricted word. There are four choices of signs and six ways to split seven positions into two positive multiplicities. In a commutative group each signed multiplicity vector determines at most one sum. This gives **at most 24** targets before imposing the later chord tests. [pcc:unverified]

The [Rust check](controls.rs) enumerates all 16,384 abstract words. The two restrictions leave 256 words and exactly 24 vectors. The [output](controls.csv) combines this cap with archived target totals. The minimum gaps are 254 and two, respectively. The earlier group computations are inputs to this check. For $B=1$, 218 targets require zero, while 262 have a least string using zero. The difference of 44 counts targets with an alternative avoiding zero. [pcc:unverified]

**Replay.** Keep the sibling directories together. With Lean 4.35.0, Git, Rust and GNU/Linux, run these commands here. The [proof map](PROOF_MAP.md) explains the upstream challenge warning and the local checks. Public dependencies suffice without S3. [pcc:unverified]

~~~sh
lake exe cache get
./replay.sh
~~~
