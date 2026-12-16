# Counting collisions through the last coordinate

The [previous model](../p61_word_energy_20261215/REPORT.md) requires a bound of 114,688 residual events per ordered tuple of fourteen labels. The [written proof](DERIVATION.md) obtains that bound by forming the abscissa polynomial for the first thirteen points and testing the last coordinate separately. It gives a deduction of two events for each persistent sign class. [pcc:unverified]

The proof concerns actual signed sums on $y^2=x^3+Ax+B$ over a prime field with $p>14$, $AB\ne0$, nonsingularity and no rational root of the cubic. All labels are nonzero. Signs at repeated labels may differ. The [Lean theorem](PopulationLink.lean) checks the count under explicit hypotheses on the prefix form, group interpretation and local factors. The general geometric construction of those factors remains a written argument. [pcc:unverified]

![Degree of the shifted coefficient and its event bound](shift.png)

**Counting convention.** Negate the right list except for the last point. The seven left and six negated right points must sum to the remaining right point. Record the parameter $s=u^{-2}$ and both ordered signed lists. Remove the cases in which all fourteen positions pair by opposites after negating the entire right side. Distinct choices of $u$ can project to the same event. The [two-preimage bound](../p61_word_energy_20261215/Projection.lean) applies separately. [pcc:unverified]

This is a bound on the number of events. It supplies no running time for the exact seven-sum problem or a cold P-61 comparison. [pcc:unverified]

## Which repeated roots count?

Let $F(s;Y,Z)$ encode the abscissae of the prefix sums, including infinity, with one factor per class of signs modulo simultaneous reversal. The [homogeneous quadratic](../p61_projective_degree_20261215/REPORT.md) doubles the output degree at each step. After thirteen inputs the degrees are at most 4,096 in $(Y,Z)$ and 53,248 in $s$. For the final label $t$, write [pcc:unverified]
$$P(s,T)=F(s;ts+T,1),\qquad H(s)=[T^k]P(s,T),$$
where $k$ is the least index with $H\ne0$. The [shift proof](Width.lean) gives $\deg H\le57344-k$. Using only $P(s,0)$ would lose the information in a tuple with a persistent sign class. [pcc:unverified]

At an occupied parameter $a$ take a local factorization into linear polynomials in $T$ modulo $(s-a)^{4096}$. Suppose $m$ constant terms vanish at $a$. The $k$ persistent classes are included in $m$. The [local proof](Local.lean) shows that $H$ vanishes to order at least $m-k$. Each product contributing to the coefficient of $T^k$ can avoid at most $k$ of the vanishing terms. [pcc:unverified]

[Signed comparisons](Signs.lean) with one event in that fiber give twelve relative signs and one orientation. Under the group hypotheses, [cancellation](Prefix.lean) recovers the last point. Every residual event must occupy a vanishing class outside the persistent set. Therefore there are at most $2(m-k)$ events. The [global proof](Bound.lean) sums multiplicities of a single nonzero polynomial. [pcc:unverified]

**The geometric step.** A persistent equality implies a vanishing linear combination of invariant differentials. Clearing denominators and specializing at a root belonging to just one label forces its signed multiplicity to be zero. The [separation proof](Separation.lean) checks this implication given the identity and the specialization maps. The [derivation](DERIVATION.md) constructs them on paper and explains the local factorization. Lean also [lifts the individual ordinates](Jets.lean) to any finite precision. [pcc:unverified]

## Tests that distinguish the assumptions

The [kernel controls](Controls.lean) compare $T(T-s)^2$ with $T^2-s$. The first has $k=1$ and $H=s^2$. For the second, both roots at $s=0$ coincide, but $H=-s$ has order one. Lean rules out the required lift of both factors modulo $s^2$. A split at a single parameter would be insufficient. [pcc:unverified]

**Four-label checks.** For $A=B=1$ the [first calculation](controls.rs) shifts before taking a quadratic resultant. The [second](verify_prefix.rs) computes the prefix form by a determinant and shifts afterward. Every coefficient of $H$ agrees. In the table, eligible parameters are nonzero and give two nonzero rational ordinates at each label. A hit is an unpaired signed equality. [pcc:unverified]

| $p$ | Labels | $k$ | Degree | Eligible | Hits | Hits at squares |
|---:|:---|---:|---:|---:|---:|---:|
| 7 | 1 2 1 2 | 2 | 10 | 0 | 0 | 0 |
| 101 | 1 4 2 3 | 0 | 12 | 1 | 0 | 0 |
| 101 | 1 2 1 2 | 2 | 10 | 25 | 0 | 0 |
| 19 | 1 2 3 5 | 0 | 12 | 1 | 2 | 2 |
| 59 | 1 4 2 3 | 0 | 12 | 6 | 4 | 2 |
| 101 | 1 1 2 3 | 0 | 12 | 8 | 2 | 2 |

The [controls](controls.csv) cover 656 sign tuples. The three positive panels were selected by a small exploratory scan. They give eight unpaired events at four simple roots. Six occur at squares, as required for the scaling family. These checks test the local inequality on small examples, including fields outside the full theorem's assumptions. [pcc:unverified]

**Replay.** Keep the sibling directories together. Use Git, Bash, GNU tools, Lean 4.35.0 and Rust (tested with 1.100.1). No S3 is required. [pcc:unverified]

~~~sh
lake exe cache get
./replay.sh
~~~

The [script](replay.sh) checks hashes, both polynomial calculations, the [axiom audit](audit.log) and [kernel replay](kernel.log). The [proof map](PROOF_MAP.md) distinguishes the formal results and the geometric inputs. [pcc:unverified]
