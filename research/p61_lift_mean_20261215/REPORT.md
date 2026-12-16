# How many lifts do 420 labels have?

On [P-61](../p61_dickson_m7_20261127/REPORT.md), the mean number of points above the coordinates 1 through 420 differs from 420 by less than **0.00000111**. The average covers every nonzero scaling of the curve, with equal weight. The [Lean result](Specialize.lean) assumes two instances of Hasse's bound on point counts. It needs no supplied group order. [pcc:unverified]

The [earlier calculation](../p61_interval_moments_20261215/REPORT.md) treated this first moment on paper. The proof here allows an arbitrary set of distinct nonzero labels. It also gives the weaker uniform guarantee that the [population record](../p61_interval_population_20261215/Population.lean#L222-L236) uses. At width 420 that guarantee is 416.5. [pcc:unverified]

![Two direct counts in the field of seven elements](mean.png)

Each bar sums the root count at one label over six choices of the scaling parameter. For the first model a nonsquare label contributes zero across all six choices. This illustrates why the sign matters and why the large-field hypothesis appears in the bound. Both small cases are [kernel checks](LiftChecks.lean). [pcc:unverified]

The mean measures the size of a set of points. It gives no bound by itself on how their sums are distributed. The residual estimate, the construction of model records, the costs of individual phases and a matched one-target timing remain open here. [pcc:unverified]

## Where the two corrections come from

Let $\chi$ be the quadratic character of a finite field of odd order $q$, with $\chi(0)=0$. Take $B\ne0$ and put
$$ F(x)=x^3+Ax+B,\qquad G(x)=x^3+Ax^2+B^2. $$
Assume the first curve is nonsingular. The [second discriminant](PointTrace.lean) is $B^2$ times the first. Write $a,b$ for the two traces, each defined as $q+1$ minus the point count including infinity. [pcc:unverified]

For nonzero $t,u$, let $N(t,u)$ count roots of
$$y^2=t^3+u^4At+u^6B.$$
A repeated root counts once. The right side equals $u^6 F(t/u^2)$. Each nonzero $x$ has $1+\chi(t)\chi(x)$ preimages under $u\mapsto t/u^2$ by the [square-root formula](https://github.com/leanprover-community/mathlib4/blob/56a005855ea17e0b0958f73ec801ae140b0a1679/Mathlib/NumberTheory/LegendreSymbol/QuadraticChar/Basic.lean). Grouping terms by these [fibers](Pullback.lean) gives [pcc:unverified]
$$\sum_{u\ne0} N(t,u) = q-1-a-\chi(B)-\chi(t)(b+1).$$

In the first character sum we remove the term at zero, $\chi(B)$. In the second, [substitute](Reciprocal.lean) $X=B/x$. Since $G(B/x)=(B/x^2)^2 x F(x)$, its character equals that of $xF(x)$. Here the missing term is $\chi(B^2)=1$. When $B=0$, the substitution leaves the domain, even though a small example still agrees in aggregate. [pcc:unverified]

[Hasse's theorem](https://doi.org/10.1007/978-0-387-09494-6) (Silverman, V.1.1) supplies $a^2,b^2\le4q$. The [integer proof](Mean.lean) shows that for $q\ge32^7$ each correction costs at most $(q-1)/240$. Summing over $h$ labels and averaging over $u$ gives at least $119h/120$ lifts. No balance between squares and nonsquares is needed. [pcc:unverified]

For [the public field](Fixture.lean), $q=2^{61}-1$ and $420^7\le q<421^7$. Each trace has absolute value at most 3,037,000,499. The [sharper calculation](Sharp.lean) bounds the absolute error in the mean by $420\cdot6074001000/(q-1)$. Lean checks the decimal comparison after clearing denominators. [pcc:unverified]

## Checks and remaining assumptions

**Connection to the model.** The [list theorem](MeanPopulation.lean) uses one record for each nonzero scaling, retaining repeats. Each record's lift count must equal the actual count over the chosen set. Under that identification, the rational inequality supplies the mean field of the existing population record. Its weight corollary additionally requires the earlier fit conditions, $h\ge32$ and $0\le z\le1$ for the zero-label parameter. [pcc:unverified]

**Independent check.** The [Rust control](lift_totals.rs) counts roots by trying every field element. It computes both traces directly from point counts and checks both Hasse inequalities. It then compares each predicted label total with direct enumeration over all nonzero scalings. The [table](lift_totals.csv) includes every nonsingular model with $B\ne0$ for the nine primes from 5 through 31. [pcc:unverified]

| Quantity | Count |
|:---|---:|
| Models | 3,044 |
| Square labels across models | 36,268 |
| Nonsquare labels across models | 36,268 |
| Models with unequal totals by sign | 2,864 |
| Labels with no roots across all scalings | 117 |
| Disagreements with the identity | 0 |

**Reproduction.** Keep the sibling directories together and use Git, Lean 4.35.0, Rust (tested with 1.100.1), Bash and GNU coreutils. In this directory run the following commands. The first prepares the pinned public dependencies and Mathlib cache. No S3 is needed. [pcc:unverified]

~~~sh
lake exe cache get
./replay.sh
~~~

The [script](replay.sh) checks the input hashes, rebuilds the independent control, compares every row, builds the Lean modules and compares their [axiom audit](audit.log). It finishes with [kernel replay](kernel.log). The optional flag `--build` stops after compilation. Hasse's inequalities are explicit hypotheses. The [proof map](PROOF_MAP.md) lists the inputs. [pcc:unverified]
