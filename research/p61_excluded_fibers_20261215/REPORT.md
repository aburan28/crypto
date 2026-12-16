# Which collisions can a sampled P-61 model see?

15 December 2026 · [PR #8402](https://github.com/isogeny-labs/crypto/pull/8402) · [Plan](PLAN.md) · [Proof map](PROOF_MAP.md) · [Counts](fibers.csv) · [Prices](prices.csv) · [pcc:unverified]

**Proposed bound.** For the same weighted interval rule as [#8400](../p61_interval_moments_20261215/REPORT.md), the expected counting-call ceiling falls from **76,695,600 to 65,988,417**, a 13.96% reduction. The dilation parameter excludes zero and infinity. Some of the degree used to bound collisions is spent at precisely those parameters. The proof also accounts for repeated labels within a word. [pcc:unverified]

![Each bar shows the difference between successive integer upper bounds on expected counting calls. The first step includes the distinct first two labels.](degree.png)

| P-61 quantity including retries | Lower | Upper |
|---|---:|---:|
| Whole-group draws | 955,958 | 65,973,392 |
| Misses | 955,742 | 65,973,177 |
| Prefix counts | 971,057 | 65,988,417 |

All entries are outward bounds on expectations. The lower estimates are inherited. The setup bound stays at 561 lift tests and the retained row mean stays between 212 and 216. Matrix attempts, verification, the counting machine and its unknown usable cost are unchanged. This is a change in the estimates alone. [pcc:unverified]

**Evidence.** Lean checks a conditional degree identity and its aggregation. Two independent counts and small polynomial examples test the formulas. The geometric identification still needs review. No elapsed time for a full P-61 run or matched baseline follows. [pcc:unverified]

## Which words enter the collision argument?

Use the assumptions of [#8357](../p61_interval_m7_20261215/REPORT.md). Work over a prime field of characteristic $p>3$, on a nonsingular curve $\mathcal E:y^2=L(x)=x^3+Ax+B$ with $AB\ne0$ and known odd prime order $r$. The labels are $1,\ldots,h$, with $h=\lfloor p^{1/7}\rfloor$. A uniform $u\ne0$ gives the dilation $s=u^{-2}$. After pullback a label $t$ has $x=st$. The zero label remains available to the actual rule. As in the earlier coverage proof, it is omitted only from this lower estimate on successful words. [pcc:unverified]

For a model with $f$ signed lifts over these positive labels, use the seven-letter words with legal successive chords and no opposite pair. For $f>8$ there are at least
$$J(f)=f(f-2)(f-4)(f-5)(f-6)(f-7)(f-8)$$
such words. After the first two distinct abscissae, each step excludes at most both signs at the partial sum and the opposites of the letters already chosen. If $S$ is the number of successful targets and $D$ counts ordered equal-sum pairs of these words, Cauchy gives $J(f)^2\le S D$. Set $J=0$ through eight. [pcc:unverified]

To **upper-bound** $D$, retain just two restrictions on each half of a pair. Its first two labels differ, and every occurrence of one label uses the same sign. A label cannot lift to just one point in the sampled group, since such a point would have order two. Dropping later chord tests can only add pairs. This distinction is essential to the counts below. [pcc:unverified]

For the degree argument allow a length $m\ge2$. Fix an ordered pair of unsigned label lists meeting the first restriction. Within each half combine equal labels into a weighted leaf of multiplicity $a_i$. Keep two leaves if the same label occurs in both halves. Let $k$ be the number of leaves and $U=2^k$. Negate the right word so that an equality is a zero of the sum. [pcc:unverified]

## The degree on the normalized cover

Work over the algebraic closure. For each of the $k$ leaves impose $y_i^2=L(st_i)$ and take the disjoint union of smooth projective normalizations of the components. The generic algebra is separable of rank $U$, even for repeated radicands. The affine algebra is free over the parameter line on squarefree monomials, so no isolated vertical component is lost. Every affine solution has a preimage under normalization. At a singular fiber this can overcount tuples, which is harmless for an upper bound. [pcc:unverified]

Let $P_i=(st_i,y_i)$. Each extends to a morphism to $\mathcal E$. For a map $P$, let $\delta(P)$ be the total degree of the pullback of the point line bundle at the identity $O$. Constant maps have degree zero. On each nonconstant component the degree counts preimages of $O$ with multiplicity. Because the coordinate map $x$ has degree two and $s\mapsto st_i$ has degree one, $2\delta(P_i)=U$. Multiplication by $a_i$ has degree $a_i^2$, including in inseparable cases ([Sutherland, Theorem 5.25](https://math.mit.edu/classes/18.783/2025/LectureNotes5.pdf)). [pcc:unverified]

On $\mathcal E\times\mathcal E$ the divisor of $x_1-x_2$ has the diagonal and the graph of negation as zeros and twice both identity axes as poles. These multiplicities are computed at generic points. Pull back the **line bundle** identity along any pair $P,Q$, including maps into those divisors. It gives
$$\delta(P+Q)+\delta(P-Q)=2\delta(P)+2\delta(Q).$$
Each sign flip permutes the full normalized union, even if it exchanges components. Hence all orientations have the same total degree. The [signed-sum identity](Fibers.lean#L15) now gives
$$2\Delta=U\sum_{i=1}^k a_i^2,\qquad
\Delta=\delta\left(\sum_i [a_i]P_i\right).$$
For a repeated label within one half we charge a squared multiplicity and take one sign. Keeping a separate independent sign for each occurrence would lose the restriction on opposite pairs. [pcc:unverified]

## Constant components and the two excluded fibers

On each component the generic field is a multiquadratic extension. The nonzero labels give distinct nontrivial characters. Indeed $L(st)$ is a squarefree cubic and equality of square classes forces the same three roots. Comparing monic coefficients $A/t^2,B/t^3$ recovers $t$. As in [#8355](../p61_dickson_m7_20261127/PROOF_NOTE.md#count-the-signs-together) and [Kaarelson v2, Lemmas 5.4 and 5.5 and Lemma N prime](https://github.com/kaarelkaarelson/fast-ecdlp/blob/d1deb5abe008e981206ed58cbd83012b6afc3740/v2/paper.pdf), average a constant relation against each sign character. Orthogonality would kill a nonconstant leaf by a nonzero integer unless its net coefficient were zero. Multiplication by a nonzero integer is finite. Thus a constant component is identically $O$ and exactly balances multiplicities label by label. Distinct characters suffice without linear independence. [pcc:unverified]

For this tuple let $C$ count the constant sign choices, $B_0$ the choices with $\sum\epsilon_i a_i=0$ and $E_0$ those also satisfying $\sum\epsilon_i a_i t_i=0$ over the integers. Orientations use the negative of the second half. Every constant choice is included in both tie counts. [pcc:unverified]

**At infinity** use $v=1/s$. Every radicand is $t_i^3 v^{-3}$ times a unit with constant term one. The units have square roots in the completed geometric base. All radicals use the same ramified quadratic extension with $w^2=v$. The normalized fiber consists of $U/2$ points, indexed by orientations modulo simultaneous reversal. Exactly $C/2$ lie on constant components. Every leaf specializes to $O$, so at least $(U-C)/2$ units of moving degree are spent here. [pcc:unverified]

**At zero** every radicand has nonzero constant term $B$. All $U$ branches are unramified with independent choices of $\pm\sqrt B$. The $B_0-C$ moving balanced branches specialize to $O$. Further torsion coincidences would only add zeros. None of the constant branches can be charged against moving degree. [pcc:unverified]

## One more order of vanishing at zero

For the invariant differential $\omega=dx/(2y)$, the differential of addition is the sum of the pullbacks. This follows by identifying tangent spaces by translation. In the local coordinate $s$ at a branch over zero, the constant coefficient of the pullback of $\omega$ under the weighted sum is
$$\frac{1}{2\sqrt B}\sum_i\epsilon_i a_i t_i.$$
On a balanced branch the sum map takes the value $O$. If this coefficient vanishes, a local parameter at $O$ has zero linear term after pullback, because $\omega$ is nonvanishing there. For a moving branch the order is therefore at least two. This argument works even when the map is inseparable. Integer label ties suffice for vanishing in the field. [pcc:unverified]

Consequently at least $E_0-C$ further units of degree are unavailable. Write $X$ for the number of moving zeros off the two excluded fibers, counted with multiplicity. Then
$$X\le \Delta-\frac{U-C}{2}-(B_0-C)-(E_0-C).$$
At a repeated label the constant subtraction recurs in each deduction because all three totals include constant orientations. The equivalent doubled inequality
$$2X+U+2B_0+2E_0\le2\Delta+5C$$
is what [Lean adds over pairs](Fibers.lean#L140). The [proof map](PROOF_MAP.md) records the geometric inputs this requires. [pcc:unverified]

### What a moving zero can contribute

Each actual nonpairable equality is on a moving component. A point on a constant component specializes opposite pairs label by label. This persists even if some signs coalesce. A moving specialization that is pairable may also occur in the separate matching count, which only increases the upper bound. Each geometric $s$ in the sample has at most two parameter preimages $u$, and neither zero nor infinity can be sampled. No rationality assumption is made about the other geometric zeros. [pcc:unverified]

## Summing without traversing all pairs

Consider formal signed words on $1,\ldots,h$ with no opposite pair and distinct first two labels. Let $v$ be the signed multiplicity vector. Write $g(v)=\sum_t v_t^2$, $k(v)=\sum_t v_t$, $d(v)=\sum_t tv_t$. The number of orders is
$$A(v)=\frac{m!}{\prod_t |v_t|!}\frac{m^2-g(v)}{m(m-1)}.$$
The last factor removes orders with equal first labels. Define the half totals and histogram by
$$F=\sum_v A(v),\quad G=\sum_v A(v)g(v),\quad
T_{k,d}=\sum_{v:k(v)=k,\ d(v)=d} A(v).$$
Define the three tie counts
$$C_h=\sum_v A(v)^2,\quad B_h=\sum_k\left(\sum_d T_{k,d}\right)^2,\quad
E_h=\sum_{k,d} T_{k,d}^2.$$
They sum the local $C,B_0,E_0$ respectively. Balancing each label, the sign totals, or both sign and label totals means equality of the corresponding statistics of the **original** halves. Negation of the second half has already been accounted for. [pcc:unverified]

Summing $U$ gives $F^2$. Each side contributes $FG/2$ to the total degree, by the sum-of-squares identity on page 3. Thus the revised unweighted mean allowance for nonmatching collisions is
$$R_*=\frac{2}{p-1}\left[FG-\frac{F^2-C_h}{2}-(B_h-C_h)-(E_h-C_h)\right].$$
For $h=420$, $m=7$ the bracket is exactly [pcc:unverified]
$$523801157574885009535641136061160863411040.$$

**Matching term.** For a model with $f$ signed nonzero-label lifts, a pairable equality must have the same signed vector in each half, since no opposite pair occurs within either half. Hence at most $C_{f/2}$ pairs match. Here $C_q$ is the same combinatorial sum with $q$ usable axes. It depends only on the number of axes. The values of the original labels matter for $E_h$. [pcc:unverified]

## Two geometric controls that distinguish the corrections

These examples use $y^2=x^3+x+1$ over algebraic closures. They check geometric multiplicities only. [The control](geometry.cpp) uses low-degree polynomial identities, derivatives and greatest common divisors. [Results](geometry.csv) count all exterior moving zeros, even when a tuple is also on a constant component. [pcc:unverified]

### Repeated labels in characteristic 7

Take $(1,2\mid1,2)$. Four sign choices are constant. The total degree is 32, the moving orders at infinity contribute 6, and the balanced moving orders at zero contribute 2. There is no additional first-derivative tie. The four components have sum maps $O,[2]P,[2]Q,[2](P+Q)$ after choosing signs, with $x(P)=s$ and $x(Q)=2s$. [pcc:unverified]

The maps $[2]P$ and $[2]Q$ contribute 12 moving zeros from the six simple roots of $L(s)L(2s)$. They are pairable. For the last map set $N(x)=(x^2-1)^2-8x$, so $x([2]P)=N(x)/(4L(x))$. The polynomial
$$[N(s)L(2s)-N(2s)L(s)]/s$$
is squarefree of degree six, nonzero at zero and coprime to the branch and doubled two-torsion tests. Thus each root gives two choices with opposite doubles. This contributes 12 unpaired zeros. The total is 24, whereas deducting all 8 points at infinity and all 6 balanced points at zero would leave 18. That incorrect subtraction fails for the **moving** count. This example alone does not refute an 18 bound restricted to unpaired tuples. [pcc:unverified]

### Distinct labels in characteristic 101

Take $(1,4\mid2,3)$. Exactly two of six balanced sign choices also satisfy the label tie. Their signed square sums are nonzero. With $AB\ne0$ the linear coefficient of the pulled-back differential is then nonzero, giving order two. The predicted exterior degree is $32-8-6-2=16$. For distinct abscissae away from zero the ordinates must interpolate a quadratic for the sum to be $O$, by the basis $1,x,x^2,y$ of the functions with pole order at most four at $O$. The converse follows from the same divisor criterion. [pcc:unverified]

Let $c_i=1/\prod_{j\ne i}(t_i-t_j)$. Multiply the eight linear forms $\sum c_i\epsilon_i y_i$ modulo simultaneous negation, fixing the first sign. After removing $s^4$ the result is squarefree of degree eight, nonzero at zero and coprime to every branch polynomial. Each root gives one sign orbit by simplicity. This confirms all 16 exterior moving zeros separately. [pcc:unverified]

## Repricing the same accepted models

Keep the acceptance rule of [#8400](../p61_interval_moments_20261215/REPORT.md). For P-61 take $p=2^{61}-1$, $r=2305843010027268529$, $h=420$, $n=f/2+2$, $W(f)=J(f)^2/n$ and $w=W(\min(f,h))$. Put $q=w/W(f)$, zero when $W(f)=0$, and $g=w/W(h)$. Here $g$ denotes an acceptance probability, distinct from the squared vector length on page 6. Let $R_u$ be the nonmatching count for a particular model and $D_u$ its total collision count. Then [pcc:unverified]
$$D_u\le C_{f/2}+R_u,\qquad
\mathbb E[qD_u]\le \mathbb E[qC_{f/2}]+R_*.$$
The last line uses $0\le q\le1$ and $\mathbb E R_u\le R_*$. No pointwise residual bound or independence of energy and acceptance is required. The hit estimate $J(f)^2\le S D_u$ gives $w n r/S\le q r D_u$ when $w>0$. [pcc:unverified]

With $\eta=(r-1)/r$ and $\tau=1/\eta$ let $Y=\tau r(qC_{f/2}+R_*)/W(h)$ and $H=\tau n g$. Divide the means of $Y$, $Y-H$ and $\eta Y+70H$ by $\mathbb E g$ for upper estimates on draws, misses and counting calls. These expressions assume the exact independent draws and block retry rule from #8357, including the identity miss and 70 additional counts per hit. [pcc:unverified]

| Successive change | Draw ceiling | Call ceiling |
|---|---:|---:|
| #8400 | 76,680,574 | 76,695,600 |
| Combine repetitions and require distinct first labels | 73,316,693 | 73,331,718 |
| Remove moving branches at infinity | 68,201,797 | 68,216,822 |
| Remove moving balanced branches at zero | 66,066,803 | 66,081,828 |
| Account for tangency there | 66,064,953 | 66,079,979 |
| Use the matching count $C_{f/2}$ | **65,973,392** | **65,988,417** |

Earlier rows retain $5040 f^7$ for matching. The [price check](prices.cpp) reproduces the earlier draw and call ceilings exactly. It prices misses jointly, giving 76,680,360 at the initial step versus 76,680,362 by separate subtraction in #8400. These are related estimates under the same assumptions. [pcc:unverified]

## Finite certificates and offline checks

**Moments.** Let $x=f-420$. The [prior ledger](../p61_interval_moments_20261215/ratios.csv) supplies a lower mean $m_0$ and an upper second moment $V$. At each step and for each numerator $T$ on page 8, take the fixed three-point law on $f=404,446,448$ with moments $m_0,V$. Set $\lambda=\mathbb E T/\mathbb E g$ there. [pcc:unverified]

The [18 exact certificates](prices.csv) interpolate $T-\lambda g$ by $a+bx+cx^2$ at the contacts. Each quadratic majorizes the residual at all 421 even values, with $b<0$, $c>0$ and $a+b m_0+cV=0$. Thus its expected value is nonpositive. The [averaging lemma](../p61_interval_moments_20261215/Moments.lean#L294) explains the implication. Equality in the relaxed moment problem does not imply that a geometric population attains the cost. [pcc:unverified]

**Counts.** [The first program](fibers.cpp) uses multiplicity partitions and interleaves one signed label at a time into histograms. Each bin of fixed signed sum has at most $840^6$ strings, since the last letter is determined. The implementation checks that even 35 times this bound fits in its unsigned type. The [second program](controls.cpp) enumerates set partitions of positions, then recomputes the signed-sum counts with unrestricted orders and the repeated-pair moment $\sum_t |v_t|(|v_t|-1)$. It removes equal initial labels after aggregation. Fifteen small fixtures also use literal signed strings. The [control ledger](controls.csv) includes a separate Cauchy lower bound on each tie count. [pcc:unverified]

For the matching term the third calculation updates the sums of $A^2,AK,K^2$, where here $A,K$ count all orders and orders with distinct first labels. Inserting $j$ copies of a new signed label into a final length $\ell$ sends these order counts to $\binom{\ell}{j}A$ and $2\binom{\ell-2}{j-1}A+\binom{\ell-2}{j}K$ for $\ell\ge2$. It checks the resulting matching totals at all four supplied length-seven sizes. [pcc:unverified]

Run in this directory with [the pinned inputs](sources.sha256), Lean 4.35.0, g++ with C++20 and GMP, Bash and GNU tools. No network or S3 is needed after installation. [pcc:unverified]

~~~sh
sha256sum -c SHA256SUMS
./replay.sh --fresh
~~~

The [script](replay.sh) also rejects a changed tie count in a temporary copy. The [audit](audit.log) covers 14 declarations, including generated equations. The numerical specialization uses the five CSV values as inputs. Geometry, the external counting machine and actual runtime remain outside Lean. [pcc:unverified]
